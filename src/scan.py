"""Plan one fixed-interface Wannier90 window scan and rank its completed cases."""
from __future__ import annotations

import json
import math
import os
import re
import subprocess
import sys
from pathlib import Path

from . import workspace
from .provenance import atomic_json, digest

WINDOWS = ("dis_win_min", "dis_win_max", "dis_froz_min", "dis_froz_max")
SETTING = re.compile(r"^\s*(\w+)\s*(?:[=:]\s*|\s+)(.*?)\s*$")
MATRICES = (".eig", ".amn", ".mmn")
COMPLETE = (
    "All done: wannier90 exiting",
    "Disentanglement convergence criteria satisfied",
    "Wannierisation convergence criteria satisfied",
)
CASE_ID = re.compile(r"c[0-9]{3}")


def load_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def finite_number(text):
    number = float(str(text).lower().replace("d", "e"))
    if not math.isfinite(number):
        raise ValueError("Expected a finite number: " + str(text))
    return number


def seed_file(seed, suffix):
    return seed.with_name(seed.name + suffix)


def parse_win(text):
    """Read top-level options and count complete kpoints without editing blocks."""
    keys = set(WINDOWS) | {"num_bands", "num_wann", "mp_grid", "bands_plot", "exclude_bands"}
    settings, positions, kpoints = {}, {}, []
    block = None
    seen = set()
    lines = text.splitlines(keepends=True)
    for i, line in enumerate(lines):
        data = re.split(r"[!#]", line, maxsplit=1)[0].strip().lower()
        if not data:
            continue
        if data.startswith("begin "):
            if block:
                raise ValueError("Nested .win blocks")
            block = data.split(maxsplit=1)[1]
            if block in seen:
                raise ValueError("Duplicate .win block: " + block)
            seen.add(block)
            continue
        if data.startswith("end "):
            if block != data.split(maxsplit=1)[1]:
                raise ValueError("Mismatched .win block: " + data)
            block = None
            continue
        if block == "kpoints":
            point = tuple(finite_number(x) for x in data.split())
            if len(point) != 3:
                raise ValueError("Expected 3 coordinates in the .win kpoints block")
            kpoints.append(point)
        if block:
            continue
        parsed = SETTING.fullmatch(data)
        if parsed and parsed[1] in keys:
            key, value = parsed.groups()
            if key in settings:
                raise ValueError("Duplicate .win setting: " + key)
            settings[key], positions[key] = value, i
    if block:
        raise ValueError("Unclosed .win block: " + block)
    required = set(WINDOWS) | {"num_bands", "num_wann", "mp_grid"}
    if required - settings.keys():
        raise ValueError("Missing explicit .win settings: " + ", ".join(sorted(required - settings.keys())))
    grid = tuple(map(int, settings["mp_grid"].split()))
    nb, nw = int(settings["num_bands"]), int(settings["num_wann"])
    if len(grid) != 3 or min(grid) <= 0 or not 0 < nw < nb:
        raise ValueError("Window scans require a valid mp_grid and 0 < num_wann < num_bands")
    nk = math.prod(grid)
    normalized = [
        tuple(round(coordinate % 1, 9) % 1 for coordinate in point) for point in kpoints
    ]
    if len(normalized) != nk or len(set(normalized)) != nk:
        raise ValueError("The .win kpoints block must list the full grid without duplicates")
    if settings.get("bands_plot", "false").strip(".") not in {"true", "t"} or "kpoint_path" not in seen:
        raise ValueError("Window scans require bands_plot = true and a kpoint_path block")
    return lines, positions, {key: finite_number(settings[key]) for key in WINDOWS}, grid, nb, nw


def matrix_header(path):
    with path.open(encoding="utf-8") as stream:
        stream.readline()
        numbers = tuple(map(int, stream.readline().split()))
    if len(numbers) != 3:
        raise ValueError("Invalid Wannier90 matrix header: " + str(path))
    return numbers


def read_eig(path, nk, nb):
    """The .eig indices must cover each band at each k point exactly once."""
    groups = [[] for _ in range(nk)]
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            fields = line.split()
            if not fields:
                continue
            band, point, energy = fields
            k = int(point)
            if not 1 <= k <= nk or int(band) != len(groups[k - 1]) + 1 or int(band) > nb:
                raise ValueError("Invalid or repeated band/k-point index in " + str(path))
            groups[k - 1].append(finite_number(energy))
    if any(len(group) != nb for group in groups):
        raise ValueError("Incomplete full-grid .eig file: " + str(path))
    return groups


def window_check(windows, energies, nw):
    omin, omax, fmin, fmax = (windows[key] for key in WINDOWS)
    if not omin <= fmin <= fmax <= omax or omin == omax:
        return {"eligible": False, "reason": "Invalid outer/frozen window nesting"}
    outer = [sum(omin <= value <= omax for value in point) for point in energies]
    frozen = [sum(fmin <= value <= fmax for value in point) for point in energies]
    minimum, maximum = min(outer), max(frozen)
    return {
        "eligible": minimum >= nw and maximum <= nw,
        "min_outer_count": minimum,
        "min_outer_kpoint": outer.index(minimum) + 1,
        "max_frozen_count": maximum,
        "max_frozen_kpoint": frozen.index(maximum) + 1,
    }


def prepare(directory, spec_path, backend):
    spec = load_json(spec_path)
    if not isinstance(spec, dict) or spec.keys() - {"seed", "dft_band", "offsets_ev", "windows_ev", "include_existing", "expected"}:
        raise ValueError("Invalid prepare specification keys")
    include_existing = spec.get("include_existing", False)
    if not isinstance(include_existing, bool):
        raise ValueError("include_existing must be a Boolean")
    seed = (spec_path.parent / spec["seed"]).resolve()
    dft = (spec_path.parent / spec["dft_band"]).resolve()
    offsets = spec.get("offsets_ev", [])
    absolute_windows = spec.get("windows_ev")
    if "windows_ev" in spec and ("offsets_ev" in spec or not isinstance(absolute_windows, list)
                                 or not 1 <= len(absolute_windows) <= 99):
        raise ValueError("windows_ev must list 1 to 99 absolute window sets and cannot be mixed with offsets_ev")
    if not isinstance(offsets, list) or len(offsets) > 99:
        raise ValueError("offsets_ev must be a list with up to 99 candidates")
    win = seed_file(seed, ".win")
    raw = win.read_bytes()
    lines, pos, baseline, grid, nb, nw = parse_win(raw.decode("utf-8-sig"))
    nk = math.prod(grid)
    if matrix_header(seed_file(seed, ".amn")) != (nb, nk, nw):
        raise ValueError(".amn band, k-point or projection dimension differs from the .win")
    mb, mk, neighbors = matrix_header(seed_file(seed, ".mmn"))
    if (mb, mk) != (nb, nk) or neighbors <= 0:
        raise ValueError(".mmn dimensions differ from the .win")
    eig = seed_file(seed, ".eig")
    eig_hash = digest(eig)
    expected = spec.get("expected")
    if expected is not None:
        from .scan_scope import projection_signature, signature
        if (expected["num_wann"] != nw or signature(expected["projections"]) != projection_signature(raw.decode("utf-8-sig"))
                or eig_hash != expected["eig_sha256"]):
            raise ValueError("The interface must match the scope num_wann, projections and first spectrum")
    energies = read_eig(eig, nk, nb)
    sources = {suffix: digest(seed_file(seed, suffix)) for suffix in (".win", ".amn", ".mmn")}
    sources[".eig"] = eig_hash
    if expected and "source_sha256" in expected and sources != expected["source_sha256"]:
        raise ValueError("The interface files changed since the coarse scan")
    cases = []
    input_files = {}
    seen = set()
    if absolute_windows is None:
        candidates = [baseline]
        for offset in offsets:
            if not isinstance(offset, dict) or offset.keys() - set(WINDOWS):
                raise ValueError("Every candidate must contain only Wannier90 window offsets in eV")
            candidates.append({
                key: finite_number(format(base + finite_number(offset[key]), ".12g")) if key in offset else base
                for key, base in baseline.items()
            })
    else:
        candidates = [baseline] if include_existing else []
        for window in absolute_windows:
            if not isinstance(window, dict) or window.keys() != set(WINDOWS):
                raise ValueError("Absolute candidates require all four Wannier90 window bounds")
            candidates.append({key: finite_number(window[key]) for key in WINDOWS})

    for windows in candidates:
        value_key = tuple(windows.values())
        if value_key in seen:
            continue
        seen.add(value_key)
        ident = f"c{len(cases):03d}"
        edited = lines.copy()
        for key, value in windows.items():
            if value != baseline[key]:
                edited[pos[key]] = f"{key} = {value:.12g}\n"
        candidate = {"id": ident, "windows_ev": windows, **window_check(windows, energies, nw)}
        if candidate["eligible"]:
            input_files[ident] = raw if windows == baseline else "".join(edited).encode("utf-8")
        cases.append(candidate)

    plan = {
        "schema_version": 1, "backend": backend, "seed": str(seed), "dft_band": str(dft),
        "workspace": str(workspace.USER_WORK), "control": str(workspace.INPUT_DAT),
        "dft_sha256": digest(dft), "control_sha256": digest(workspace.INPUT_DAT),
        "include_existing": include_existing, "source_sha256": sources, "mp_grid": grid,
        "num_bands": nb, "num_wann": nw, "cases": cases,
    }
    directory.mkdir(parents=True, exist_ok=False)
    for candidate in cases:
        ident = candidate["id"]
        if ident in input_files:
            case_dir = directory / ident
            case_dir.mkdir()
            target = case_dir / (seed.name + ".win")
            target.write_bytes(input_files[ident])
            candidate["win_sha256"] = digest(target)
    atomic_json(directory / "plan.json", plan)
    return plan


def selected_cases(plan, ident):
    cases = plan["cases"]
    if ident is None:
        return cases
    if not CASE_ID.fullmatch(ident):
        raise ValueError("Expected candidate ID c000, c001, …")
    selected = [case for case in cases if case["id"] == ident]
    if not selected:
        raise ValueError("Unknown candidate ID: " + ident)
    return selected


def candidate_seed(directory, plan, case):
    ident = case["id"]
    if not CASE_ID.fullmatch(ident):
        raise ValueError("Invalid candidate ID in plan.json")
    return directory / ident / Path(plan["seed"]).name


def run_case(directory, plan, case, executable):
    """Run one explicitly selected candidate with a standalone Wannier90."""
    if not case["eligible"]:
        raise ValueError("This candidate did not pass the full-grid window check")
    seed = Path(plan["seed"])
    target = candidate_seed(directory, plan, case)
    if digest(seed_file(target, ".win")) != case["win_sha256"]:
        raise ValueError("Candidate .win changed after preparation")
    if not executable.is_file() or not os.access(executable, os.X_OK):
        raise ValueError("A runnable --wannier-exe is required")
    for suffix in MATRICES:
        if digest(seed_file(seed, suffix)) != plan["source_sha256"][suffix]:
            raise ValueError("Interface matrix changed after preparation: " + suffix)
    cwd = target.parent / "run"
    cwd.mkdir(exist_ok=False)
    (cwd / (target.name + ".win")).write_bytes(seed_file(target, ".win").read_bytes())
    for suffix in MATRICES:
        (cwd / (target.name + suffix)).symlink_to(seed_file(seed, suffix))
    env = os.environ.copy()
    if getattr(sys, "frozen", False) and sys.platform.startswith("linux"):
        original = env.pop("LD_LIBRARY_PATH_ORIG", None)
        if original is None:
            env.pop("LD_LIBRARY_PATH", None)
        else:
            env["LD_LIBRARY_PATH"] = original
    with (cwd / "wannier.stdout").open("xb") as log:
        completed = subprocess.run([str(executable), target.name], cwd=cwd, env=env,
                                   stdout=log, stderr=subprocess.STDOUT, check=False)
    atomic_json(cwd / "execution.json", {"exit_code": completed.returncode, "executable": str(executable)})
    return completed.returncode


def convergence(path):
    text = path.read_text(encoding="utf-8", errors="replace")
    return all(marker in text for marker in COMPLETE)


def scan_inputs(plan, backend):
    from .fit_quality import load_config

    if (backend != plan["backend"] or str(workspace.USER_WORK) != plan["workspace"]
            or str(workspace.INPUT_DAT) != plan["control"]):
        raise ValueError("Use the same backend, workspace and control file used to prepare the scan")
    dft = Path(plan["dft_band"])
    if digest(dft) != plan["dft_sha256"] or digest(workspace.INPUT_DAT) != plan["control_sha256"]:
        raise ValueError("DFT band or control file changed after preparation")
    return dft, load_config()


def case_output(directory, plan, case):
    if not case["eligible"]:
        return None, "ineligible"
    target = candidate_seed(directory, plan, case)
    execution = target.parent / "run" / "execution.json"
    if execution.is_file():
        if load_json(execution)["exit_code"]:
            return None, "failed"
        return execution.parent / target.name, "available"
    if case["id"] == "c000" and plan["include_existing"]:
        return Path(plan["seed"]), "available"
    return None, "incomplete" if execution.parent.exists() else "pending"


def fit_order(row):
    checks = {"pass": 0, "review": 1, "fail": 2}
    return (checks[row["validation_status"]], not row["crossing_consistent"],
            row["near_rmse"], row["near_max"], row["overall_rmse"], row["id"])


def rank(directory, plan, backend):
    from . import fit_quality

    dft, config = scan_inputs(plan, backend)
    records = []
    for case in plan["cases"]:
        record = dict(case)
        records.append(record)
        seed, status = case_output(directory, plan, case)
        if seed is None:
            record["status"] = status
            continue
        target = candidate_seed(directory, plan, case)
        try:
            if digest(seed_file(seed, ".win")) != case["win_sha256"]:
                raise ValueError("The .win used for this result does not match the candidate")
            if not convergence(seed_file(seed, ".wout")):
                record["status"] = "unconverged"
                continue
            band_file = str(seed_file(seed, "_band.dat"))
            result = fit_quality.run_fit_quality(backend, config, str(dft), band_file)
            report = fit_quality.write_fit_json(result, config, target.parent)
            record.update(status="scored", fit_report=str(report), quality=result.quality,
                          validation_status=result.validation_status,
                          crossing_consistent=result.crossing_consistent,
                          near_rmse=result.near_rmse, near_max=result.near_max,
                          overall_rmse=result.overall_rmse)
        except (OSError, ValueError, SystemExit) as exc:
            record.update(status="score_failed", error=str(exc))

    ranked = sorted((row for row in records if row["status"] == "scored"), key=fit_order)
    for index, record in enumerate(ranked, 1):
        record["rank"] = index
    result = {"schema_version": 1, "energy_unit": "eV", "cases": records}
    atomic_json(directory / "ranking.json", result)
    return result


def execute(args):
    if not args.scan_action or not args.scan_dir:
        raise ValueError("--task scan requires --scan-action and --scan-dir")
    directory = Path(args.scan_dir).expanduser().resolve()
    if args.refine_dir and args.scan_action != "refine":
        raise ValueError("--refine-dir is only used by refine")
    if args.scan_action == "scope":
        if not args.scan_spec or args.scan_case or args.wannier_exe:
            raise ValueError("scope requires --scan-spec and --scan-dir")
        from .scan_scope import scope
        setup = scope(directory, Path(args.scan_spec).expanduser().resolve(), args.backend)
        for group in setup["groups"]:
            print(f"{group['directory']}  {len(group['windows_ev'])} feasible windows  "
                  f"reuse interface: {group['reuse_interface']}")
        print(directory / "scope.json")
        return 0
    if args.scan_action == "prepare":
        if not args.scan_spec or args.scan_case or args.wannier_exe:
            raise ValueError("prepare requires --scan-spec and --scan-dir")
        plan = prepare(directory, Path(args.scan_spec).expanduser().resolve(), args.backend)
        print(f"Prepared {sum(case['eligible'] for case in plan['cases'])}/{len(plan['cases'])} candidates")
        print(directory / "plan.json")
        return 0

    plan = load_json(directory / "plan.json")
    if plan["schema_version"] != 1:
        raise ValueError("Unsupported scan plan version")
    if args.scan_action == "refine":
        if not args.refine_dir or args.wannier_exe:
            raise ValueError("refine requires --scan-dir and --refine-dir")
        from .scan_refine import refine
        destination = Path(args.refine_dir).expanduser().resolve()
        spec = Path(args.scan_spec).expanduser().resolve() if args.scan_spec else None
        decision = refine(directory, plan, args.backend, destination, spec, args.scan_case)
        print(decision["status"], destination / "refinement.json")
        return int(decision["status"] == "no_usable_candidate")
    if args.scan_spec:
        raise ValueError("--scan-spec is only used by scope, prepare and refine")
    if args.scan_action == "run":
        if not args.scan_case or not args.wannier_exe:
            raise ValueError("run requires --scan-case and --wannier-exe")
        case, = selected_cases(plan, args.scan_case)
        return run_case(directory, plan, case, Path(args.wannier_exe).expanduser().resolve())
    if args.scan_case or args.wannier_exe:
        raise ValueError("rank scans every case in --scan-dir")
    result = rank(directory, plan, args.backend)
    print(f"Scored {sum(row['status'] == 'scored' for row in result['cases'])}/{len(result['cases'])} candidates")
    print(directory / "ranking.json")
    return int(any(row["status"] == "score_failed" for row in result["cases"]))
