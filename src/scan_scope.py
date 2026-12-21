"""Derive small fixed-projection scan grids from a completed first calculation."""
from __future__ import annotations

import itertools
import math
import re
from pathlib import Path

from .empirical import count_num_wann
from .provenance import atomic_json, digest
from .scan import finite_number, load_json, parse_win, read_eig, seed_file, window_check

PROJECTIONS = re.compile(r"(?ims)^[ \t]*begin[ \t]+projections[ \t]*(?:[#!][^\n]*)?\n"
                         r".*?^[ \t]*end[ \t]+projections[ \t]*(?:[#!][^\n]*)?$")


def projection_groups(report, extensions):
    groups = {}
    elements = report["elements"]
    weights = {f"{row['element']}:{row['orbital_group']}": row["percent"]
               for row in report["summary"]}
    for recommendation in report["recommendations"]:
        projections = list(recommendation["projections"])
        nw = recommendation["num_wann"]
        if count_num_wann(projections, elements) != nw:
            raise ValueError("Projection report has inconsistent num_wann")
        groups.setdefault(tuple(projections), {"projections": projections, "num_wann": nw,
                                              "origin": recommendation["title"]})
    if not groups:
        raise ValueError("The projection report has no recommendations")
    expanded = list(groups.values())
    projections = list(max(expanded, key=lambda group: group["num_wann"])["projections"])
    for orbital in tuple(key for key in weights if key not in projections)[:extensions]:
        projections = projections + [orbital]
        expanded.append({"projections": projections, "num_wann": count_num_wann(projections, elements),
                         "origin": "PDOS shell extension"})
    for group in expanded:
        if all(key in weights for key in group["projections"]):
            group["pdos_percent"] = sum(weights[key] for key in group["projections"])
    return expanded


def outer_floor(edges, frozen_low, fallback, step, margin):
    """Use the first active band's lower edge above the nearest lower global gap."""
    gaps = [(lower_band[1], upper_band[0]) for lower_band, upper_band in zip(edges, edges[1:])
            if lower_band[1] < upper_band[0] <= frozen_low]
    if not gaps:
        return min(fallback, frozen_low), None
    gap_low, active_edge = max(gaps, key=lambda item: item[1])
    floor = math.floor((active_edge - margin) / step) * step
    if floor <= gap_low:
        floor = (active_edge + gap_low) / 2
    return floor, active_edge


def case_windows(energies, active, nw, outer_low, frozen_low, target, edges, step, points, margin):
    if any(len(row) < nw for row in active):
        raise ValueError(f"num_wann={nw} exceeds the available states above the outer floor")
    required_outer = max(row[nw - 1] for row in active)
    following = min((lo for lo, _ in edges if lo > target[1]), default=math.inf)
    frozen_states = [sorted(e for e in row if e >= frozen_low) for row in energies]
    overflow = min((row[nw] for row in frozen_states if len(row) > nw), default=math.inf)
    ceiling = min(following, overflow) - margin
    first_frozen = math.ceil(round(target[1] / step, 12)) * step
    frozen_maxima = [first_frozen + index * step for index in range(points)
                     if first_frozen + index * step <= ceiling]
    if not frozen_maxima:
        raise ValueError(f"num_wann={nw} leaves no frozen upper bounds on the requested scan grid")
    first_outer = math.ceil((max(required_outer, frozen_maxima[-1]) + margin) / step) * step
    outer_maxima = [first_outer + index * step for index in range(points)
                    if first_outer + index * step <= max(row[-1] for row in active)]
    if not outer_maxima:
        raise ValueError(f"num_wann={nw} leaves no outer upper bounds within the first spectrum")
    windows = [{"dis_win_min": round(outer_low, 10), "dis_win_max": round(omax, 10),
                "dis_froz_min": round(frozen_low, 10), "dis_froz_max": round(fmax, 10)}
               for fmax, omax in itertools.product(frozen_maxima, outer_maxima)]
    checks = [window_check(window, energies, nw) for window in windows]
    if not all(check["eligible"] for check in checks):
        raise ValueError(f"num_wann={nw} has an infeasible candidate in its derived scan grid")
    return {"outer_band_edge_ev": required_outer, "next_band_edge_ev": following if math.isfinite(following) else None,
            "frozen_overflow_ev": overflow if math.isfinite(overflow) else None,
            "windows_ev": windows, "checks": checks}


def scope(directory, spec_path, backend):
    spec = load_json(spec_path)
    fields = {"seed", "dft_band", "projection_report", "target_relative_ev", "extend_shells",
              "step_ev", "points_per_axis", "edge_margin_ev"}
    if not isinstance(spec, dict) or spec.keys() - fields:
        raise ValueError("Invalid scope specification keys")
    seed = (spec_path.parent / spec["seed"]).resolve()
    dft = (spec_path.parent / spec["dft_band"]).resolve()
    projection_path = (spec_path.parent / spec["projection_report"]).resolve()
    if not dft.is_file():
        raise FileNotFoundError(dft)
    report = load_json(projection_path)
    if report["backend"] != backend or report.get("soc") or report.get("spin_mode") != "nonspin":
        raise ValueError("Scope requires an AWBF nonspin projection report for the selected backend")
    ef = finite_number(report["fermi_energy"])
    from .fit_quality import load_config, resolve_fit_fermi_energy
    reference_ef, reference_source = resolve_fit_fermi_energy(load_config(), backend, dft)
    if not math.isclose(ef, reference_ef, rel_tol=0, abs_tol=1e-6):
        raise ValueError("Projection and DFT fit inputs use different Fermi energies")
    if not reference_source.startswith("manual "):
        reported_sources = {row["sha256"] for row in report["inputs"]
                            if row["path"] == report.get("fermi_source")}
        if reported_sources and digest(Path(reference_source)) not in reported_sources:
            raise ValueError("Projection and DFT fit inputs refer to different SCF files")
    target = tuple(map(finite_number, spec.get("target_relative_ev", [-1, 1])))
    step = finite_number(spec.get("step_ev", 0.5))
    margin = finite_number(spec.get("edge_margin_ev", 0.05))
    points = spec.get("points_per_axis", 3)
    extensions = spec.get("extend_shells", 0)
    if (len(target) != 2 or not target[0] < target[1] or step <= 0 or margin <= 0
            or type(points) is not int or not 1 <= points <= 9
            or type(extensions) is not int or not 0 <= extensions <= 3):
        raise ValueError("Invalid scope target, step, margin or point counts")
    raw = seed_file(seed, ".win").read_text(encoding="utf-8-sig")
    lines, positions, base, grid, nb, initial_nw = parse_win(raw)
    eig = seed_file(seed, ".eig")
    eig_hash = digest(eig)
    absolute = read_eig(eig, math.prod(grid), nb)
    energies = [sorted(value - ef for value in row) for row in absolute]
    edges = [(min(values), max(values)) for values in zip(*energies)]
    if not any(lower <= target[1] and upper >= target[0] for lower, upper in edges):
        raise ValueError("The target window does not intersect the first eigenvalue spectrum")
    frozen_low = min(base["dis_froz_min"] - ef, target[0])
    outer_low, active_edge = outer_floor(edges, frozen_low, base["dis_win_min"] - ef, step, margin)
    active = [[e for e in row if e >= outer_low] for row in energies]
    groups = projection_groups(report, extensions)
    for index, group in enumerate(groups, 1):
        nw, projections = group["num_wann"], group["projections"]
        if not 0 < nw < nb:
            raise ValueError(f"Unsupported num_wann={nw} for num_bands={nb}")
        group.update(case_windows(energies, active, nw, outer_low, frozen_low, target, edges,
                                  step, points, margin))
        group["directory"] = f"g{index:02d}_n{nw:03d}"
        existing = nw == initial_nw and projection_signature(raw) == signature(projections)
        group["reuse_interface"] = existing
        group["seed"] = str(seed if existing else directory / group["directory"] / "interface" / seed.name)

    directory.mkdir(parents=True, exist_ok=False)
    for group in groups:
        group_dir = directory / group["directory"]
        group_dir.mkdir()
        group_seed = Path(group["seed"])
        if not group["reuse_interface"]:
            group_seed.parent.mkdir()
            edited = lines.copy()
            edited[positions["num_wann"]] = f"num_wann = {group['num_wann']}\n"
            block = "begin projections\n" + "\n".join(group["projections"]) + "\nend projections"
            text, count = PROJECTIONS.subn(lambda _: block, "".join(edited), count=1)
            if not count:
                text = block + "\n" + text
            seed_file(group_seed, ".win").write_text(text, encoding="utf-8")
        absolute_windows = [{key: round(value + ef, 10) for key, value in window.items()}
                            for window in group["windows_ev"]]
        atomic_json(group_dir / "prepare.json", {
            "seed": str(group_seed), "dft_band": str(dft), "windows_ev": absolute_windows,
            "expected": {"num_wann": group["num_wann"], "projections": group["projections"],
                         "eig_sha256": eig_hash},
        })
    output = {"schema_version": 1, "energy_reference": "relative_to_fermi_eV", "fermi_energy_ev": ef,
              "target_ev": target, "mp_grid": grid, "num_bands": nb, "edge_margin_ev": margin,
              "step_ev": step, "active_band_lower_edge_ev": active_edge, "groups": groups,
              "sources": {"win": digest(seed_file(seed, ".win")), "eig": eig_hash,
                          "projection": digest(projection_path), "dft": digest(dft)}}
    atomic_json(directory / "scope.json", output)
    return output


def signature(lines):
    return [re.sub(r"\s+", "", re.split(r"[#!]", line, maxsplit=1)[0]).lower()
            for line in lines if re.split(r"[#!]", line, maxsplit=1)[0].strip()]


def projection_signature(text):
    match = PROJECTIONS.search(text.replace("\r\n", "\n").replace("\r", "\n"))
    return signature(match[0].splitlines()[1:-1]) if match else []

