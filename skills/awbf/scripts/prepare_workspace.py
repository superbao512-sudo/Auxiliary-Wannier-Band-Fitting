"""Create an AWBF input workspace and a checklist without starting an analysis."""
from __future__ import annotations

import argparse
import ast
import json
import math
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

BACKENDS = ("VASP", "QE", "EPW")
TASKS = ("fit_quality", "projection", "band", "all")


def load_template(root):
    path = root / "src/default_inputs.py"
    tree = ast.parse(path.read_text(encoding="utf-8-sig"))
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(
                isinstance(target, ast.Name) and target.id == "DEFAULT_INPUTS_DAT" for target in node.targets):
            text = ast.literal_eval(node.value)
            if not isinstance(text, str):
                break
            return text
    raise ValueError(f"Missing string DEFAULT_INPUTS_DAT in {path}")


def values(control):
    result = {}
    for line in control.splitlines():
        plain = line.split("#", 1)[0].strip()
        if "=" in plain:
            key, value = plain.split("=", 1)
            result[key.strip().lower()] = value.strip()
    return result


def configure(template, backend, task):
    for key, value in (("backend", backend), ("task", task)):
        template, count = re.subn(
            rf"(?m)^[ \t]*{key}[ \t]*=.*$", f"{key} = {value}", template)
        if count != 1:
            raise ValueError(f"Expected one {key} entry in the AWBF template")
    return template


def atomic_json(path, data):
    temporary = path.with_name("." + path.name + ".tmp")
    with temporary.open("x", encoding="utf-8", newline="\n") as output:
        json.dump(data, output, ensure_ascii=False, indent=2)
        output.write("\n")
    try:
        temporary.replace(path)
    finally:
        if temporary.exists():
            temporary.unlink()


def resolve_root():
    configured = os.environ.get("AWBF_ROOT")
    if configured:
        return Path(configured).expanduser().resolve()
    for parent in Path(__file__).resolve().parents:
        if (parent / "AWBF.py").is_file() and (parent / "src/default_inputs.py").is_file():
            return parent
    return None


def roles(backend, task):
    vasp = backend == "VASP"
    reference = ("fermi_reference", "vasp_outcar_file" if vasp else "qe_scf_out",
                 ("OUTCAR",) if vasp else ("scf.out", "pw.out"))
    band = ("dft_band", "vasp_band_file" if vasp else "qe_band_gnu",
            ("BAND.dat", "Band.dat") if vasp else ("band.dat.gnu",))
    result = [reference]
    if task in ("projection", "all"):
        result += [
            ("structure", "vasp_structure_file" if vasp else "qe_scf_in",
             ("POSCAR", "CONTCAR") if vasp else ("scf.in",)),
            ("pdos", "vasp_pdos" if vasp else "qe_pdos",
             ("PDOS_*.dat",) if vasp else ("*.pdos_atm*",)),
        ]
    if task in ("band", "all", "fit_quality"):
        result.append(band)
    if task == "fit_quality":
        result.append(("interpolated_band", backend.lower() + "_fit_band", ("*_band.dat",)))
    return result


def matches(folder, patterns):
    return sorted({str(path.resolve()) for pattern in patterns for path in folder.glob(pattern)
                   if path.is_file()})


def list_inputs(workspace, backend, task, source):
    settings = values((workspace / "input.dat").read_text(encoding="utf-8-sig"))
    input_root = Path(settings.get("input_root", "./inputs-file")).expanduser()
    directory = (input_root if input_root.is_absolute() else workspace / input_root) / backend
    checked = []
    for role, setting, defaults in roles(backend, task):
        custom = settings.get(setting, "auto")
        manual_key = "fit_fermi_energy" if task == "fit_quality" else "fermi_energy"
        manual = settings.get(manual_key, "auto")
        if role == "fermi_reference" and manual.lower() != "auto":
            try:
                number = float(manual.lower().replace("d", "e"))
            except ValueError:
                number = math.nan
            checked.append({"role": role, "state": "manual_reference" if math.isfinite(number) else "invalid",
                            "value": manual, "setting": manual_key})
            continue
        if custom.lower() == "auto":
            found = matches(directory, defaults) if directory.is_dir() else []
        elif role == "pdos":
            found = matches(directory, (custom,)) if directory.is_dir() else []
        else:
            path = Path(custom).expanduser()
            anchor = workspace if setting.endswith("_fit_band") else directory
            path = path if path.is_absolute() else anchor / path
            found = [str(path.resolve())] if path.is_file() else []
        state = "present" if found else "missing"
        if len(found) > 1 and role != "pdos":
            state = "ambiguous"
        checked.append({"role": role, "state": state, "files": found,
                        "expected": list(defaults), "setting": setting,
                        "source_candidates": matches(source, defaults) if source else []})
    if task == "band" and settings.get("num_band", "auto").lower() == "auto":
        output_root = Path(settings.get("output_root", "./outputs-file")).expanduser()
        output = output_root if output_root.is_absolute() else workspace / output_root
        report = output / backend / "projection_suggestion.json"
        checked.append({"role": "projection_report_or_manual_num_band",
                        "state": "present" if report.is_file() else "missing",
                        "files": [str(report)] if report.is_file() else []})
    return checked


def prepare(args):
    destination = args.workspace.expanduser().resolve()
    source = args.source.expanduser().resolve() if args.source else None
    if source and not source.is_dir():
        raise ValueError("The read-only source directory does not exist")
    if source and (destination == source or source in destination.parents or destination in source.parents):
        raise ValueError("Choose a workspace outside and separate from the read-only source")
    marker = destination / "awbf-request.json"
    if args.check:
        old = json.loads(marker.read_text(encoding="utf-8"))
        if args.backend and args.backend != old["backend"]:
            raise ValueError("The saved workspace uses a different backend")
        backend, task = old["backend"], old["task"]
        source = source or (Path(old["read_only_source"]) if old["read_only_source"] else None)
        if source and (destination == source or source in destination.parents or destination in source.parents):
            raise ValueError("The workspace conflicts with the read-only source")
    else:
        if not args.backend:
            raise ValueError("--backend is required for a new workspace")
        if destination.exists():
            raise FileExistsError("New preparation requires a new workspace; use --check for a saved workspace")
        backend, task = args.backend, args.task
        root = args.awbf_root.expanduser().resolve() if args.awbf_root else resolve_root()
        template = load_template(root) if root else None
        command = shutil.which("awbf") or shutil.which("awbf.x") if template is None else None
        if template is None and command is None:
            raise ValueError("Provide --awbf-root or install awbf in PATH")
        destination.mkdir(parents=True, exist_ok=False)
        if template is None:
            result = subprocess.run([command, "--workdir", str(destination), "--task", "init"],
                                    check=False, capture_output=True, text=True)
            if result.returncode:
                raise RuntimeError(f"AWBF initialization failed: {result.stderr}")
            template = (destination / "input.dat").read_text(encoding="utf-8-sig")
        for name in BACKENDS:
            (destination / "inputs-file" / name).mkdir(parents=True, exist_ok=True)
            (destination / "outputs-file" / name).mkdir(parents=True, exist_ok=True)
        (destination / "input.dat").write_text(configure(template, backend, task), encoding="utf-8")
        settings = destination / "scan-settings"
        settings.mkdir()
        atomic_json(settings / "refine.json", {"min_overlap": 0.95, "overlap_error_ev": 0.03,
                    "step_ev": 0.1, "radius": 1, "allow_unconverged": True})
        atomic_json(settings / "scope.example.json", {
            "seed": "../first-calculation/seed",
            "dft_band": f"../inputs-file/{backend}/" + ("BAND.dat" if backend == "VASP" else "band.dat.gnu"),
            "projection_report": f"../outputs-file/{backend}/projection_suggestion.json",
            "target_relative_ev": [-1.0, 1.0], "extend_shells": 0, "step_ev": 0.5,
            "points_per_axis": 3, "edge_margin_ev": 0.05,
        })

    checked = list_inputs(destination, backend, task, source)
    ready = all(item["state"] in ("present", "manual_reference") for item in checked)
    output = {
        "schema_version": 1, "state": "ready_for_preflight" if ready else "waiting_for_inputs",
        "backend": backend, "task": task, "workspace": str(destination),
        "read_only_source": str(source) if source else None, "inputs": checked,
        "next_command": ["awbf", "--workdir", str(destination), "--backend", backend,
                         "--task", "check", "--for-task", task],
        "scope_template": "scan-settings/scope.example.json",
        "refinement_settings": "scan-settings/refine.json",
        "analysis_executed": False,
    }
    atomic_json(marker, output)
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", required=True, type=Path)
    parser.add_argument("--backend", choices=BACKENDS)
    parser.add_argument("--task", choices=TASKS, default="fit_quality")
    parser.add_argument("--source", type=Path, help="Read-only directory to inventory at its top level")
    parser.add_argument("--awbf-root", type=Path)
    parser.add_argument("--check", action="store_true", help="Refresh only the saved checklist")
    args = parser.parse_args()
    try:
        result = prepare(args)
    except (OSError, ValueError, SyntaxError, RuntimeError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
