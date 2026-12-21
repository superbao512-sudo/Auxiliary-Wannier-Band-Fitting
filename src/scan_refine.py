"""Plan optional smaller window steps from existing coarse scan outputs."""
from __future__ import annotations

import itertools
import math
from pathlib import Path

import numpy as np

from . import fit_quality
from .provenance import atomic_json, digest
from .scan import (COMPLETE, WINDOWS, case_output, finite_number, fit_order, load_json,
                   read_eig, scan_inputs, seed_file, selected_cases, window_check)
from .scan_scope import projection_signature

UPPER_BOUNDS = ("dis_froz_max", "dis_win_max")


def overlap(result, tolerance):
    near = np.abs(result.matched_dft - result.fermi_energy) <= result.near_fermi_window
    errors = np.abs(result.errors[near])
    if not errors.size or not np.isfinite(errors).all():
        raise ValueError("No finite near-Fermi sample set")
    within = int(np.count_nonzero(errors <= tolerance))
    return {"overlap": within / errors.size, "samples_within_tolerance": within,
            "near_sample_count": int(errors.size)}


def review_coarse(directory, plan, cases, dft, config, tolerance):
    records = []
    for case in cases:
        row = {"id": case["id"], "windows_ev": case["windows_ev"]}
        records.append(row)
        seed, status = case_output(directory, plan, case)
        if seed is None:
            row["status"] = status
            continue
        try:
            if digest(seed_file(seed, ".win")) != case["win_sha256"]:
                raise ValueError("The .win used for this result does not match the coarse candidate")
            log = seed_file(seed, ".wout").read_text(encoding="utf-8", errors="replace")
            if COMPLETE[0] not in log:
                row["status"] = "incomplete"
                continue
            band = seed_file(seed, "_band.dat")
            result = fit_quality.run_fit_quality(plan["backend"], config, str(dft), str(band))
            row.update(overlap(result, tolerance))
            row.update(status="measured", disentanglement=COMPLETE[1] in log,
                       localisation=COMPLETE[2] in log, fermi_energy_ev=result.fermi_energy,
                       near_fermi_window_ev=result.near_fermi_window, quality=result.quality,
                       validation_status=result.validation_status,
                       crossing_consistent=result.crossing_consistent, near_rmse=result.near_rmse,
                       near_max=result.near_max, overall_rmse=result.overall_rmse,
                       band_sha256=digest(band))
        except (OSError, ValueError, SystemExit) as exc:
            row.update(status="score_failed", error=str(exc))
    return records


def key(windows):
    return tuple(round(windows[bound], 10) for bound in WINDOWS)


def propose_windows(plan, center, energies, requested_step, radius):
    comparable = [case["windows_ev"] for case in plan["cases"] if case["eligible"] and
                  all(case["windows_ev"][bound] == center[bound]
                      for bound in ("dis_froz_min", "dis_win_min"))]
    steps = {}
    for axis in UPPER_BOUNDS:
        nonzero = {round(abs(w[axis] - center[axis]), 10) for w in comparable} - {0}
        spacing = min(nonzero, default=None)
        step = requested_step if requested_step is not None else (spacing / 5 if spacing else 0.1)
        if step < 1e-10 or (spacing is not None and step >= spacing):
            raise ValueError(f"Fine step for {axis} must be smaller than the coarse spacing")
        steps[axis] = step

    already_planned = {key(case["windows_ev"]) for case in plan["cases"]}
    candidates = []
    finite_offsets = range(-radius, radius + 1)
    for i, j in itertools.product(finite_offsets, repeat=2):
        window = dict(center)
        for axis, offset in zip(UPPER_BOUNDS, (i, j)):
            window[axis] = round(center[axis] + steps[axis] * offset, 10)
        if key(window) in already_planned:
            continue
        checked = window_check(window, energies, plan["num_wann"])
        candidates.append({"windows_ev": window, **checked})
    return steps, candidates


def refine(coarse_dir, plan, backend, output_dir, spec_path=None, ident=None):
    spec = load_json(spec_path) if spec_path else {}
    fields = {"min_overlap", "overlap_error_ev", "step_ev", "radius", "allow_unconverged"}
    if not isinstance(spec, dict) or spec.keys() - fields:
        raise ValueError("Invalid refinement specification keys")
    threshold = finite_number(spec.get("min_overlap", 0.95))
    dft, config = scan_inputs(plan, backend)
    tolerance = finite_number(spec["overlap_error_ev"]) if "overlap_error_ev" in spec else (
        fit_quality.float_cfg(config, "fit_check", "max_allowed_near_fermi_error", 0.03))
    step = finite_number(spec["step_ev"]) if "step_ev" in spec else None
    radius = spec.get("radius", 1)
    allow_unconverged = spec.get("allow_unconverged", True)
    if (not 0 <= threshold <= 1 or tolerance < 0 or (step is not None and step <= 0)
            or type(radius) is not int or not 1 <= radius <= 4
            or not isinstance(allow_unconverged, bool)):
        raise ValueError("Invalid overlap thresholds, step, radius or convergence setting")
    if output_dir.exists():
        raise FileExistsError(output_dir)
    records = review_coarse(coarse_dir, plan, selected_cases(plan, ident), dft, config, tolerance)
    measured = [row for row in records if row["status"] == "measured"
                and row["validation_status"] != "fail" and row["crossing_consistent"]]
    converged = [row for row in measured if row["disentanglement"] and row["localisation"]]
    pool = converged or (measured if allow_unconverged else [])
    passing = [row for row in pool if row["overlap"] >= threshold]
    anchor = min(passing or pool, key=fit_order, default=None)
    result = {"schema_version": 1, "backend": backend, "energy_unit": "eV",
              "coarse_plan": str(coarse_dir / "plan.json"), "coarse_plan_sha256": digest(coarse_dir / "plan.json"),
              "num_wann": plan["num_wann"], "min_overlap": threshold, "overlap_error_ev": tolerance,
              "allow_unconverged": allow_unconverged, "anchor": anchor, "coarse_cases": records,
              "candidates": [], "prepare_spec": None, "status": "no_usable_candidate"}
    prepared = None
    if anchor is not None:
        result["status"] = "overlap_met"
        if anchor["overlap"] < threshold:
            seed = Path(plan["seed"])
            win, eig = (seed_file(seed, ext) for ext in (".win", ".eig"))
            if any(digest(path) != plan["source_sha256"][ext]
                   for path, ext in ((win, ".win"), (eig, ".eig"))):
                raise ValueError("The first spectrum or interface .win changed after coarse preparation")
            energies = read_eig(eig, math.prod(plan["mp_grid"]), plan["num_bands"])
            steps, candidates = propose_windows(plan, anchor["windows_ev"], energies, step, radius)
            valid = [candidate["windows_ev"] for candidate in candidates if candidate["eligible"]]
            result.update(step_ev=steps, candidates=candidates, status="no_feasible_points")
            if valid:
                result.update(status="below_threshold", prepare_spec=str(output_dir / "prepare.json"))
                prepared = {"seed": plan["seed"], "dft_band": plan["dft_band"], "windows_ev": valid,
                            "expected": {"num_wann": plan["num_wann"],
                                         "projections": projection_signature(win.read_text(encoding="utf-8-sig")),
                                         "eig_sha256": plan["source_sha256"][".eig"],
                                         "source_sha256": plan["source_sha256"]}}
    output_dir.mkdir(parents=True, exist_ok=False)
    if prepared is not None:
        atomic_json(output_dir / "prepare.json", prepared)
    atomic_json(output_dir / "refinement.json", result)
    return result

