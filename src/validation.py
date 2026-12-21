"""Preflight with the same file readers as the analysis, no fits or plots."""
from __future__ import annotations

import json
from . import workspace as ws, __version__
from .provenance import atomic_json, serializable


def preflight(args, cfg):
    task = args.for_task or cfg.get("task", "all").lower()
    if task in {"init", "menu", "check"}:
        task = "all"
    if task in {"fit_quality", "fit_check"}:
        from .fit_quality import validate_fit_inputs
        details = validate_fit_inputs(args)
    else:
        from . import utils as core
        ctx = core.Context(args.backend, task, cfg, ws.backend_input_dir(args.backend),
                           ws.backend_output_dir(args.backend), [])
        details = core.validate_core_inputs(ctx)
        details["warnings"] = list(dict.fromkeys(details.get("warnings", []) + ctx.warnings))
    return {"schema_version": 1, "version": __version__, "backend": args.backend, "target": task,
            "status": "ok", "details": details}


def check_and_record(args, cfg, run):
    target = ws.backend_output_dir(args.backend) / "input_check.json"
    try:
        result = preflight(args, cfg)
    except Exception as exc:
        atomic_json(target, {"schema_version": 1, "version": __version__, "backend": args.backend,
                             "target": args.for_task or cfg.get("task", "all"), "status": "error",
                             "error": str(exc), "run_id": run.data["run_id"]})
        raise
    result["run_id"] = run.data["run_id"]
    atomic_json(target, result)
    run.data["check_target"] = result["target"]
    run.data["warnings"].extend(result["details"].get("warnings", []))
    print(json.dumps(result, ensure_ascii=False, default=serializable, indent=2, allow_nan=False))
    return 0
