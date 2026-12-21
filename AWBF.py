#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""AWBF 1.1 CLI and bilingual menu. Window scans can run explicitly selected Wannier90 cases."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from src import __version__, workspace as ws
from src.config import read_settings
from src.provenance import Run
from src.validation import check_and_record

ANALYSES = ("projection", "band", "all", "fit_quality", "fit_check")
TASKS = ANALYSES + ("check", "init", "menu", "scan")


def parse_entry_args(argv=None):
    p = argparse.ArgumentParser(description="Auxiliary Wannier Band Fitting " + __version__,
                                epilog="all = projection + band. fit_quality reads existing Wannier bands.")
    p.add_argument("--version", action="version", version="AWBF " + __version__)
    p.add_argument("--task", choices=TASKS, help="Default: menu, or task from -in.")
    p.add_argument("--backend", choices=ws.BACKENDS, type=str.upper, help="Overrides backend in input.dat.")
    p.add_argument("--workdir", help="Directory containing input.dat (default: user_work beside AWBF.py or awbf.x).")
    p.add_argument("-in", "--input", dest="control", metavar="FILE",
                   help="Read a control file. Without --workdir use its parent as workspace.")
    p.add_argument("--for-task", choices=ANALYSES, help="Select the operation to verify with --task check.")
    p.add_argument("--dft-band", help="Explicit DFT file for fit_quality.")
    p.add_argument("--wannier-band", help="Explicit Wannier band file for fit_quality.")
    p.add_argument("--scan-action", choices=("scope", "prepare", "run", "rank", "refine"), help="Operation for --task scan.")
    p.add_argument("--scan-dir", help="Directory for scan inputs and results.")
    p.add_argument("--scan-spec", help="JSON specification for scope, prepare or refine.")
    p.add_argument("--refine-dir", help="Output directory for the refinement decision and optional next plan.")
    p.add_argument("--scan-case", help="Single case ID to run or to use as a refinement center.")
    p.add_argument("--wannier-exe", help="Path to an existing standalone Wannier90 executable.")
    return p.parse_args(argv)


def _run_core(args, run):
    from src import utils as core
    ctx = core.make_context(args)
    try:
        result = core.run_projection(ctx) if args.task in ("projection", "all") else None
        if args.task in ("band", "all"):
            core.run_band(ctx, result)
    finally:
        run.data["warnings"].extend(ctx.warnings)
        warnings_file = ctx.output_dir / "warnings.log"
        if ctx.output_dir.is_dir() and (ctx.warnings or warnings_file.is_file()):
            core.write_text(warnings_file, "".join(w + "\n" for w in dict.fromkeys(ctx.warnings)))
    return 0


def _collect_results(args, run):
    summaries = {"projection": ["projection_suggestion"], "band": ["band_suggestion"],
                 "all": ["projection_suggestion", "band_suggestion"],
                 "fit_quality": ["fit_quality"], "fit_check": ["fit_quality"]}
    for name in summaries.get(args.task, []):
        data = json.loads((run.out / (name + ".json")).read_text(encoding="utf-8"))
        run.data["warnings"].extend(data.get("warnings", []))
        run.data.setdefault("results", {})[name] = {
            key: data[key] for key in ("fermi_energy", "fermi_source", "quality", "validation_status",
                                      "input_fingerprint", "near_rmse", "overall_rmse") if key in data}


def execute(args, cfg, lang="zh"):
    if args.task == "scan":
        from src import scan
        ws.require_workspace()
        return scan.execute(args)
    scan_options = (args.scan_action, args.scan_dir, args.scan_spec, args.scan_case, args.wannier_exe, args.refine_dir)
    if any(scan_options):
        raise ValueError("Scan arguments require --task scan")
    run = Run(args)
    rc, problem = 1, None
    try:
        if args.task == "init":
            created = ws.init_workspace()
            print(("Created" if created else "Kept") + " input.dat: " + str(ws.INPUT_DAT))
            print("Inputs:", ws.INPUTS_FILE, "\nOutputs:", ws.OUTPUTS_FILE)
            rc = 0
        else:
            ws.require_workspace()
            if args.for_task and args.task != "check":
                raise ValueError("--for-task 需与 --task check 一起使用")
            target = args.for_task or (cfg.get("task", "all").lower() if args.task == "check" else args.task)
            if (args.dft_band or args.wannier_band) and target not in ("fit_check", "fit_quality"):
                raise ValueError("显式能带路径仅用于 fit_quality 或其预检")
            if target in ("projection", "all", "band") and cfg.get("fermi_energy", "auto").lower() != "auto":
                run.data["warnings"].append("手动指定 fermi_energy = " + cfg["fermi_energy"] + " eV，请核实材料和能量参考。")
            print(f"AWBF {__version__} | {args.backend} | {args.task} | {ws.INPUT_DAT}", file=sys.stderr)
            if args.task == "check":
                rc = check_and_record(args, cfg, run)
            elif args.task in ("fit_quality", "fit_check"):
                if cfg.get("enable", "true").lower() in {"false", "0", "no", "off", "n"}:
                    run.data["status"] = "skipped"
                    print("fit_check.enable = false，跳过拟合质量分析。")
                    rc = 0
                else:
                    from src.fit_quality import run_feature_three
                    rc = run_feature_three(args)
            else:
                rc = _run_core(args, run)
            if rc == 0 and run.data["status"] != "skipped":
                _collect_results(args, run)
            if rc:
                problem = "任务返回非零状态，请检查输入和标准错误。"
            elif args.task != "check" and run.data["status"] != "skipped":
                print("Output directory:", run.out)
                print("Done.")
    except (Exception, SystemExit) as exc:
        rc, problem = 1, str(exc)
        print("ERROR:", problem, file=sys.stderr)
    finally:
        run.data["warnings"] = list(dict.fromkeys(run.data["warnings"]))
        for warning in run.data["warnings"]:
            print("WARNING:", warning, file=sys.stderr)
        run.finish(rc, problem)
    return rc


def menu(args):
    try:
        lang = "en" if input("1) 中文   2) English\n> ").strip() == "2" else "zh"
    except EOFError:
        return 0
    actions = {"1": "projection", "2": "band", "3": "fit_quality", "5": "init", "6": "check"}
    msg = (("1) Orbital contributions and projections\n2) Band and window suggestions\n"
            "3) Fit quality\n4) Fitting scan\n5) Initialize workspace\n"
            "6) Check input data\n0) Exit") if lang == "en" else
           ("1) 费米能级附近轨道贡献与投影推荐\n2) 拟合能带和窗口建议\n3) 拟合质量分析\n"
            "4) 拟合扫描\n5) 初始化工作区\n6) 检查输入数据\n0) 退出"))
    while True:
        try:
            print(f"\nAWBF {__version__} | {ws.USER_WORK}\n{msg}")
            choice = input("> ").strip()
            if choice == "0":
                print("Exit." if lang == "en" else "已退出。")
                return 0
            if choice == "4":
                item = argparse.Namespace(**vars(args))
                cfg = ws.configure(args.workdir, args.control)
                item.backend = args.backend or cfg.get("backend", "QE").upper()
                item.task = "scan"
                operation = input("1) Prepare   2) Rank   3) Scope   4) Refine\n> " if lang == "en" else "1) 准备扫描   2) 汇总结果   3) 从首算圈定范围   4) 根据重合度生成细扫\n> ").strip()
                item.scan_action = {"1": "prepare", "2": "rank", "3": "scope", "4": "refine"}.get(operation)
                if not item.scan_action:
                    continue
                item.scan_dir = input("Scan directory: " if lang == "en" else "扫描目录：").strip()
                if operation == "4":
                    item.refine_dir = input("Refinement output directory: " if lang == "en" else "细扫输出目录：").strip()
                    item.scan_spec = input("Refinement JSON [Enter for defaults]: " if lang == "en"
                                           else "细扫配置 JSON［回车使用默认值］：").strip() or None
                else:
                    item.scan_spec = input("Spec JSON: " if lang == "en" else "扫描 JSON：").strip() if operation in ("1", "3") else None
                execute(item, cfg, lang)
                continue
            if choice not in actions:
                print("Invalid selection." if lang == "en" else "无效选择。")
                continue
            item = argparse.Namespace(**vars(args))
            item.task, item.for_task = actions[choice], None
            cfg = ws.configure(args.workdir, args.control)
            if choice != "5":
                item.backend = {"1": "VASP", "2": "QE", "3": "EPW"}.get(
                    input("1) VASP   2) QE   3) EPW\n> ").strip())
                if item.backend is None:
                    print("Invalid backend." if lang == "en" else "无效后端。")
                    continue
                if choice == "6":
                    item.for_task = {"1": "projection", "2": "band", "3": "fit_quality", "": "all"}.get(
                        input("1) projection   2) band   3) fit_quality   [Enter] all\n> ").strip())
                    if not item.for_task:
                        print("Invalid selection." if lang == "en" else "无效选择。")
                        continue
            execute(item, cfg, lang)
        except EOFError:
            return 0
        except Exception as exc:
            print("ERROR:", exc, file=sys.stderr)


def main(argv=None):
    args = parse_entry_args(argv)
    try:
        cfg = ws.configure(args.workdir, args.control)
        args.backend = args.backend or cfg.get("backend", "QE").upper()
        args.task = args.task or (cfg.get("task", "all").lower() if args.control else "menu")
        if args.task == "menu":
            return menu(args)
        return execute(args, cfg)
    except Exception as exc:
        print("ERROR:", exc, file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
