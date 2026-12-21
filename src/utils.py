#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""功能一、二的数据读取、验证与分析流程。

本程序只读取已有 VASP/QE/EPW 输出文件，给出 Wannier90 初始 projections、
num_wann、dis_win 和 dis_froz 建议；不会调用任何第一性原理或 Wannier 程序。
"""

from __future__ import annotations

import argparse
import csv
import math
import re
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np
from .models import Context, StructureInfo, PdosResult, BandData
from .empirical import (
    ORBITAL_DEGENERACY, count_num_wann, choose_until, anisotropy_projection,
    build_recommendations, find_gap_below, window_for_recommendation,
)
from .plotting import (
    setup_plot, save_fig, plot_pdos, plot_bar, plot_band, plot_band_windows,
    band_plot_options, trunc1, cfg_bool, cfg_float,
)
from .default_inputs import DEFAULT_INPUTS_DAT
from . import workspace
from . import projection_validation as checks
from .config import read_settings

APP_ROOT = Path(__file__).resolve().parents[1]
FLOAT_RE = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][-+]?\d+)?"
SUB_ORBITAL_GROUP = {
    "s": "s",
    "px": "p",
    "py": "p",
    "pz": "p",
    "p": "p",
    "dxy": "d",
    "dyz": "d",
    "dz2": "d",
    "dxz": "d",
    "dx2-y2": "d",
    "d": "d",
    "f": "f",
}
DEFAULT_INPUT = DEFAULT_INPUTS_DAT


def write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def fmt_fermi(value: float) -> str:
    return str(value)


def strip_comment(line: str) -> str:
    return line.split("#", 1)[0].strip()


def parse_input(path: Path) -> Dict[str, str]:
    return read_settings(path)


def resolve_path(text: str, base: Path) -> Path:
    path = Path(text).expanduser()
    return path if path.is_absolute() else (base / path)


def make_context(args: argparse.Namespace) -> Context:
    cfg = read_settings(workspace.INPUT_DAT)
    backend = (args.backend or cfg.get("backend", "VASP")).upper()
    task = (args.task or cfg.get("task", "all")).lower()
    if backend not in {"VASP", "QE", "EPW"}:
        raise ValueError("backend 只能是 VASP、QE 或 EPW。")
    if task not in {"projection", "band", "all"}:
        raise ValueError("task 只能是 projection、band 或 all。")
    if not workspace.backend_input_dir(backend).is_dir():
        raise FileNotFoundError(f"缺少输入目录：{workspace.backend_input_dir(backend)}")
    return Context(
        backend=backend,
        task=task,
        cfg=cfg,
        input_dir=workspace.backend_input_dir(backend),
        output_dir=workspace.backend_output_dir(backend),
        warnings=[],
    )


def find_first(directory: Path, names: Sequence[str]) -> Optional[Path]:
    return checks.unique_file(directory, names)


def _structure(path: Path, atoms: List[str]) -> StructureInfo:
    if not atoms:
        raise ValueError(f"无法从 {path} 读取原子。")
    elements = {}
    for atom in atoms:
        elements[atom] = elements.get(atom, 0) + 1
    return StructureInfo(path, elements, formula_from_elements(elements), atoms)


def parse_vasp_structure(directory: Path, path: Optional[Path] = None) -> StructureInfo:
    path = path or find_first(directory, ["POSCAR", "CONTCAR"])
    if not path:
        raise FileNotFoundError("缺少 VASP 结构文件 POSCAR 或 CONTCAR。")
    lines = path.read_text(encoding="utf-8-sig", errors="replace").splitlines()
    if len(lines) < 8:
        raise ValueError(f"{path} 中缺少 VASP 结构字段。")
    names, counts = [line.split("!")[0].split() for line in lines[5:7]]
    if (not names or len(names) != len(counts)
            or not all(re.fullmatch(r"[A-Z][a-z]?", item) for item in names)
            or not all(c.isdigit() and int(c) > 0 for c in counts)):
        raise ValueError(f"{path} 元素名或原子数不合法。")
    start = 9 if lines[7].strip().lower().startswith("s") else 8
    n_atoms = sum(map(int, counts))
    if not lines[start - 1].strip().lower().startswith(("d", "c", "k")) or len(lines) < start + n_atoms:
        raise ValueError(f"{path} 缺少坐标类型或原子坐标。")
    for row in lines[start:start + n_atoms]:
        if len(row.split()) < 3:
            raise ValueError(f"{path} 原子坐标不完整。")
        for x in row.split()[:3]:
            checks.finite(x, f"{path} 坐标")
    return _structure(path, [name for name, count in zip(names, counts) for _ in range(int(count))])


def parse_qe_structure(directory: Path, path: Optional[Path] = None) -> StructureInfo:
    path = path or find_first(directory, ["scf.in", "relax.in", "vc-relax.in"])
    if not path:
        raise FileNotFoundError("缺少含 ATOMIC_POSITIONS 的 QE 结构输入文件。")
    lines = [strip_comment(raw.split("!", 1)[0]) for raw in
             path.read_text(encoding="utf-8-sig", errors="replace").splitlines()]
    starts = [i for i, line in enumerate(lines) if re.match(r"^ATOMIC_POSITIONS\b", line, re.I)]
    if len(starts) != 1:
        raise ValueError(f"{path} 必须含唯一的 ATOMIC_POSITIONS 块。")
    nat = re.search(r"\bnat\s*=\s*(\d+)\b", "\n".join(lines), re.I)
    atoms = []
    for line in lines[starts[0] + 1:]:
        if not line:
            continue
        parts = line.split()
        if not re.fullmatch(r"[A-Z][a-z]?[0-9_-]*", parts[0]):
            break
        if len(parts) < 4:
            raise ValueError(f"{path} 原子坐标不完整：{line}")
        for x in parts[1:4]:
            checks.finite(x, f"{path} 坐标")
        atoms.append(parts[0])
    if nat and len(atoms) != int(nat.group(1)):
        raise ValueError(f"{path} 的 ATOMIC_POSITIONS 原子数与 nat 不符。")
    return _structure(path, atoms)


def _read_structure(ctx: Context, required=True):
    path = checks.structure_file(ctx, required)
    if path is None:
        return StructureInfo(None, {}, "unknown")
    parse = parse_vasp_structure if ctx.backend == "VASP" else parse_qe_structure
    return parse(ctx.input_dir, path)


def formula_from_elements(elements: Dict[str, int]) -> str:
    if not elements:
        return "unknown"
    chunks = []
    for element, count in elements.items():
        chunks.append(element if count == 1 else f"{element}{count}")
    return "".join(chunks)


def read_fermi(ctx: Context) -> float:
    return checks.fermi_and_source(ctx)[0]


def detect_spin(ctx: Context) -> Tuple[str, bool]:
    mode = ctx.cfg.get("spin_mode", "auto").strip().lower()
    if mode != "auto":
        return mode, mode in {"soc", "soc_noncollinear", "spinor"}
    # VASP always prints LSORBIT and LNONCOLLINEAR, including false settings.
    paths = [checks.fermi_file(ctx, required=False)]
    if ctx.backend != "VASP":
        paths.append(checks.structure_file(ctx))
    soc = noncollinear = polarized = False
    for path in paths:
        if not path:
            continue
        with path.open(encoding="utf-8", errors="replace") as handle:
            for raw in handle:
                line = strip_comment(raw.split("!", 1)[0]).lower()
                for key, value in re.findall(r"\b(lsorbit|lspinorb|lnoncollinear|noncolin|ispin|nspin)\s*=\s*\.?(\w+)", line):
                    enabled = value in {"true", "t", "1"}
                    if key in {"lsorbit", "lspinorb"}:
                        soc = enabled
                    elif key in {"lnoncollinear", "noncolin"}:
                        noncollinear = enabled
                    else:
                        polarized = value == "2"
    if soc:
        return "soc_noncollinear", True
    if noncollinear:
        return "noncollinear", False
    return ("spin_polarized" if polarized else "nonspin"), False


def is_relative_energy(energies: np.ndarray, fermi: float) -> bool:
    if len(energies) == 0:
        return False
    lo, hi = float(np.nanmin(energies)), float(np.nanmax(energies))
    return not (lo <= fermi <= hi) and (lo <= 0.0 <= hi)


def convert_to_absolute_energy(
    code_type: str,
    file_role: str,
    energy: np.ndarray,
    efermi: Optional[float] = None,
) -> np.ndarray:
    """Convert band energies to the absolute, non-EF-subtracted scale."""
    if code_type.lower() == "vasp" and file_role.lower() == "dft":
        if efermi is None:
            raise ValueError("VASP BAND.dat requires efermi to add back the Fermi energy.")
        return energy + efermi
    return energy


def read_numeric_table(path: Path) -> Tuple[List[str], np.ndarray]:
    header: List[str] = []
    rows: List[List[float]] = []
    for number, raw in enumerate(path.read_text(encoding="utf-8-sig", errors="replace").splitlines(), 1):
        line = raw.strip()
        if not line:
            continue
        if line.startswith("#"):
            tokens = line.lstrip("#").split()
            if tokens and any(token.lower().startswith(("energy", "e(")) for token in tokens):
                header = tokens
            continue
        parts = line.split("#", 1)[0].split()
        if rows and len(parts) != len(rows[0]):
            raise ValueError(f"{path}:{number} PDOS 列数不一致。")
        try:
            row = [float(x.replace("D", "E").replace("d", "e")) for x in parts]
        except ValueError as exc:
            raise ValueError(f"{path}:{number} PDOS 含非法数值。") from exc
        rows.append(row)
    if not rows or len(rows[0]) < 2:
        raise ValueError(f"{path} PDOS 数据为空或缺列。")
    data = np.asarray(rows, dtype=float)
    if not np.isfinite(data).all():
        raise ValueError(f"{path} PDOS 包含 NaN 或 Inf。")
    return header, data


def _pdos_grid(ctx, path, energies, fermi, reference):
    if is_relative_energy(energies, fermi):
        energies = energies + fermi
        msg = "按原能量识别规则将相对能量 PDOS 加上 E_F，请核对文件的能量零点。"
        if msg not in ctx.warnings:
            ctx.warnings.append(msg)
    lo, hi = fermi_interval(ctx, fermi)
    checks.validate_energy_grid(path, energies, (lo, hi), reference)
    if reference is None and (lo < energies[0] - 1e-7 or hi > energies[-1] + 1e-7):
        ctx.warnings.append(f"PDOS 数据范围 [{energies[0]}, {energies[-1]}] eV 未完整覆盖积分窗口 "
                            f"[{lo}, {hi}] eV，按原规则仅积分实际网格点。")
    return energies


def integrate_vasp_pdos(ctx: Context, fermi: float) -> Tuple[List[Dict[str, object]], Dict[str, Tuple[np.ndarray, np.ndarray]]]:
    rows: List[Dict[str, object]] = []
    curves: Dict[str, Tuple[np.ndarray, np.ndarray]] = {}
    reference = None
    for path in checks.pdos_files(ctx):
        header, data = read_numeric_table(path)
        element = parse_element_from_name(path.name)
        if not element:
            raise ValueError(f"{path} 无法识别元素。")
        energies = _pdos_grid(ctx, path, data[:, 0], fermi, reference)
        reference = energies
        if (header and len(header) != data.shape[1]) or (not header and data.shape[1] > 11):
            raise ValueError(f"{path} PDOS 列数与表头或受支持的轨道顺序不一致。")
        column_names = normalize_vasp_columns(header, data.shape[1])
        if any(name.lower() not in set(SUB_ORBITAL_GROUP) | {"dx2", "tot", "total"} for name in column_names[1:]):
            raise ValueError(f"{path} PDOS 轨道列不支持，请检查自旋和轨道格式。")
        total_curve = np.zeros_like(energies)
        for index, orbital in enumerate(column_names[1:], start=1):
            if orbital.lower() in {"tot", "total"}:
                continue
            values = np.maximum(data[:, index], 0.0)
            total_curve += values
            rows.append(make_pdos_row(ctx.backend, element, "", orbital, "none", energies, values, fermi, ctx))
        curves[element] = (energies, total_curve)
    return rows, curves


def normalize_vasp_columns(header: Sequence[str], width: int) -> List[str]:
    if len(header) >= width:
        names = list(header[:width])
        names[0] = "Energy"
        return names
    default = ["Energy", "s", "py", "pz", "px", "dxy", "dyz", "dz2", "dxz", "dx2-y2", "tot"]
    if width <= len(default):
        return default[:width]
    return ["Energy"] + [f"orb{i}" for i in range(1, width)]


def parse_element_from_name(name: str) -> Optional[str]:
    match = re.search(r"PDOS[_-]?([A-Z][a-z]?)", name)
    if match:
        return match.group(1)
    match = re.search(r"\(([A-Z][a-z]?)\)", name)
    if match:
        return match.group(1)
    match = re.match(r"([A-Z][a-z]?)\.", name)
    return match.group(1) if match else None


def integrate_qe_pdos(ctx: Context, fermi: float) -> Tuple[List[Dict[str, object]], Dict[str, Tuple[np.ndarray, np.ndarray]]]:
    rows: List[Dict[str, object]] = []
    curve_acc: Dict[str, Tuple[np.ndarray, np.ndarray]] = {}
    reference = None
    for path in checks.pdos_files(ctx):
        parsed = checks.qe_pdos_name(path)
        atom_index, element, shell = parsed["atom"], parsed["element"], parsed["shell"]
        _header, data = read_numeric_table(path)
        if shell == "f" or data.shape[1] != 2 + ORBITAL_DEGENERACY[shell]:
            raise ValueError(f"{path.name} 的 PDOS 列数或壳层不受支持，预期 E、LDOS、各分轨道列（非自旋 s/p/d）。")
        energies = _pdos_grid(ctx, path, data[:, 0], fermi, reference)
        reference = energies
        orbital_columns = qe_orbital_columns(shell, data.shape[1] - 1)
        total_curve = np.zeros_like(energies)
        for orbital, column in orbital_columns:
            values = np.maximum(data[:, column], 0.0)
            total_curve += values
            rows.append(make_pdos_row(ctx.backend, element, atom_index, orbital, "none", energies, values, fermi, ctx))
        if element in curve_acc:
            old_e, old_v = curve_acc[element]
            if len(old_v) == len(total_curve):
                curve_acc[element] = (old_e, old_v + total_curve)
        else:
            curve_acc[element] = (energies, total_curve)
    return rows, curve_acc


def qe_orbital_columns(shell: str, ncols_after_energy: int) -> List[Tuple[str, int]]:
    # QE projwfc 输出常见为 E, ldos, 分轨道...；这里跳过 ldos，按文档规定 pz,px,py / dz2,dxz,dyz,dx2-y2,dxy。
    if shell == "s":
        return [("s", ncols_after_energy)] if ncols_after_energy >= 1 else []
    if shell == "p":
        names = ["pz", "px", "py"]
        start = max(1, ncols_after_energy - 2)
        return [(name, start + i) for i, name in enumerate(names) if start + i <= ncols_after_energy]
    if shell == "d":
        names = ["dz2", "dxz", "dyz", "dx2-y2", "dxy"]
        start = max(1, ncols_after_energy - 4)
        return [(name, start + i) for i, name in enumerate(names) if start + i <= ncols_after_energy]
    return [(shell, ncols_after_energy)]


def make_pdos_row(
    backend: str,
    element: str,
    atom_index: object,
    orbital: str,
    spin_channel: str,
    energies: np.ndarray,
    values: np.ndarray,
    fermi: float,
    ctx: Context,
) -> Dict[str, object]:
    low, high = fermi_interval(ctx, fermi)
    mask = (energies >= low) & (energies <= high)
    if np.count_nonzero(mask) >= 2:
        integrate = getattr(np, "trapezoid", None) or np.trapz
        weight = float(integrate(values[mask], energies[mask]))
        if not math.isfinite(weight):
            raise ValueError("PDOS 积分结果不是有限数值。")
    else:
        weight = 0.0
    return {
        "backend": backend,
        "element": element,
        "atom_index": atom_index,
        "orbital": orbital,
        "orbital_group": SUB_ORBITAL_GROUP.get(orbital, orbital),
        "spin_channel": spin_channel,
        "integral_weight": max(weight, 0.0),
        "percent": 0.0,
    }


def fermi_interval(ctx: Context, fermi: float) -> Tuple[float, float]:
    parts = ctx.cfg.get("fermi_interval", "-2 2").replace(",", " ").split()
    if len(parts) != 2:
        raise ValueError("fermi_interval 需要两个有限数值。")
    lo, hi = [checks.finite(x, "fermi_interval") for x in parts]
    if lo >= hi:
        raise ValueError("fermi_interval 必须递增。")
    return checks.finite(fermi + lo, "fermi_interval"), checks.finite(fermi + hi, "fermi_interval")


def aggregate_pdos(rows: List[Dict[str, object]]) -> List[Dict[str, object]]:
    grouped: Dict[Tuple[str, str], float] = {}
    total = sum(float(row["integral_weight"]) for row in rows)
    if not math.isfinite(total) or total <= 0:
        raise ValueError("费米窗口内的 PDOS 总权重为零或无效，无法推荐轨道。")
    for row in rows:
        key = (str(row["element"]), str(row["orbital_group"]))
        grouped[key] = grouped.get(key, 0.0) + float(row["integral_weight"])
    summary = [
        {
            "backend": rows[0]["backend"] if rows else "",
            "element": element,
            "orbital_group": orbital,
            "integral_weight": weight,
            "percent": 100.0 * weight / total if total > 0 else 0.0,
        }
        for (element, orbital), weight in grouped.items()
    ]
    summary.sort(key=lambda item: float(item["integral_weight"]), reverse=True)
    for row in rows:
        row["percent"] = 100.0 * float(row["integral_weight"]) / total if total > 0 else 0.0
    return summary


def _projection_provenance(ctx):
    pdos = checks.pdos_files(ctx)
    ef, source = checks.fermi_and_source(ctx)
    structure = _read_structure(ctx)
    checks.validate_sources(ctx, structure, pdos)
    files = [structure.structure_file]
    if source != "input.dat:fermi_energy" or ctx.cfg.get("spin_mode", "auto").lower() == "auto":
        files.append(checks.fermi_file(ctx, required=False))
    settings = {
        "fermi_interval": list(fermi_interval(ctx, 0.0)),
        "projection_threshold_1": float(ctx.cfg.get("projection_threshold_1", "0.85")),
        "projection_threshold_2": float(ctx.cfg.get("projection_threshold_2", "0.95")),
        "orbital_anisotropy_ratio": float(ctx.cfg.get("orbital_anisotropy_ratio", "3.0")),
        "spin_mode": ctx.cfg.get("spin_mode", "auto"),
    }
    meta = checks.provenance(ctx, "projection", ef, source, files + pdos, settings)
    return structure, meta


def _calculate_projection(ctx: Context) -> PdosResult:
    structure, meta = _projection_provenance(ctx)
    fermi = meta["fermi_energy"]
    spin_mode, soc = detect_spin(ctx)
    if ctx.backend == "VASP":
        detail_rows, curves = integrate_vasp_pdos(ctx, fermi)
    else:
        detail_rows, curves = integrate_qe_pdos(ctx, fermi)
    summary_rows = aggregate_pdos(detail_rows)
    e_min, e_max = fermi_interval(ctx, fermi)
    result = PdosResult(
        fermi_energy=fermi,
        e_min=e_min,
        e_max=e_max,
        structure=structure,
        spin_mode=spin_mode,
        soc=soc,
        detail_rows=detail_rows,
        summary_rows=summary_rows,
        energy_curves=curves,
        recommendations=[],
        provenance=meta,
    )
    result.recommendations = build_recommendations(ctx, result)
    return result


def run_projection(ctx: Context) -> PdosResult:
    result = _calculate_projection(ctx)
    write_projection_outputs(ctx, result)
    return result


def write_csv(path: Path, rows: Sequence[Dict[str, object]], columns: Sequence[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(columns))
        writer.writeheader()
        for row in rows:
            writer.writerow({col: row.get(col, "") for col in columns})


def write_projection_outputs(ctx: Context, result: PdosResult) -> None:
    write_csv(
        ctx.output_dir / "pdos_integrated_detail.csv",
        result.detail_rows,
        ["backend", "element", "atom_index", "orbital", "spin_channel", "integral_weight", "percent"],
    )
    write_csv(
        ctx.output_dir / "pdos_integrated_summary.csv",
        result.summary_rows,
        ["backend", "element", "orbital_group", "integral_weight", "percent"],
    )
    write_text(ctx.output_dir / "projection_suggestion.md", projection_markdown(ctx, result))
    plot_pdos(ctx, result)
    plot_bar(
        ctx.output_dir / "pdos_orbital_bar1",
        [
            (f"{row['element']}_{row['orbital']}", float(row["percent"]))
            for row in sorted(result.detail_rows, key=lambda r: float(r["percent"]), reverse=True)
        ],
        "Detailed orbital contribution near Fermi level",
    )
    plot_bar(
        ctx.output_dir / "pdos_orbital_bar2",
        [
            (f"{row['element']}_{row['orbital_group']}", float(row["percent"]))
            for row in result.summary_rows
        ],
        "Shell contribution near Fermi level",
    )


    grid = next(iter(result.energy_curves.values()))[0]
    report = dict(result.provenance, formula=result.structure.formula, elements=result.structure.elements,
                  atoms=result.structure.atoms, spin_mode=result.spin_mode, soc=result.soc,
                  energy_reference="absolute_eV", fermi_interval_eV=[result.e_min, result.e_max],
                  pdos_range_eV=[float(grid[0]), float(grid[-1])], summary=result.summary_rows,
                  recommendations=result.recommendations, warnings=list(ctx.warnings))
    checks.write_report(ctx.output_dir / "projection_suggestion.json", report)


def projection_markdown(ctx: Context, result: PdosResult) -> str:
    pdos_files = checks.pdos_files(ctx)
    lines = [
        "# Projection Suggestion",
        "",
        "## 1. 读取情况",
        "",
        f"- Backend: {ctx.backend}",
        f"- Input directory: {ctx.input_dir}",
        f"- Structure file: {result.structure.structure_file or 'not found'}",
        f"- PDOS files: {len(pdos_files)} files",
        f"- Fermi energy: {fmt_fermi(result.fermi_energy)} eV",
        f"- Fermi source: {result.provenance.get('fermi_source', 'unspecified')}",
        f"- Fermi interval: [{result.e_min:.6f}, {result.e_max:.6f}] eV",
        f"- Spin mode: {result.spin_mode}",
        f"- SOC: {result.soc}",
        f"- Formula: {result.structure.formula}",
        f"- Elements and atom numbers: {result.structure.elements or 'unknown'}",
        "",
        "## 2. PDOS contribution near Fermi level",
        "",
        "| Rank | Element | Orbital | Weight | Percent |",
        "|---:|---|---|---:|---:|",
    ]
    for idx, row in enumerate(result.summary_rows, start=1):
        lines.append(
            f"| {idx} | {row['element']} | {row['orbital_group']} | "
            f"{float(row['integral_weight']):.6g} | {float(row['percent']):.2f}% |"
        )
    if not result.summary_rows:
        lines.append("| 1 | - | - | 0 | 0.00% |")
        lines += [
            "",
            "Warning: The total PDOS weight in the selected Fermi interval is zero.",
            "Please check the PDOS files or fermi_interval setting.",
        ]
    lines += ["", "## 3. Recommended projections", ""]
    for rec in result.recommendations:
        lines += [
            f"### Recommended projections {rec['index']}: {rec['title']}",
            "",
            f"Fermi_energy = {fmt_fermi(result.fermi_energy)} eV",
            "",
            f"num_wann = {rec['num_wann']}",
            "",
            "begin projections",
            *[str(item) for item in rec["projections"]],
            "end projections",
            "",
            "Reason:",
            f"- {rec['reason']}",
            f"- 当前累计贡献约为 {100.0 * float(rec['cumulative']):.2f}%。",
            "",
        ]
    if len(result.recommendations) < 3:
        lines += [
            "### Recommended projections 3: Orbital-resolved recommendation",
            "",
            "No strong orbital anisotropy was detected under the current threshold.",
            "",
        ]
    lines += [
        "## 4. Notes",
        "",
        "- The fermi_interval is defined relative to the Fermi energy.",
        "- All plotted energies are absolute energies and are not shifted by Fermi energy.",
        "- The recommended num_wann is counted from orbital degeneracy.",
        "- For SOC or noncollinear calculations, please manually check whether spinor-related settings require further adjustment.",
    ]
    if result.soc:
        lines.append("- 注意：检测到 SOC 或 noncollinear 计算。当前 num_wann 按轨道数统计，请自行检查是否需要考虑 spinor 自由度。")
    if ctx.warnings:
        lines += ["", "## Warnings", ""]
        lines += [f"- {warning}" for warning in ctx.warnings]
    return "\n".join(lines) + "\n"


def parse_projection_file(path: Path) -> Tuple[float, List[Dict[str, object]]]:
    if not path.exists():
        raise FileNotFoundError("projection_suggestion.md not found and function 1 failed.")
    text = path.read_text(encoding="utf-8")
    fermi_match = re.search(r"Fermi_energy\s*=\s*([-+0-9. Ee]+)", text)
    if not fermi_match:
        fermi_match = re.search(r"Fermi energy:\s*([-+0-9. Ee]+)", text)
    fermi = float(fermi_match.group(1).split()[0]) if fermi_match else math.nan
    recs: List[Dict[str, object]] = []
    for block in re.split(r"### Recommended projections ", text)[1:]:
        head = block.splitlines()[0].strip()
        index = int(re.match(r"(\d+)", head).group(1)) if re.match(r"(\d+)", head) else len(recs) + 1
        num_match = re.search(r"num_wann\s*=\s*(\d+)", block)
        proj_match = re.search(r"begin projections\s*(.*?)\s*end projections", block, re.S)
        if not num_match or not proj_match:
            continue
        projections = [line.strip() for line in proj_match.group(1).splitlines() if line.strip()]
        recs.append({"index": index, "num_wann": int(num_match.group(1)), "projections": projections})
    return fermi, recs


def manual_num_band_recommendations(ctx: Context) -> List[Dict[str, object]]:
    value = ctx.cfg.get("num_band", "auto").strip()
    if value.lower() == "auto":
        raise ValueError(
            "功能二未找到可验证的 projection_suggestion.json，且 input.dat 中 num_band=auto。"
            "请先运行功能一，或在功能二区域手动设置 num_band 为整数。"
        )
    try:
        parsed = checks.finite(value, "num_band")
        if not parsed.is_integer():
            raise ValueError("num_band 必须为整数。")
        num_band = int(parsed)
    except ValueError as exc:
        raise ValueError(f"input.dat 中 num_band 无法解析为整数：{value}") from exc
    if num_band <= 0:
        raise ValueError("input.dat 中 num_band 必须为正整数。")
    ctx.warnings.append("功能二使用显式 num_band，未从已有投影报告读取轨道。")
    return [
        {
            "index": 1,
            "num_wann": num_band,
            "projections": [f"manual_num_band = {num_band}"],
        }
    ]


def read_band(ctx: Context, fermi: float) -> BandData:
    if ctx.backend == "VASP":
        path = resolve_auto_file(ctx, ctx.cfg.get("vasp_band_file", "auto"), ["BAND.dat", "Band.dat", "band.dat"])
        kpath = resolve_auto_file(ctx, ctx.cfg.get("vasp_klabels_file", "auto"), ["KLABELS"], required=False)
    else:
        path = resolve_auto_file(ctx, ctx.cfg.get("qe_band_gnu", "auto"), ["band.dat.gnu"])
        kpath = resolve_auto_file(ctx, ctx.cfg.get("qe_kpath_file", "auto"), ["band.out", "bands.out", "fit.in"], required=False)
    bands, kdist = parse_band_file(path)
    band_array = convert_to_absolute_energy(ctx.backend, "dft", np.asarray(bands, dtype=float), fermi)
    if not np.isfinite(band_array).all():
        raise ValueError(f"{path} 非有限能带能量。")
    return BandData(path=path, k_distances=kdist, bands=band_array.tolist(),
                    high_symmetry=parse_klabels(kpath), labels_path=kpath)


def read_eigenval_energy_range(path: Optional[Path]) -> Optional[Tuple[float, float]]:
    if not path or not path.exists():
        return None
    values: List[float] = []
    for raw in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        parts = raw.split()
        if len(parts) < 3:
            continue
        try:
            band_index = int(parts[0])
            energy = float(parts[1].replace("D", "E"))
        except ValueError:
            continue
        if band_index >= 1:
            values.append(energy)
    if not values:
        return None
    return min(values), max(values)


def detect_vasp_relative_band(ctx: Context, flat: np.ndarray, fermi: float, fallback: bool) -> bool:
    eigenval = resolve_auto_file(ctx, ctx.cfg.get("vasp_eigenval_file", "auto"), ["EIGENVAL"], required=False)
    eigen_range = read_eigenval_energy_range(eigenval)
    if not eigen_range:
        return fallback
    raw_range = (float(np.nanmin(flat)), float(np.nanmax(flat)))
    shifted_range = (raw_range[0] + fermi, raw_range[1] + fermi)
    raw_error = abs(raw_range[0] - eigen_range[0]) + abs(raw_range[1] - eigen_range[1])
    shifted_error = abs(shifted_range[0] - eigen_range[0]) + abs(shifted_range[1] - eigen_range[1])
    if shifted_error + 1e-4 < raw_error:
        return True
    if raw_error + 1e-4 < shifted_error:
        return False
    return fallback


def resolve_auto_file(ctx: Context, value: str, names: Sequence[str], required: bool = True) -> Optional[Path]:
    return checks.source_path(ctx, value, names, required)


def parse_band_file(path: Path) -> Tuple[List[List[float]], List[float]]:
    """Read multicolumn tables or blank-separated bands, including snake paths."""
    blocks = []
    current = []
    width = None
    declared = None
    with path.open(encoding="utf-8-sig", errors="replace") as handle:
        for lineno, raw in enumerate(handle, 1):
            line = raw.strip()
            if not line or line.startswith("#"):
                if current and width == 2 and (not line or "band-index" in line.lower()):
                    blocks.append(current)
                    current = []
                match = re.search(r"NKPTS\s*&\s*NBANDS\s*:\s*(\d+)\s+(\d+)", line, re.I)
                if match:
                    declared = tuple(map(int, match.groups()))
                continue
            fields = line.split("#", 1)[0].split()
            if width is None:
                width = len(fields)
            if len(fields) != width or width < 2:
                raise ValueError(f"{path}:{lineno} 能带数据列数不一致或不足。")
            try:
                row = [float(v.replace("D", "E").replace("d", "e")) for v in fields]
            except ValueError as exc:
                raise ValueError(f"{path}:{lineno} 能带数据含非法数值。") from exc
            if not all(math.isfinite(x) for x in row):
                raise ValueError(f"{path}:{lineno} 能带数据含 NaN 或 Inf。")
            current.append(row)
    if current:
        blocks.append(current)
    if not blocks:
        raise ValueError(f"能带文件为空：{path}")
    grid = np.array([row[0] for row in blocks[0]])
    if len(grid) < 2 or np.any(np.diff(grid) < 0) or grid[0] == grid[-1]:
        raise ValueError(f"{path} 首条能带的 k 距离网格无效。")
    if width > 2:
        bands = np.array(blocks[0])[:, 1:].T.tolist()
    else:
        bands = []
        for idx, block in enumerate(blocks, 1):
            array = np.array(block)
            if len(array) != len(grid):
                raise ValueError(f"{path} 第 {idx} 条能带的 k 点数不一致。")
            if array[0, 0] > array[-1, 0]:
                array = array[::-1]
            if not np.allclose(array[:, 0], grid, rtol=0, atol=1e-7):
                raise ValueError(f"{path} 第 {idx} 条能带的 k 距离网格不一致。")
            bands.append(array[:, 1].tolist())
    if declared and declared != (len(grid), len(bands)):
        raise ValueError(f"{path} 文件头声明的 k 点数或能带数与实际数据不符。")
    return bands, grid.tolist()


def parse_klabels(path: Optional[Path]) -> List[Tuple[float, str]]:
    if not path or not path.exists():
        return []
    labels: List[Tuple[float, str]] = []
    highsym_count = 0
    for raw in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        if "high-symmetry point" in line and "x coordinate" in line:
            match = re.search(r"x coordinate\s+(%s)" % FLOAT_RE, line)
            if match:
                highsym_count += 1
                labels.append((float(match.group(1)), f"K{highsym_count}"))
            continue
        parts = line.split()
        if len(parts) != 2:
            continue
        if parts[0].lower() in {"k-label", "label", "coordinate"}:
            continue
        candidates = [(parts[0], parts[-1]), (parts[-1], parts[0])]
        for label, coord in candidates:
            try:
                x = float(coord)
            except ValueError:
                continue
            if not math.isfinite(x) or not re.match(r"^[A-Za-zΓ|_][A-Za-z0-9Γ|_.-]*$", label):
                continue
            label = label.replace("GAMMA", "Γ").replace("Gamma", "Γ")
            labels.append((x, label))
            break
    unique: List[Tuple[float, str]] = []
    for x, label in labels:
        if not any(abs(x - old_x) < 1e-5 and label == old_label for old_x, old_label in unique):
            unique.append((x, label))
    return unique


def band_stats(ctx: Context, data: BandData, fermi: float) -> List[Dict[str, object]]:
    rows: List[Dict[str, object]] = []
    for idx, band in enumerate(data.bands, start=1):
        emin, emax = min(band), max(band)
        rows.append(
            {
                "backend": ctx.backend,
                "spin_channel": "none",
                "band_index": idx,
                "energy_min_eV": emin,
                "energy_max_eV": emax,
                "band_width_eV": emax - emin,
                "cross_fermi": str(emin <= fermi <= emax).lower(),
            }
        )
    return rows


def _band_inputs(ctx: Context, projection_result: Optional[PdosResult]):
    fermi, source = checks.fermi_and_source(ctx)
    projection = None
    if projection_result is not None:
        structure, meta = _projection_provenance(ctx)
        if meta != projection_result.provenance:
            raise ValueError("当前输入与同次投影计算来源不一致，请重新运行。")
        recs = projection_result.recommendations
        projection = meta["input_fingerprint"]
    elif ctx.cfg.get("num_band", "auto").strip().lower() != "auto":
        structure = _read_structure(ctx, required=False)
        recs = manual_num_band_recommendations(ctx)
    else:
        path = ctx.output_dir / "projection_suggestion.json"
        if not path.is_file():
            raise ValueError("找不到可验证的 projection_suggestion.json。不会复用旧 Markdown，"
                             "请先运行 projection，或在 input.dat 手动设置 num_band。")
        structure, meta = _projection_provenance(ctx)
        report = checks.verify_report(path, meta)
        recs = report["recommendations"]
        projection = meta["input_fingerprint"]
        ctx.warnings.extend(w for w in report.get("warnings", []) if w not in ctx.warnings)
    data = read_band(ctx, fermi)
    stats = band_stats(ctx, data, fermi)
    settings = {
        "num_band": ctx.cfg.get("num_band", "auto") if projection is None else "from_projection",
        "projection_input_fingerprint": projection,
        "force_rule": ctx.cfg.get("force_rule", "auto"),
        "min_gap_threshold": float(ctx.cfg.get("min_gap_threshold", "0.05")),
        "above_fermi_ratio": float(ctx.cfg.get("above_fermi_ratio", "0.30")),
        "extra_bands_for_diswin": int(float(ctx.cfg.get("extra_bands_for_diswin", "8"))),
    }
    files = [data.path, data.labels_path, structure.structure_file]
    if source != "input.dat:fermi_energy":
        files.append(Path(source))
    provenance = checks.provenance(ctx, "band", fermi, source, files, settings)
    windows = []
    for rec in recs:
        if not 1 <= int(rec["num_wann"]) <= len(stats):
            if projection is None:
                raise ValueError(f"手动 num_band={rec['num_wann']} 超出可用能带范围 1..{len(stats)}。")
            ctx.warnings.append(f"建议 {rec['index']} 的 num_wann={rec['num_wann']} 超出实际能带数 "
                                f"{len(stats)}，请增加 DFT 空带，不能直接使用此窗口。")
        window = window_for_recommendation(ctx, stats, rec, fermi)
        _check_window(window, data)
        ctx.warnings.extend(w for w in window["warnings"] if w not in ctx.warnings)
        windows.append(window)
    return data, stats, windows, structure, provenance


def _check_window(window, data):
    """Diagnostics only. Never adjust the recommended values or use path data as an NSCF proof."""
    lo, hi = window["dis_win_min"], window["dis_win_max"]
    flo, fhi = window["dis_froz_min"], window["dis_froz_max"]
    nw = int(window["num_wann"])
    eigen = np.asarray(data.bands)
    outer = ((eigen >= lo) & (eigen <= hi)).sum(axis=0)
    frozen = ((eigen >= flo) & (eigen <= fhi)).sum(axis=0)
    valid = lo <= flo < fhi <= hi and lo < hi
    fits = valid and int(outer.min()) >= nw >= int(frozen.max())
    window["path_check"] = {
        "ordered": valid, "min_outer": int(outer.min()), "max_frozen": int(frozen.max()),
        "feasible_on_path": fits, "full_nscf_checked": False,
    }
    if not fits:
        window["warnings"].append(
            f"建议 {window['projection_index']} 仅保留原规则数值，路径检查未通过，不能直接用于计算。"
            f"窗口有序={valid}，最少外窗带数={outer.min()}，最多冻结带数={frozen.max()}，num_wann={nw}。"
        )


def run_band(ctx: Context, projection_result: Optional[PdosResult] = None) -> None:
    data, stats, windows, structure, meta = _band_inputs(ctx, projection_result)
    fermi = meta["fermi_energy"]
    write_csv(ctx.output_dir / "dft_band.csv", stats,
              ["backend", "spin_channel", "band_index", "energy_min_eV", "energy_max_eV", "band_width_eV", "cross_fermi"])
    write_text(ctx.output_dir / "band_suggestion.md", band_markdown(
        ctx, data, stats, windows, fermi, structure=structure, source=meta["fermi_source"]))
    plot_band(ctx.output_dir / "dft_band_plot", data, fermi, None, ctx.cfg)
    plot_band_windows(ctx.output_dir / "dft_band_with_window", data, fermi, windows, ctx.cfg)
    report = dict(meta, formula=structure.formula, elements=structure.elements,
                  energy_reference="absolute_eV", num_bands=len(stats), num_kpoints=len(data.k_distances),
                  band_statistics=stats, windows=windows, warnings=list(ctx.warnings))
    checks.write_report(ctx.output_dir / "band_suggestion.json", report)


def validate_core_inputs(ctx: Context) -> dict:
    """Perform the same selections, integration and window checks without file/plot writes."""
    if ctx.task not in {"all", "projection", "band"}:
        raise ValueError(f"未知的核心预检任务：{ctx.task}")
    summary = {"backend": ctx.backend, "task": ctx.task, "inputs": [], "warnings": []}
    result = None
    if ctx.task in {"all", "projection"}:
        result = _calculate_projection(ctx)
        meta = result.provenance
        summary.update(formula=result.structure.formula, spin_mode=result.spin_mode,
                       num_wann=[rec["num_wann"] for rec in result.recommendations],
                       projection_input_fingerprint=meta["input_fingerprint"])
        summary["inputs"].extend(meta["inputs"])
    if ctx.task in {"all", "band"}:
        data, stats, windows, structure, meta = _band_inputs(ctx, result)
        summary.update(formula=structure.formula, num_bands=len(stats), num_kpoints=len(data.k_distances),
                       num_wann=[w["num_wann"] for w in windows], band_input_fingerprint=meta["input_fingerprint"],
                       path_checks=[w["path_check"] for w in windows])
        summary["inputs"].extend(info for info in meta["inputs"] if info not in summary["inputs"])
        for w in windows:
            summary["warnings"].extend(w["warnings"])
    summary.update(fermi_energy=meta["fermi_energy"], fermi_source=meta["fermi_source"])
    summary["warnings"] = list(dict.fromkeys(ctx.warnings + summary["warnings"]))
    return summary


def band_markdown(ctx: Context, data: BandData, stats: Sequence[Dict[str, object]], windows: Sequence[Dict[str, object]], fermi: float,
                  structure=None, source=None) -> str:
    all_warnings = list(ctx.warnings)
    for window in windows:
        all_warnings.extend(str(item) for item in window.get("warnings", []))
    structure = structure or _read_structure(ctx, required=False)
    source = source or checks.fermi_and_source(ctx)[1]
    lines = [
        "# Band Fitting Suggestion",
        "",
        "## 1. 读取情况",
        "",
        f"- 后端：{ctx.backend}",
        f"- 输入目录：{ctx.input_dir}",
        f"- DFT band 文件：{data.path}",
        f"- Fermi source：{source}",
        "- 能量单位：eV",
        f"- Fermi energy：{fmt_fermi(fermi)} eV",
        f"- 能带数量：{len(data.bands)}",
        f"- k 点数量：{len(data.k_distances)}",
        f"- Spin mode：{ctx.cfg.get('spin_mode', 'auto')}",
        f"- 元素和原子数：{structure.elements or 'unknown'}",
        "",
        "## 2. Wannier90 初始建议",
        "",
    ]
    titles = ["主要建议", "建议二", "建议三"]
    for i, window in enumerate(windows):
        title = titles[i] if i < len(titles) else f"建议 {i + 1}"
        lines += [
            f"### {title}",
            "",
            f"- projections：{', '.join(str(x) for x in window['projections'])}",
            f"- num_wann：{window['num_wann']}",
            f"- num_bands：{window['num_bands']}",
            f"- fit bands：{window['fit_start']} - {window['fit_end']}",
            f"- dis_win_min：{trunc1(float(window['dis_win_min']))}",
            f"- dis_win_max：{trunc1(float(window['dis_win_max']))}",
            f"- dis_froz_min：{trunc1(float(window['dis_froz_min']))}",
            f"- dis_froz_max：{trunc1(float(window['dis_froz_max']))}",
            f"- 使用规则：{window['rule']}",
            "",
            "Reason:",
            f"- {window['reason']}",
            "- 窗口值为未扣除 Fermi energy 的绝对能量。",
            "",
        ]
    lines += ["## 3. Warnings", ""]
    if all_warnings:
        lines += [f"- {warning}" for warning in dict.fromkeys(all_warnings)]
    else:
        lines.append("- 未发现需要特别提示的警告。")
    lines += [
        "",
        "## 4. Notes",
        "",
        "- 以上窗口值默认是未扣除 Fermi energy 的绝对能量。",
        "- 本文保留原来的一位小数截断显示，完整精度见 band_suggestion.json。",
        "- 路径检查仅覆盖已读入的能带路径，实际计算前仍需用完整 NSCF 网格核对外窗和冻结带数。",
        "- 如果 Wannier90 流程使用相对费米能级的能量窗口，需要手动减去 E_F。",
        "- 本程序只给出初始建议，最终仍需结合 Wannier 拟合能带图人工检查。",
    ]
    return "\n".join(lines) + "\n"
