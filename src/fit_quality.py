#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""功能三：DFT 与 Wannier 拟合能带质量分析。"""

from __future__ import annotations

import argparse
import configparser
import math
import re
import sys
from dataclasses import dataclass
from pathlib import Path
from types import SimpleNamespace
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

try:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except Exception as exc:
    print(f"Error: matplotlib 无法导入，不能生成图像：{exc}", file=sys.stderr)
    raise SystemExit(1)


from . import __version__, workspace, projection_validation
from .config import read_settings
from .fit_validation import alignment_diagnostics, crossing_diagnostics, file_record, write_json


@dataclass
class BandSet:
    path: Path
    x: np.ndarray
    bands: np.ndarray


@dataclass
class FitResult:
    backend: str
    dft: BandSet
    wannier: BandSet
    align_factor: float
    align_method: str
    y_shift: float
    fermi_energy: float
    fermi_source: str
    energy_note: str
    metric_energy_min: float
    metric_energy_max: float
    near_fermi_window: float
    quality_basis: str
    matched_dft_indices: List[int]
    matched_dft: np.ndarray
    matched_wannier: np.ndarray
    errors: np.ndarray
    overall_rmse: float
    overall_max: float
    near_rmse: float
    near_max: float
    dft_cross_count: int
    wannier_cross_count: int
    crossing_consistent: bool
    per_band: List[Dict[str, object]]
    quality: str
    suggestions: List[str]
    warnings: List[str]
    diagnostics: Dict[str, object]
    validation_status: str


def text_cfg(config, section, key, default):
    return config.get(section, key, fallback=default).strip()


def bool_cfg(config, section, key, default):
    value = text_cfg(config, section, key, str(default)).lower()
    if value not in {"0", "false", "no", "off", "n", "1", "true", "yes", "on", "y"}:
        raise ValueError(f"{key} 不是有效布尔值：{value}")
    return value in {"1", "true", "yes", "on", "y"}


def _number(value: str, key: str) -> float:
    try:
        number = float(value.replace("D", "E").replace("d", "e"))
    except ValueError as exc:
        raise ValueError(f"{key} 无法解析为数值：{value}") from exc
    if not math.isfinite(number):
        raise ValueError(f"{key} 不是有限数值：{value}")
    return number


def optional_float_cfg(config, section, key):
    value = text_cfg(config, section, key, "auto")
    return None if value.lower() == "auto" else _number(value, key)


def float_cfg(config, section, key, default):
    value = optional_float_cfg(config, section, key)
    return default if value is None else value


def load_config() -> configparser.ConfigParser:
    # Use the same literal filename and inline-comment rules as features 1 and 2.
    values = read_settings(workspace.INPUT_DAT)
    parser = configparser.ConfigParser(interpolation=None)
    parser.read_dict({"read dat": values, "fit_check": values})
    return parser


def resolve_project_file(path_text: str) -> Path:
    path = Path(path_text).expanduser()
    if not path.is_absolute():
        path = workspace.USER_WORK / path
    if not path.is_file():
        raise FileNotFoundError(f"找不到指定的能带文件：{path}")
    return path.resolve()


def _select_file(backend: str, user_path: Optional[str], patterns, description: str) -> Path:
    if user_path and user_path.lower() != "auto":
        return resolve_project_file(user_path)
    directory = workspace.backend_input_dir(backend.upper())
    matches = sorted({path.resolve() for pattern in patterns for path in directory.glob(pattern) if path.is_file()})
    if not matches:
        raise FileNotFoundError(f"{directory} 缺少 {description} 文件：{', '.join(patterns)}")
    if len(matches) > 1:
        raise ValueError(f"{description} 文件不唯一，请指定路径：{', '.join(map(str, matches))}")
    return matches[0]


def find_dft_band(backend: str, user_path: Optional[str]) -> Path:
    patterns = ("BAND.dat", "Band.dat", "band.dat") if backend.upper() == "VASP" else ("band.dat.gnu",)
    return _select_file(backend, user_path, patterns, "DFT")


def find_wannier_band(backend: str, user_path: str) -> Path:
    return _select_file(backend, user_path, ("*_band.dat",), "Wannier")


def _backend_setting(config, backend, key):
    value = text_cfg(config, "read dat", key, "auto")
    if value.lower() == "auto":
        return "auto"
    path = Path(value).expanduser()
    return str(path if path.is_absolute() else workspace.backend_input_dir(backend) / path)


def resolve_fit_fermi_energy(config, backend: str, dft_path: Path) -> Tuple[float, str]:
    value = optional_float_cfg(config, "fit_check", "fit_fermi_energy")
    if value is not None:
        return value, f"manual fit_fermi_energy ({workspace.INPUT_DAT})"
    # Resolve explicit files like features 1 and 2. In auto mode use only
    # the current DFT directory, never historical reports or another backend.
    key = "vasp_outcar_file" if backend == "VASP" else "qe_scf_out"
    ctx = SimpleNamespace(backend=backend, input_dir=dft_path.parent,
                          cfg={key: _backend_setting(config, backend, key)})
    try:
        return projection_validation.fermi_and_source(ctx)
    except (FileNotFoundError, ValueError) as exc:
        detail = str(exc).replace("fermi_energy", "fit_fermi_energy")
        raise type(exc)(f"{detail} 功能三请提供同源输出文件或显式设置 fit_fermi_energy。") from exc


def read_vasp_formula(directory: Path) -> Tuple[str, List[str]]:
    path = directory / "POSCAR"
    if not path.exists():
        path = directory / "CONTCAR"
    if not path.exists():
        return "unknown", []
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    if len(lines) < 7:
        return "unknown", []
    elements = lines[5].split()
    counts = lines[6].split()
    formula = []
    clean_elements: List[str] = []
    for element, count_text in zip(elements, counts):
        try:
            count = int(float(count_text))
        except ValueError:
            continue
        clean_elements.append(element)
        formula.append(element if count == 1 else f"{element}{count}")
    return "".join(formula) if formula else "unknown", clean_elements


def build_input_warnings(backend: str, dft_path: Path, wannier_path: Path) -> List[str]:
    warnings: List[str] = []
    if backend.upper() == "VASP":
        formula, elements = read_vasp_formula(dft_path.parent)
        name = wannier_path.stem.lower()
        name_tokens = {token for token in re.split(r"[^a-z0-9]+", name) if token}
        element_match = any(element.lower() in name_tokens for element in elements)
        if formula != "unknown" and formula.lower() not in name and not element_match:
            warnings.append(
                f"VASP 输入结构为 {formula}，文件名 {wannier_path.name} 无法确认材料，请核对 Wannier 数据来源。"
            )
    return warnings


def read_band_file(path: Path) -> BandSet:
    """Read columns or blocks, preserving legitimate VASPKIT reversed blocks."""
    lines = path.read_text(encoding="utf-8-sig").splitlines()
    indexed = any("Band-Index" in raw for raw in lines)
    blocks = []
    current = []
    width = None
    for lineno, raw in enumerate(lines, 1):
        line = raw.strip()
        if not line or line.startswith("#"):
            if current and ((indexed and "Band-Index" in line) or (not indexed and not line and width == 2)):
                blocks.append(current)
                current = []
            continue
        columns = line.split("#", 1)[0].split()
        if width is None:
            width = len(columns)
        if width < 2 or len(columns) != width or (indexed and width != 2):
            raise ValueError(f"{path}:{lineno} 能带列数错误或不一致")
        row = [_number(v, f"{path}:{lineno}") for v in columns]
        if not indexed and width == 2 and current and row[0] < current[-1][0] - 1e-10:
            blocks.append(current)
            current = []
        current.append(row)
    if current:
        blocks.append(current)
    if not blocks:
        raise ValueError(f"能带文件没有有效数据：{path}")
    x = np.array(blocks[0], dtype=float)[:, 0]
    if x.size < 2 or x[-1] <= x[0] or np.any(np.diff(x) < 0):
        raise ValueError(f"{path} 的 k 网格需单调且具有非零跨度")
    arrays = []
    for i, block in enumerate(blocks, 1):
        arr = np.array(block, dtype=float)
        if len(arr) != len(x):
            raise ValueError(f"{path} 第 {i} 个能带块的 k 点数不一致，拒绝截断")
        if np.allclose(arr[::-1, 0], x, rtol=1e-6, atol=1e-8):
            arr = arr[::-1]
        if not np.allclose(arr[:, 0], x, rtol=1e-6, atol=1e-8):
            raise ValueError(f"{path} 第 {i} 个能带块的 k 网格不一致")
        arrays.append(arr[:, 1:].T)
    bands = np.vstack(arrays)
    for line in lines:
        counts = re.search(r"NKPTS\s*&\s*NBANDS\s*:\s*(\d+)\s+(\d+)", line)
        if counts and (int(counts.group(1)), int(counts.group(2))) != (len(x), len(bands)):
            raise ValueError(f"{path} 与头部声明的 NKPTS 或 NBANDS 不一致")
    return BandSet(path=path, x=x, bands=bands)


def convert_to_absolute_energy(
    code_type: str,
    file_role: str,
    energy: np.ndarray,
    efermi: Optional[float] = None,
) -> np.ndarray:
    """
    Convert all band energies to the absolute, non-EF-subtracted scale.

    Rule:
        QE DFT: already absolute, do nothing.
        QE Wannier: already absolute, do nothing.
        EPW DFT: already absolute, do nothing.
        EPW Wannier: already absolute, do nothing.
        VASP DFT BAND.dat: EF was subtracted by post-processing, so add EF back.
        VASP Wannier: already absolute, do nothing.
    """
    if code_type.lower() == "vasp" and file_role.lower() == "dft":
        if efermi is None:
            raise ValueError("VASP BAND.dat requires efermi to add back the Fermi energy.")
        return energy + efermi
    return energy


def normalize_fit_energies(
    backend: str,
    dft_bands: np.ndarray,
    wannier_bands: np.ndarray,
    fermi: float,
) -> Tuple[np.ndarray, np.ndarray, str]:
    """Convert DFT and Wannier bands to absolute, non-EF-subtracted energies."""
    backend_upper = backend.upper()
    dft_absolute = convert_to_absolute_energy(backend_upper, "dft", dft_bands, fermi)
    wannier_absolute = convert_to_absolute_energy(backend_upper, "wannier", wannier_bands, fermi)
    if backend_upper == "VASP":
        note = "VASP DFT BAND.dat is shifted by +E_F; VASP Wannier bands are used directly."
    else:
        note = f"{backend_upper} DFT and Wannier bands are used directly without any E_F subtraction."
    return dft_absolute, wannier_absolute, note


def align_x(dft: BandSet, wannier: BandSet, config: configparser.ConfigParser) -> Tuple[np.ndarray, float, str]:
    manual = text_cfg(config, "fit_check", "align_x", "auto")
    method = text_cfg(config, "fit_check", "align_x_method", "endpoint").lower()
    if manual.lower() != "auto":
        factor = float(manual)
        return wannier.x * factor, factor, "manual"
    dft_span = float(dft.x[-1] - dft.x[0]) if len(dft.x) > 1 else 1.0
    wannier_span = float(wannier.x[-1] - wannier.x[0]) if len(wannier.x) > 1 else 1.0
    factor = dft_span / wannier_span if abs(wannier_span) > 1e-12 else 1.0
    if method == "least_squares" and len(dft.x) == len(wannier.x):
        denom = float(np.dot(wannier.x, wannier.x))
        if abs(denom) > 1e-12:
            factor = float(np.dot(wannier.x, dft.x) / denom)
    return wannier.x * factor, factor, method


def interpolate_bands(source_x: np.ndarray, source_bands: np.ndarray, target_x: np.ndarray) -> np.ndarray:
    return np.array([np.interp(target_x, source_x, band) for band in source_bands], dtype=float)


def rmse(values: np.ndarray) -> float:
    values = values[np.isfinite(values)]
    return float(np.sqrt(np.mean(values * values))) if values.size else math.nan


def max_abs(values: np.ndarray) -> float:
    values = values[np.isfinite(values)]
    return float(np.max(np.abs(values))) if values.size else math.nan


def match_dft_bands(dft_bands: np.ndarray, wannier_bands: np.ndarray, energy_min: float, energy_max: float) -> Tuple[np.ndarray, np.ndarray, List[int]]:
    selected: List[np.ndarray] = []
    selected_wannier: List[np.ndarray] = []
    selected_indices: List[int] = []
    used: set[int] = set()
    for wannier_band in wannier_bands:
        best_idx: Optional[int] = None
        best_score = math.inf
        for idx, dft_band in enumerate(dft_bands):
            if idx in used:
                continue
            mask = ((dft_band >= energy_min) & (dft_band <= energy_max)) | ((wannier_band >= energy_min) & (wannier_band <= energy_max))
            if not np.any(mask):
                mask = np.ones_like(dft_band, dtype=bool)
            score = rmse(wannier_band[mask] - dft_band[mask])
            if score < best_score:
                best_score = score
                best_idx = idx
        if best_idx is not None:
            used.add(best_idx)
            selected.append(dft_bands[best_idx])
            selected_wannier.append(wannier_band)
            selected_indices.append(best_idx + 1)
    if not selected:
        raise ValueError("无法在 DFT 能带中匹配 Wannier 目标能带。")
    return np.array(selected), np.array(selected_wannier), selected_indices


def crossing_count(bands: np.ndarray, fermi: float, tolerance: float) -> int:
    return sum(1 for band in bands if np.nanmin(band) <= fermi + tolerance and np.nanmax(band) >= fermi - tolerance)


def classify_quality(
    overall_rmse: float,
    overall_max: float,
    near_rmse: float,
    near_max: float,
    crossing_consistent: bool,
    config: configparser.ConfigParser,
) -> Tuple[str, str, List[str]]:
    max_rmse = float_cfg(config, "fit_check", "max_allowed_rmse", 0.05)
    max_near = float_cfg(config, "fit_check", "max_allowed_near_fermi_error", 0.03)
    focus = text_cfg(config, "fit_check", "metric_focus", "fermi").lower()
    suggestions: List[str] = []

    if focus == "fermi":
        basis = "metric_focus=fermi: final quality is based on near-Fermi RMSE/max error and Fermi crossing consistency."
        near_ok = near_rmse < max_near and near_max < max_near
        if crossing_consistent and near_ok:
            if overall_rmse >= max_rmse:
                suggestions.append("全能量范围 RMSE 超过阈值，但 metric_focus=fermi 时不作为最终 bad 判据；如需全窗口严格检查，请设置 metric_focus=full。")
            return "good", basis, suggestions
        if not crossing_consistent:
            suggestions.append("费米面交叉数量不一致：请增加/调整 projection，或检查 Wannier 能带文件是否对应同一路径。")
        if not near_ok:
            suggestions.append("费米附近误差偏大：优先检查 dis_froz 窗口和费米面附近关键轨道。")
        if not crossing_consistent or near_rmse >= 2 * max_near or near_max >= 2 * max_near:
            return "bad", basis, suggestions
        return "warning", basis, suggestions

    basis = "metric_focus=full/selected: final quality is based on full metric-window RMSE plus near-Fermi checks."
    if crossing_consistent and overall_rmse < max_rmse and near_rmse < max_near and near_max < max_near:
        return "good", basis, suggestions
    if not crossing_consistent:
        suggestions.append("费米面交叉数量不一致：请增加/调整 projection，或检查 Wannier 能带文件是否对应同一路径。")
    if near_rmse >= max_near or near_max >= max_near:
        suggestions.append("费米附近误差偏大：优先检查 dis_froz 窗口和费米面附近关键轨道。")
    if overall_rmse >= max_rmse:
        suggestions.append("整体 RMSE 超过阈值：建议增大 dis_win 或加入更多杂化轨道。")
    if not crossing_consistent or overall_rmse >= 2 * max_rmse or near_rmse >= 2 * max_near or near_max >= 2 * max_near:
        return "bad", basis, suggestions
    return "warning", basis, suggestions


def _prepare_inputs(backend, config, dft_arg, wannier_arg):
    backend = backend.upper()
    read_key = {"VASP": "vasp_fit_band", "QE": "qe_fit_band", "EPW": "epw_fit_band"}[backend]
    dft_key = "vasp_band_file" if backend == "VASP" else "qe_band_gnu"
    dft_path = find_dft_band(backend, dft_arg or _backend_setting(config, backend, dft_key))
    wannier_path = find_wannier_band(backend, wannier_arg or text_cfg(config, "read dat", read_key, "auto"))
    if dft_path.samefile(wannier_path):
        raise ValueError("DFT 和 Wannier 输入指向同一文件，不能自比较")
    warnings = build_input_warnings(backend, dft_path, wannier_path)
    if dft_path.parent != wannier_path.parent:
        warnings.append("DFT 和 Wannier 文件位于不同目录，请核实体系、参数和能量参考。")
    dft = read_band_file(dft_path)
    wannier = read_band_file(wannier_path)
    fermi, fermi_source = resolve_fit_fermi_energy(config, backend, dft_path)
    dft.bands, wannier.bands, energy_note = normalize_fit_energies(backend, dft.bands, wannier.bands, fermi)
    aligned, factor, method = align_x(dft, wannier, config)
    if method == "highsym" or (method == "least_squares" and len(dft.x) != len(wannier.x)):
        warnings.append(f"原始 {method} 选项在此采用端点比例，路径证据另行检查。")
        method = "endpoint"
    key = "vasp_klabels_file" if backend == "VASP" else "qe_kpath_file"
    marker = _backend_setting(config, backend, key)
    marker_path = None if marker == "auto" else resolve_project_file(marker)
    diagnostics = alignment_diagnostics(backend, dft, wannier, aligned, factor, warnings, marker_path)
    near_window = float_cfg(config, "fit_check", "near_fermi_window", 2.0)
    if near_window <= 0 or not np.any(np.abs(dft.bands - fermi) <= near_window):
        raise ValueError("DFT 数据在指定的费米能级附近没有有效采样，不能以全窗口代替")
    if bool_cfg(config, "fit_check", "align_y", False):
        warnings.append("本次显式开启 align_y，评分包含整体能量平移。")
    return dft, wannier, fermi, fermi_source, energy_note, aligned, factor, method, warnings, diagnostics


def validate_fit_inputs(args):
    """Read-only checks. No output directories, reports or plots are created."""
    backend = args.backend.upper()
    dft, wannier, ef, source, _, _, factor, method, warnings, diagnostics = _prepare_inputs(
        backend, load_config(), getattr(args, "dft_band", None), getattr(args, "wannier_band", None))
    return {"backend": backend, "dft_path": str(dft.path), "wannier_path": str(wannier.path),
            "dft_bands": len(dft.bands), "wannier_bands": len(wannier.bands),
            "dft_kpoints": len(dft.x), "wannier_kpoints": len(wannier.x),
            "fermi_energy": ef, "fermi_source": source, "align_factor": float(factor),
            "align_method": method, "warnings": warnings, "diagnostics": diagnostics}


def run_fit_quality(backend: str, config: configparser.ConfigParser, dft_arg: Optional[str], wannier_arg: Optional[str]) -> FitResult:
    backend = backend.upper()
    (dft, wannier, fermi, fermi_source, energy_note, aligned_x, factor, method,
     input_warnings, diagnostics) = _prepare_inputs(backend, config, dft_arg, wannier_arg)
    nband = min(dft.bands.shape[0], wannier.bands.shape[0])
    wannier_interp_all = interpolate_bands(aligned_x, wannier.bands[:nband], dft.x)
    finite_for_metric = np.concatenate([dft.bands.ravel(), wannier_interp_all.ravel()])
    finite_for_metric = finite_for_metric[np.isfinite(finite_for_metric)]
    metric_min = optional_float_cfg(config, "fit_check", "metric_energy_min")
    metric_max = optional_float_cfg(config, "fit_check", "metric_energy_max")
    if finite_for_metric.size:
        if metric_min is None:
            metric_min = float(np.nanmin(finite_for_metric))
        if metric_max is None:
            metric_max = float(np.nanmax(finite_for_metric))
    else:
        metric_min = -math.inf if metric_min is None else metric_min
        metric_max = math.inf if metric_max is None else metric_max
    dft_match, wannier_interp, matched_indices = match_dft_bands(dft.bands, wannier_interp_all, metric_min, metric_max)
    y_shift = 0.0
    if bool_cfg(config, "fit_check", "align_y", False):
        y_shift = float(np.nanmean(dft_match - wannier_interp))
        wannier_interp = wannier_interp + y_shift
    errors = wannier_interp - dft_match
    metric_mask = (dft_match >= metric_min) & (dft_match <= metric_max)
    near_window = max(float_cfg(config, "fit_check", "near_fermi_window", 2.0), 1e-12)
    near_mask = np.abs(dft_match - fermi) <= near_window
    if not np.any(metric_mask):
        raise ValueError("指定的误差统计窗口内无匹配的 DFT 样本")
    if not np.any(near_mask):
        raise ValueError("匹配能带在费米能级附近没有有效采样，拒绝以整体误差替代")
    if not np.isfinite(errors).all():
        raise ValueError("能带误差包含非有限数值")
    overall_values = errors[metric_mask]
    near_values = errors[near_mask]
    tolerance = float_cfg(config, "fit_check", "fermi_tolerance", 0.02)
    dft_cross = crossing_count(dft_match, fermi, tolerance)
    wannier_cross = crossing_count(wannier_interp, fermi, tolerance)
    crossing_consistent = dft_cross == wannier_cross if bool_cfg(config, "fit_check", "check_band_crossing_count", True) else True
    per_band = []
    for idx in range(errors.shape[0]):
        band_mask = metric_mask[idx] if idx < metric_mask.shape[0] else np.ones_like(errors[idx], dtype=bool)
        band_errors = errors[idx][band_mask] if np.any(band_mask) else errors[idx]
        per_band.append(
            {
                "band_index": matched_indices[idx] if idx < len(matched_indices) else idx + 1,
                "rmse": rmse(band_errors),
                "max_error": max_abs(band_errors),
                "dft_cross_fermi": bool(np.nanmin(dft_match[idx]) <= fermi + tolerance and np.nanmax(dft_match[idx]) >= fermi - tolerance),
                "wannier_cross_fermi": bool(np.nanmin(wannier_interp[idx]) <= fermi + tolerance and np.nanmax(wannier_interp[idx]) >= fermi - tolerance),
            }
        )
    overall = rmse(overall_values)
    overall_abs_max = max_abs(overall_values)
    near = rmse(near_values)
    near_abs_max = max_abs(near_values)
    quality, quality_basis, suggestions = classify_quality(overall, overall_abs_max, near, near_abs_max, crossing_consistent, config)
    coverage = crossing_diagnostics(dft.bands, wannier.bands + y_shift, matched_indices,
                                    fermi, tolerance, input_warnings)
    diagnostics.update(coverage)
    diagnostics.update(near_sample_count=int(near_values.size), metric_sample_count=int(overall_values.size),
                       fermi_tolerance=tolerance)
    status = "fail" if not coverage["coverage_ok"] else ("review" if input_warnings else "pass")
    return FitResult(
        backend=backend,
        dft=dft,
        wannier=wannier,
        align_factor=factor,
        align_method=method,
        y_shift=y_shift,
        fermi_energy=fermi,
        fermi_source=fermi_source,
        energy_note=energy_note,
        metric_energy_min=metric_min,
        metric_energy_max=metric_max,
        near_fermi_window=near_window,
        quality_basis=quality_basis,
        matched_dft_indices=matched_indices,
        matched_dft=dft_match,
        matched_wannier=wannier_interp,
        errors=errors,
        overall_rmse=overall,
        overall_max=overall_abs_max,
        near_rmse=near,
        near_max=near_abs_max,
        dft_cross_count=dft_cross,
        wannier_cross_count=wannier_cross,
        crossing_consistent=crossing_consistent,
        per_band=per_band,
        quality=quality,
        suggestions=suggestions,
        warnings=input_warnings,
        diagnostics=diagnostics,
        validation_status=status,
    )


def save_current_figure(base: Path, config: configparser.ConfigParser) -> List[Path]:
    dpi = int(float_cfg(config, "fit_check", "plot_dpi", 300))
    outputs: List[Path] = []
    if bool_cfg(config, "fit_check", "plot_format_png", True):
        path = base.with_suffix(".png")
        plt.savefig(path, dpi=dpi, facecolor="white", bbox_inches="tight")
        outputs.append(path.resolve())
    if bool_cfg(config, "fit_check", "plot_format_pdf", True):
        path = base.with_suffix(".pdf")
        plt.savefig(path, dpi=dpi, facecolor="white", bbox_inches="tight")
        outputs.append(path.resolve())
    plt.close()
    return outputs


def plot_fit_bands(result: FitResult, config: configparser.ConfigParser, output_dir: Path) -> List[Path]:
    plt.figure(figsize=(7.5, 5.0))
    for band in result.matched_dft:
        plt.plot(result.dft.x, band, color="#222222", lw=0.8, alpha=0.85)
    for band in result.matched_wannier:
        plt.plot(result.dft.x, band, color="#D55E00", lw=0.7, ls="--", alpha=0.85)
    plt.plot([], [], color="#222222", label="DFT")
    plt.plot([], [], color="#D55E00", ls="--", label="Wannier")
    if bool_cfg(config, "fit_check", "plot_show_fermi", True):
        plt.axhline(result.fermi_energy, color="red", lw=0.9, ls=":", label="Fermi level")
    ymin = optional_float_cfg(config, "fit_check", "plot_energy_min")
    ymax = optional_float_cfg(config, "fit_check", "plot_energy_max")
    if ymin is None or ymax is None:
        values = np.concatenate([result.matched_dft.ravel(), result.matched_wannier.ravel()])
        finite = values[np.isfinite(values)]
        if finite.size:
            span = max(float(np.nanmax(finite) - np.nanmin(finite)), 1.0)
            if ymin is None:
                ymin = float(np.nanmin(finite) - 0.05 * span)
            if ymax is None:
                ymax = float(np.nanmax(finite) + 0.05 * span)
    if ymin is not None and ymax is not None:
        plt.ylim(ymin, ymax)
    plt.xlabel("Aligned k-distance")
    plt.ylabel("Energy / eV")
    plt.title(f"DFT vs Wannier (score: {result.quality}, checks: {result.validation_status})")
    plt.legend()
    return save_current_figure(output_dir / "dft_vs_wannier_band", config)


def plot_fit_errors(result: FitResult, config: configparser.ConfigParser, output_dir: Path) -> List[Path]:
    plt.figure(figsize=(7.5, 4.6))
    for idx, error in enumerate(result.errors, start=1):
        plt.plot(result.dft.x, error, lw=0.7, alpha=0.8, label=f"band {idx}" if idx <= 8 else None)
    if bool_cfg(config, "fit_check", "plot_show_error_zero", True):
        plt.axhline(0.0, color="black", lw=0.9, ls=":")
    plt.xlabel("Aligned k-distance")
    plt.ylabel("E_wannier - E_dft (eV)")
    plt.title("DFT vs Wannier fitting error")
    if result.errors.shape[0] <= 8:
        plt.legend(fontsize=8)
    return save_current_figure(output_dir / "dft_vs_wannier_error", config)


def write_fit_report(result: FitResult, config: configparser.ConfigParser, output_dir: Path) -> Path:
    lines = [
        "# Fit Quality Report",
        "",
        "## 1. 读取文件",
        "",
        f"- Backend: {result.backend}",
        f"- DFT file: {result.dft.path}",
        f"- Wannier file: {result.wannier.path}",
        f"- Fermi energy: {result.fermi_energy:.10g} eV",
        f"- Fermi energy source: {result.fermi_source}",
        f"- Energy handling: {result.energy_note}",
        "",
        "## Energy reference convention",
        "",
        "All energies in this analysis are converted to the absolute, non-EF-subtracted scale.",
        "",
        "- QE DFT band energies are used directly.",
        "- QE/EPW/Wannier band energies are used directly.",
        "- VASP BAND.dat energies are generated by post-processing and have already been shifted by -EF, so EF is added back before comparison.",
        "- No global EF subtraction is applied in plotting or fitting-quality analysis.",
        "",
        "## 2. 横坐标与能量对齐",
        "",
        f"- align_x_method: {result.align_method}",
        f"- align_x_factor: {result.align_factor:.10g}",
        f"- align_y_shift: {result.y_shift:.10g} eV",
        f"- Matched DFT band indices: {', '.join(str(item) for item in result.matched_dft_indices)}",
        "",
        "## 3. 误差统计",
        "",
        f"- metric_energy_min: {result.metric_energy_min:.6g} eV",
        f"- metric_energy_max: {result.metric_energy_max:.6g} eV",
        f"- near_fermi_window: E_F +/- {result.near_fermi_window:.6g} eV",
        f"- Overall RMSE: {result.overall_rmse:.6g} eV",
        f"- Overall max error: {result.overall_max:.6g} eV",
        f"- Near-Fermi RMSE: {result.near_rmse:.6g} eV",
        f"- Near-Fermi max error: {result.near_max:.6g} eV",
        f"- DFT Fermi crossing bands: {result.dft_cross_count}",
        f"- Wannier Fermi crossing bands: {result.wannier_cross_count}",
        f"- Fermi crossing consistent: {result.crossing_consistent}",
        f"- Quality basis: {result.quality_basis}",
        "",
        "## 4. 每条关键能带误差",
        "",
        "| Band | RMSE (eV) | Max error (eV) | DFT cross E_F | Wannier cross E_F |",
        "|---:|---:|---:|---|---|",
    ]
    for row in sorted(result.per_band, key=lambda item: float(item["rmse"]), reverse=True):
        lines.append(
            f"| {row['band_index']} | {float(row['rmse']):.6g} | {float(row['max_error']):.6g} | "
            f"{row['dft_cross_fermi']} | {row['wannier_cross_fermi']} |"
        )
    d = result.diagnostics
    lines += ["", "## 5. 原始评分与独立检查", "", f"原始评分 **{result.quality}**",
              f"独立检查 **{result.validation_status}**", "",
              f"- 高对称点证据 {d['path_evidence']['status']}",
              f"- k 点数（DFT / Wannier） {d['dft_kpoints']} / {d['wannier_kpoints']}",
              f"- 对齐后端点残差 {d['endpoint_residual']}",
              f"- 近费米样本数 {d['near_sample_count']}",
              f"- 全部 DFT 穿费米能带 {d['all_dft_crossing_bands']}",
              f"- 全部 Wannier 穿费米能带 {d['all_wannier_crossing_bands']}",
              f"- 未匹配的 DFT 穿费米能带 {d['unmatched_dft_crossing_bands']}",
              "穿费米带数沿用原版能量范围及容差规则，不等于逐个交点匹配或三维费米面验证。", ""]
    if result.warnings:
        lines += ["## 6. Warnings", ""]
        lines.extend(f"- {item}" for item in result.warnings)
        lines.append("")
    if result.suggestions:
        lines += ["## 7. 修改建议", ""]
        lines.extend(f"- {item}" for item in result.suggestions)
    elif result.validation_status == "pass" and result.quality == "good":
        lines.append("当前阈值下拟合质量较好。")
    path = output_dir / "fit_quality_report.md"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path.resolve()


def print_summary(result: FitResult, outputs: Sequence[Path]) -> None:
    print(f"读取的 DFT 文件: {result.dft.path}")
    print(f"读取的 Wannier 文件: {result.wannier.path}")
    print(f"费米能级: {result.fermi_energy:.10g} eV")
    print(f"费米能级来源: {result.fermi_source}")
    print(f"横坐标对齐因子: {result.align_factor:.10g}")
    print(f"RMSE: {result.overall_rmse:.6g} eV")
    print(f"最大误差: {result.overall_max:.6g} eV")
    print(f"费米面交叉是否一致: {result.crossing_consistent}")
    print(f"原始评分: {result.quality}；独立检查: {result.validation_status}")
    for item in result.warnings:
        print(f"WARNING: {item}")
    print("输出文件路径:")
    for path in outputs:
        print(f"  {path}")


def write_fit_json(result, config, output_dir):
    keys = ("backend", "fermi_energy", "fermi_source", "energy_note", "align_factor", "align_method",
            "y_shift", "metric_energy_min", "metric_energy_max", "near_fermi_window", "quality_basis",
            "matched_dft_indices", "overall_rmse", "overall_max", "near_rmse", "near_max",
            "dft_cross_count", "wannier_cross_count", "crossing_consistent", "per_band", "quality",
            "validation_status", "diagnostics", "warnings", "suggestions")
    data = {key: getattr(result, key) for key in keys}
    sources = {"dft": file_record(result.dft.path), "wannier": file_record(result.wannier.path),
               "config": file_record(workspace.INPUT_DAT)}
    if not result.fermi_source.startswith("manual "):
        sources["fermi"] = file_record(result.fermi_source)
    data.update(schema_version=1, version=__version__, sources=sources, energy_unit="eV",
                metric_focus=text_cfg(config, "fit_check", "metric_focus", "fermi"),
                max_allowed_rmse=float_cfg(config, "fit_check", "max_allowed_rmse", 0.05),
                max_allowed_near_fermi_error=float_cfg(config, "fit_check", "max_allowed_near_fermi_error", 0.03))
    return write_json(output_dir / "fit_quality.json", data)


def run_feature_three(args: argparse.Namespace) -> int:
    config = load_config()
    if not bool_cfg(config, "fit_check", "enable", True):
        print("fit_check.enable = false，已跳过拟合质量分析。")
        return 0
    result = run_fit_quality(args.backend, config, getattr(args, "dft_band", None), getattr(args, "wannier_band", None))
    output_dir = workspace.backend_output_dir(args.backend.upper())
    output_dir.mkdir(parents=True, exist_ok=True)
    outputs = [write_fit_report(result, config, output_dir)]
    outputs.extend(plot_fit_bands(result, config, output_dir))
    outputs.extend(plot_fit_errors(result, config, output_dir))
    outputs.append(write_fit_json(result, config, output_dir))
    print_summary(result, outputs)
    return 0
