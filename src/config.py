"""Single, strict reader for old flat input.dat files and their named sections."""
from __future__ import annotations

import math
import re
from pathlib import Path
from typing import Dict


def _number(name, value):
    try:
        x = float(value.replace("D", "E").replace("d", "e"))
    except ValueError as exc:
        raise ValueError(f"{name} 需要数值，实际为 {value!r}") from exc
    if not math.isfinite(x):
        raise ValueError(f"{name} 必须是有限值")
    return x


def validate_settings(cfg: Dict[str, str]) -> None:
    enums = {
        "backend": {"vasp", "qe", "epw"},
        "task": {"all", "band", "projection", "fit_quality", "fit_check", "check", "init", "menu"},
        "force_rule": {"auto", "rule1", "rule2"},
        "metric_focus": {"fermi", "full", "selected"},
        "align_x_method": {"endpoint", "highsym", "least_squares"},
    }
    for key, choices in enums.items():
        if key in cfg and cfg[key].lower() not in choices:
            raise ValueError(f"{key}={cfg[key]} 无效，可选 {', '.join(sorted(choices))}")
    for key in ("enable", "align_y", "check_band_crossing_count", "plot_format_png",
                "plot_format_pdf", "plot_show_fermi", "plot_show_error_zero",
                "band_plot_show_klabels", "band_plot_show_grid"):
        if key in cfg and cfg[key].lower() not in {
                "yes", "no", "true", "false", "on", "off", "1", "0", "y", "n"}:
            raise ValueError(f"{key} 需要 true 或 false")
    if "fermi_interval" in cfg:
        parts = cfg["fermi_interval"].replace(",", " ").split()
        pair = [_number("fermi_interval", v) for v in parts]
        if len(pair) != 2 or pair[0] >= pair[1]:
            raise ValueError("fermi_interval 应为两个递增的有限数值，例如 -2 2")
        cfg["fermi_interval"] = " ".join(s.replace("D", "E").replace("d", "e") for s in parts)
    optional = {"fermi_energy", "fit_fermi_energy", "align_x", "num_band",
                "band_plot_ymin", "band_plot_ymax", "plot_energy_min", "plot_energy_max",
                "metric_energy_min", "metric_energy_max"}
    positive = {"near_fermi_window", "orbital_anisotropy_ratio", "plot_dpi", "band_plot_dpi",
                "band_plot_width", "band_plot_height", "band_plot_linewidth", "num_band", "align_x"}
    nonnegative = {"fermi_tolerance", "max_allowed_rmse", "max_allowed_near_fermi_error",
                   "max_allowed_crossing_shift", "min_gap_threshold", "extra_bands_for_diswin"}
    ratios = {"projection_threshold_1", "projection_threshold_2", "above_fermi_ratio"}
    numbers = {}
    for key in sorted(set(cfg) & (optional | positive | nonnegative | ratios)):
        raw = cfg[key]
        if key in optional and raw.lower() == "auto":
            cfg[key] = "auto"
            continue
        x = numbers[key] = _number(key, raw)
        cfg[key] = raw.replace("D", "E").replace("d", "e")
        if key in ratios and (x < 0 or x > 1 or (x == 0 and key.startswith("projection_"))):
            raise ValueError(f"{key} 超出比例范围")
        if (key in positive and x <= 0) or (key in nonnegative and x < 0):
            raise ValueError(f"{key} 超出可用范围")
        if key in {"num_band", "extra_bands_for_diswin", "plot_dpi", "band_plot_dpi"}:
            if not x.is_integer():
                raise ValueError(f"{key} 需要整数")
            cfg[key] = str(int(x))
    for lo, hi in [("metric_energy_min", "metric_energy_max"), ("plot_energy_min", "plot_energy_max"),
                   ("band_plot_ymin", "band_plot_ymax")]:
        if lo in numbers and hi in numbers and numbers[lo] >= numbers[hi]:
            raise ValueError(f"{lo} 必须小于 {hi}")


def read_settings(path: Path) -> Dict[str, str]:
    """Keys in original AWBF input.dat are unique across sections. Keep '#' in PDOS names."""
    path = Path(path)
    cfg = {}
    seen = {}
    for no, raw in enumerate(path.read_text(encoding="utf-8-sig").splitlines(), 1):
        line = re.split(r"(?:^|\s+)#", raw, maxsplit=1)[0].strip()
        if not line or line.startswith(("!", ";")) or re.fullmatch(r"\[[^]]+\]", line):
            continue
        key, sep, value = line.partition("=")
        key, value = key.strip().lower(), value.strip()
        if not sep or not re.fullmatch(r"[a-z_]\w*", key) or not value:
            raise ValueError(f"{path}:{no} 无效配置，应为 key = value")
        if key in seen:
            raise ValueError(f"{path}:{no} 重复字段 {key}，首次出现于第 {seen[key]} 行")
        seen[key] = no
        cfg[key] = value
    if not cfg:
        raise ValueError(f"配置文件为空：{path}")
    validate_settings(cfg)
    return cfg
