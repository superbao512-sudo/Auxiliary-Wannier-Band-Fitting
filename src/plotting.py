"""Headless paired PNG/PDF output for functions 1 and 2."""
from __future__ import annotations
import math
from pathlib import Path
from typing import Dict, Optional, Sequence, Tuple
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from .models import Context, PdosResult, BandData


def trunc1(value: float) -> str:
    scaled = math.trunc(float(value) * 10.0) / 10.0
    if scaled == 0:
        scaled = 0.0
    return f"{scaled:.1f}"


def cfg_float(cfg: Dict[str, str], key: str, default: float) -> float:
    value = cfg.get(key, "auto").strip()
    if value.lower() == "auto":
        return default
    try:
        return float(value)
    except ValueError:
        return default


def cfg_bool(cfg: Dict[str, str], key: str, default: bool) -> bool:
    value = cfg.get(key, "").strip().lower()
    if not value:
        return default
    return value in {"1", "yes", "true", "on", "y"}


def setup_plot() -> None:
    from matplotlib import font_manager
    families = {f.name for f in font_manager.fontManager.ttflist}
    plt.rcParams["font.family"] = "Times New Roman" if "Times New Roman" in families else "DejaVu Serif"
    plt.rcParams["axes.unicode_minus"] = False


def save_fig(path_base: Path, dpi: int = 300) -> None:
    path_base.parent.mkdir(parents=True, exist_ok=True)
    plt.tight_layout()
    plt.savefig(path_base.with_suffix(".png"), dpi=dpi, facecolor="white")
    plt.savefig(path_base.with_suffix(".pdf"), dpi=dpi, facecolor="white")
    plt.close()


def plot_pdos(ctx: Context, result: PdosResult) -> None:
    setup_plot()
    plt.figure(figsize=(7.2, 4.6))
    for label, (energies, values) in result.energy_curves.items():
        plt.plot(energies, values, label=label, lw=1.2)
    plt.axvline(result.fermi_energy, color="k", ls="--", lw=1.0, label="Fermi energy")
    plt.xlabel("Energy (eV)")
    plt.ylabel("PDOS")
    plt.title("DFT PDOS")
    if result.energy_curves:
        plt.legend(fontsize=8)
    save_fig(ctx.output_dir / "dft_pdos_plot")


def plot_bar(path_base: Path, data: Sequence[Tuple[str, float]], title: str) -> None:
    setup_plot()
    data = [(label, value) for label, value in data if value > 0]
    if not data:
        data = [("none", 0.0)]
    labels, values = zip(*data[:40])
    width = max(7.2, min(16.0, 0.35 * len(labels) + 5.0))
    plt.figure(figsize=(width, 4.8))
    bars = plt.bar(range(len(labels)), values, color="#4C78A8")
    plt.ylabel("Percent (%)")
    plt.title(title)
    plt.xticks(range(len(labels)), labels, rotation=55, ha="right", fontsize=8)
    for bar, value in zip(bars, values):
        plt.text(bar.get_x() + bar.get_width() / 2, bar.get_height(), f"{value:.1f}%", ha="center", va="bottom", fontsize=7)
    save_fig(path_base)


def band_plot_options(cfg: Dict[str, str], bands: Sequence[Sequence[float]]) -> Dict[str, object]:
    flat = [float(value) for band in bands for value in band]
    auto_ymin = min(flat) if flat else -1.0
    auto_ymax = max(flat) if flat else 1.0
    return {
        "ymin": cfg_float(cfg, "band_plot_ymin", auto_ymin),
        "ymax": cfg_float(cfg, "band_plot_ymax", auto_ymax),
        "width": cfg_float(cfg, "band_plot_width", 7.2),
        "height": cfg_float(cfg, "band_plot_height", 4.8),
        "linewidth": cfg_float(cfg, "band_plot_linewidth", 0.65),
        "dpi": int(cfg_float(cfg, "band_plot_dpi", 300)),
        "show_klabels": cfg_bool(cfg, "band_plot_show_klabels", True),
        "show_grid": cfg_bool(cfg, "band_plot_show_grid", True),
    }


def plot_band(path_base: Path, data: BandData, fermi: float, window: Optional[Dict[str, object]], cfg: Optional[Dict[str, str]] = None) -> None:
    setup_plot()
    opts = band_plot_options(cfg or {}, data.bands)
    plt.figure(figsize=(float(opts["width"]), float(opts["height"])))
    for band in data.bands:
        plt.plot(data.k_distances[: len(band)], band, color="#222222", lw=float(opts["linewidth"]))
    plt.axhline(fermi, color="red", ls="--", lw=1.0, label="Fermi energy")
    if window:
        for key, color in [("dis_win_min", "#4C78A8"), ("dis_win_max", "#4C78A8"), ("dis_froz_min", "#F58518"), ("dis_froz_max", "#F58518")]:
            plt.axhline(float(window[key]), color=color, ls=":", lw=1.0)
            plt.text(data.k_distances[-1], float(window[key]), f" {key}={trunc1(float(window[key]))}", fontsize=7, va="center")
    if data.high_symmetry and bool(opts["show_klabels"]):
        xs, labels = zip(*data.high_symmetry)
        plt.xticks(xs, labels)
        if bool(opts["show_grid"]):
            for x in xs:
                plt.axvline(x, color="#BBBBBB", lw=0.5)
    plt.ylim(float(opts["ymin"]), float(opts["ymax"]))
    plt.xlabel("k-distance")
    plt.ylabel("Energy (eV)")
    plt.title("DFT band")
    save_fig(path_base, int(opts["dpi"]))


def plot_band_windows(path_base: Path, data: BandData, fermi: float, windows: Sequence[Dict[str, object]], cfg: Optional[Dict[str, str]] = None) -> None:
    if not windows:
        plot_band(path_base, data, fermi, None, cfg)
        return
    setup_plot()
    opts = band_plot_options(cfg or {}, data.bands)
    n = len(windows)
    cols = 2 if n > 1 else 1
    rows = math.ceil(n / cols)
    fig, axes = plt.subplots(rows, cols, figsize=(float(opts["width"]) * cols, float(opts["height"]) * rows), squeeze=False)
    for ax, window in zip(axes.ravel(), windows):
        for band in data.bands:
            ax.plot(data.k_distances[: len(band)], band, color="#222222", lw=float(opts["linewidth"]))
        ax.axhline(fermi, color="red", ls="--", lw=0.9)
        ax.axhspan(float(window["dis_win_min"]), float(window["dis_win_max"]), color="#4C78A8", alpha=0.12)
        ax.axhspan(float(window["dis_froz_min"]), float(window["dis_froz_max"]), color="#F58518", alpha=0.18)
        ax.set_title(f"{', '.join(str(x) for x in window['projections'])}; num_wann={window['num_wann']}", fontsize=10)
        ax.set_xlabel("k-distance")
        ax.set_ylabel("Energy (eV)")
        ax.set_ylim(float(opts["ymin"]), float(opts["ymax"]))
        ax.text(0.01, 0.98, f"win [{trunc1(float(window['dis_win_min']))}, {trunc1(float(window['dis_win_max']))}]\nfroz [{trunc1(float(window['dis_froz_min']))}, {trunc1(float(window['dis_froz_max']))}]", transform=ax.transAxes, va="top", fontsize=8)
        if data.high_symmetry and bool(opts["show_klabels"]):
            xs, labels = zip(*data.high_symmetry)
            ax.set_xticks(xs)
            ax.set_xticklabels(labels)
            if bool(opts["show_grid"]):
                for x in xs:
                    ax.axvline(x, color="#BBBBBB", lw=0.5)
    for ax in axes.ravel()[len(windows) :]:
        ax.axis("off")
    plt.tight_layout()
    plt.savefig(path_base.with_suffix(".png"), dpi=int(opts["dpi"]), facecolor="white")
    plt.savefig(path_base.with_suffix(".pdf"), dpi=int(opts["dpi"]), facecolor="white")
    plt.close(fig)
