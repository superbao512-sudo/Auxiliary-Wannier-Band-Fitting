"""Independent checks for feature 3. No score, band assignment or energy changes."""
from __future__ import annotations

from .provenance import digest, atomic_json
import re
from pathlib import Path

import numpy as np


def file_record(path):
    path = Path(path)
    return {"path": str(path.resolve()), "sha256": digest(path)}


def write_json(path, data):
    atomic_json(path, data)
    return path.resolve()


def _read_nodes(path, mode):
    """Return only observable path markers. QE band.out does not contain named labels."""
    names, coords = [], []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        fields = line.split()
        if not fields or fields[0].startswith("#"):
            continue
        if mode == "qe":
            m = re.search(r"high-symmetry point:.*x coordinate\s+(\S+)", line, re.I)
            if m:
                coords.append(float(m.group(1)))
            continue
        if mode == "vasp" and len(fields) != 2:
            continue
        index = 1 if mode == "vasp" else 2
        if len(fields) <= index:
            raise ValueError(f"{path} 高对称点数据列不足")
        try:
            coords.append(float(fields[index]))
        except ValueError:
            if mode == "vasp" and not coords:
                continue
            raise ValueError(f"{path} 高对称点横坐标无效")
        names.append(fields[0].strip("$").upper().replace("\\GAMMA", "GAMMA").replace("Γ", "GAMMA"))
    if not coords:
        return [], []
    if len(coords) < 2 or not np.isfinite(coords).all() or np.any(np.diff(coords) < 0) or coords[-1] <= coords[0]:
        raise ValueError(f"{path} 高对称点坐标无效")
    return names, coords


def _path_evidence(backend, dft, wannier, factor, warnings, marker_path=None):
    dft_names = ("KLABELS",) if backend == "VASP" else ("band.out", "bands.out")
    files = [dft.path.parent / name for name in dft_names if (dft.path.parent / name).is_file()]
    if marker_path is not None:
        files = [marker_path]
    w_path = wannier.path.with_suffix(".labelinfo.dat")
    evidence = {"status": "unverified", "sources": [], "labels_checked": False}
    if len(files) > 1:
        warnings.append("有多份 DFT 高对称点文件，无法唯一核对路径。")
        return evidence
    if not files or not w_path.is_file():
        warnings.append("未同时提供 DFT 和 Wannier 高对称点文件。横坐标对齐不能验证两条 k 路径相同。")
        return evidence
    evidence["sources"] = [file_record(p) for p in (files[0], w_path)]
    dn, dx = _read_nodes(files[0], "vasp" if backend == "VASP" else "qe")
    wn, wx = _read_nodes(w_path, "wannier")
    if not dx or not wx:
        warnings.append("路径文件未提供足够的高对称点信息，无法确认 k 路径。")
        return evidence
    evidence.update(dft_labels=dn, wannier_labels=wn, dft_nodes=dx, wannier_nodes=wx)
    # VASPKIT KLABELS may round to 0.001. Do not infer unobserved k-vectors.
    if len(dx) != len(wx) or not np.allclose(dx, np.array(wx) * factor, atol=1e-3, rtol=1e-5):
        raise ValueError("高对称点数量或位置不一致，无法用单一横坐标比例比较两条 k 路径")
    if not np.allclose([dx[0], dx[-1]], [dft.x[0], dft.x[-1]], atol=1e-3, rtol=1e-5):
        raise ValueError("高对称点文件的端点与能带数据不一致")
    if dn and wn:
        if dn != wn:
            raise ValueError("DFT 和 Wannier 高对称点标签顺序不一致，请检查 k 路径或统一标签")
        evidence.update(status="labels_and_distances_consistent", labels_checked=True)
    else:
        evidence["status"] = "distances_only"
        warnings.append("仅高对称点距离相符，缺少成对标签或三维 k 坐标证据，无法确认路径。")
    return evidence


def alignment_diagnostics(backend, dft, wannier, aligned, factor, warnings, marker_path=None):
    if not np.isfinite(factor) or factor <= 0 or not np.isfinite(aligned).all():
        raise ValueError("横坐标缩放因子必须为有限正数，且缩放后的坐标必须有限")
    if len(wannier.bands) > len(dft.bands):
        raise ValueError("Wannier 带数多于 DFT 带数，无法完整匹配")
    if np.any(np.diff(aligned) == 0):
        repeats = np.diff(aligned) == 0
        if np.any(np.abs(np.diff(wannier.bands, axis=1)[:, repeats]) > 1e-8):
            raise ValueError("同一 Wannier 横坐标对应多个不同能量，无法安全插值，请分段比较")
        warnings.append("Wannier 网格含等能重复点。")
    if np.any(np.diff(dft.x) == 0):
        warnings.append("DFT k 距离存在重复点，可能包含不连续路径分段，请核对端点。")
    limits = np.array([0, -1])
    residual = np.abs(dft.x[limits] - aligned[limits])
    if not np.allclose(dft.x[limits], aligned[limits], rtol=1e-5, atol=1e-6):
        raise ValueError("对齐后 k 路径端点不一致，拒绝截断或外推；请核对路径和 align_x")
    if dft.x.size != aligned.size or not np.allclose(dft.x, aligned, rtol=1e-5, atol=1e-6):
        interpolated = True
    else:
        interpolated = False
    path = _path_evidence(backend, dft, wannier, factor, warnings, marker_path)
    return {"endpoint_residual": residual.tolist(), "different_sampling": interpolated,
            "dft_kpoints": int(len(dft.x)), "wannier_kpoints": int(len(wannier.x)),
            "path_evidence": path}


def crossing_diagnostics(dft, wannier, matched_indices, fermi, tolerance, warnings):
    def crossing_indices(bands):
        return [i for i, band in enumerate(bands, 1)
                if np.min(band) <= fermi + tolerance and np.max(band) >= fermi - tolerance]

    dft_all = crossing_indices(dft)
    wannier_all = crossing_indices(wannier)
    missing = sorted(set(dft_all).difference(matched_indices))
    inconsistent = [idx for j, idx in enumerate(matched_indices, 1)
                    if (idx in dft_all) != (j in wannier_all)]
    if missing:
        warnings.append(f"未匹配的 DFT 穿费米能带为 {missing}，原始评分仅计算匹配子集。")
    if inconsistent:
        warnings.append(f"原始网格中逐带穿费米状态不一致，DFT 带号为 {inconsistent}。")
    return {"all_dft_crossing_bands": dft_all, "all_wannier_crossing_bands": wannier_all,
            "unmatched_dft_crossing_bands": missing, "inconsistent_crossing_bands": inconsistent,
            "coverage_ok": not missing and not inconsistent and len(dft_all) == len(wannier_all),
            "definition": "band envelope intersects E_F ± tolerance; this does not count individual crossings"}
