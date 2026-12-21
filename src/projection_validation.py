"""Strict source selection and reproducible provenance for AWBF features 1–2."""
from __future__ import annotations

import hashlib
import json
import math
import re
from pathlib import Path

import numpy as np

from . import __version__
from .provenance import atomic_json, digest


def finite(value, name):
    try:
        result = float(str(value).strip().replace("D", "E").replace("d", "e"))
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"{name} 必须是有限数值，当前为 {value!r}。") from exc
    if not math.isfinite(result):
        raise ValueError(f"{name} 必须是有限数值，当前为 {value!r}。")
    return result


def unique_file(directory, names):
    # Alias spellings on case-insensitive filesystems must not create ambiguity.
    matches = list(dict.fromkeys((directory / name).resolve() for name in names
                                  if (directory / name).is_file()))
    if len(matches) > 1:
        raise ValueError("自动搜索匹配多个文件，请在 input.dat 中指定唯一文件：" +
                         ", ".join(str(p) for p in matches))
    return matches[0] if matches else None


def source_path(ctx, value, names, required=True):
    value = value.strip()
    if value and value.lower() != "auto":
        path = Path(value).expanduser()
        path = (path if path.is_absolute() else ctx.input_dir / path).resolve()
        if not path.is_file():
            raise FileNotFoundError(f"指定文件不存在：{path}")
        return path
    path = unique_file(ctx.input_dir, names)
    if required and not path:
        raise FileNotFoundError(f"{ctx.input_dir} 缺少文件：" + " / ".join(names))
    return path


def fermi_file(ctx, required=True):
    if ctx.backend == "VASP":
        return source_path(ctx, ctx.cfg.get("vasp_outcar_file", "auto"), ["OUTCAR"], required)
    return source_path(ctx, ctx.cfg.get("qe_scf_out", "auto"), ["scf.out", "pw.out"], required)


def fermi_and_source(ctx):
    value = ctx.cfg.get("fermi_energy", "auto").strip()
    if value.lower() != "auto":
        return finite(value, "fermi_energy"), "input.dat:fermi_energy"
    path = fermi_file(ctx)
    pattern = r"\bE-fermi\s*:\s*(\S+)" if ctx.backend == "VASP" else r"\bFermi\s+energy\s+is\s+(\S+)"
    last = None
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            match = re.search(pattern, line, re.I)
            if match:
                last = match.group(1)
    # EFERMI in INCAR echoes may be a setting, not a computed Fermi level.
    if last is None:
        raise ValueError(f"在 {path} 中未找到已计算的 E-fermi / Fermi energy，"
                         "请核对计算输出或显式提供 fermi_energy。")
    return finite(last, f"{path} Fermi energy"), str(path)


def structure_file(ctx, required=True):
    if ctx.backend == "VASP":
        keys, names = ["structure_file", "vasp_structure_file"], ["POSCAR", "CONTCAR"]
    else:
        keys, names = ["structure_file", "qe_scf_in", "qe_structure_file"], ["scf.in", "relax.in", "vc-relax.in"]
    # A stock QE template names scf.in even for a standalone band task.
    # Only that optional default can be missing. An explicit custom path must exist.
    selected = next((k for k in keys if ctx.cfg.get(k, "auto").lower() != "auto"), None)
    value = ctx.cfg[selected] if selected else "auto"
    if not required and selected == "qe_structure_file" and value == "scf.in" and not (ctx.input_dir / value).is_file():
        return None
    return source_path(ctx, value, names, required)


def pdos_files(ctx):
    vasp = ctx.backend == "VASP"
    pattern = ctx.cfg.get("vasp_pdos" if vasp else "qe_pdos", "auto").strip()
    if pattern.lower() == "auto":
        pattern = "PDOS_*.dat" if vasp else "*.pdos_atm*"
    if not pattern or Path(pattern).is_absolute() or ".." in Path(pattern).parts:
        raise ValueError("PDOS 文件匹配模式必须是相对于当前后端输入目录的路径。")
    paths = sorted(p for p in ctx.input_dir.glob(pattern) if p.is_file())
    if not paths:
        raise FileNotFoundError(f"{ctx.input_dir} 缺少 PDOS 文件（{pattern}）。")
    if len({p.resolve() for p in paths}) != len(paths):
        raise ValueError("同一 PDOS 文件通过多个路径重复出现。")
    return paths


_QE_PDOS = re.compile(
    r"(?P<prefix>.+)\.pdos_atm#(?P<atom>\d+)\((?P<element>[^()]+)\)_wfc#(?P<wfc>\d+)\((?P<shell>[spdf])\)"
)


def qe_pdos_name(path):
    m = _QE_PDOS.fullmatch(path.name)
    if not m:
        raise ValueError(f"QE PDOS 文件名或壳层不支持，不能确定原子和轨道：{path.name}")
    return m.groupdict()


def validate_sources(ctx, structure, paths):
    if not structure.elements or not structure.atoms:
        raise ValueError("无法确定结构元素和原子序号，请检查结构文件。")
    if ctx.backend == "VASP":
        names = []
        for p in paths:
            match = re.fullmatch(r"PDOS[_-]?([A-Z][a-z]?)\.dat", p.name)
            if not match:
                raise ValueError(f"无法唯一识别元素级 VASP PDOS 文件：{p.name}，预期 PDOS_元素.dat。")
            names.append(match.group(1))
        if sorted(names) != sorted(structure.elements):
            raise ValueError(f"VASP PDOS 元素缺失、重复或与结构不一致：{names}，结构为 {list(structure.elements)}。")
        return
    prefixes = set()
    by_atom = {}
    for path in paths:
        info = qe_pdos_name(path)
        index = int(info["atom"])
        prefixes.add(info["prefix"])
        if not 1 <= index <= len(structure.atoms) or info["element"] != structure.atoms[index - 1]:
            raise ValueError(f"PDOS 原子编号或元素与 ATOMIC_POSITIONS 不符：{path.name}")
        key = int(info["wfc"])
        if key < 1 or key in by_atom.setdefault(index, {}):
            raise ValueError(f"PDOS 波函数编号无效或重复：{path.name}")
        by_atom[index][key] = info["shell"]
    if len(prefixes) != 1:
        raise ValueError(f"QE PDOS 包含多个前缀 {sorted(prefixes)}，请用 qe_pdos 指定唯一来源。")
    shells = {}
    for i, atom in enumerate(structure.atoms, 1):
        if i not in by_atom:
            raise ValueError(f"缺少第 {i} 个原子 {atom} 的 PDOS。")
        if sorted(by_atom[i]) != list(range(1, len(by_atom[i]) + 1)):
            raise ValueError(f"第 {i} 个原子 {atom} 的 PDOS 波函数编号不连续。")
        if shells.setdefault(atom, by_atom[i]) != by_atom[i]:
            raise ValueError(f"同一物种 {atom} 的原子 PDOS 壳层不完整或不一致。")


def validate_energy_grid(path, energies, interval, reference):
    if len(energies) < 2 or np.any(np.diff(energies) <= 0):
        raise ValueError(f"{path.name} 的 PDOS 能量网格必须严格递增，至少包含两点。")
    if reference is not None and (energies.shape != reference.shape or
                                  not np.allclose(energies, reference, rtol=0, atol=1e-7)):
        raise ValueError(f"{path.name} 的 PDOS 能量网格与其他文件不一致。")
    lo, hi = interval
    if np.count_nonzero((energies >= lo) & (energies <= hi)) < 2:
        raise ValueError(f"{path.name} 在积分窗口内不足两个采样点。")


def file_info(path):
    return {"path": str(path.resolve()), "sha256": digest(path), "size": path.stat().st_size}


def fingerprint(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True, ensure_ascii=False, allow_nan=False,
                                     separators=(",", ":")).encode("utf-8")).hexdigest()


def provenance(ctx, task, ef, source, paths, settings):
    payload = {
        "schema_version": 1, "program_version": __version__, "task": task, "backend": ctx.backend,
        "input_dir": str(ctx.input_dir.resolve()), "fermi_energy": ef, "fermi_source": source,
        "inputs": [file_info(p) for p in dict.fromkeys(p.resolve() for p in paths if p)],
        "settings": settings,
    }
    payload["input_fingerprint"] = fingerprint(payload)
    return payload


def write_report(path, report):
    """Commit only complete, finite reports. Ignore stale Markdown in all readers."""
    atomic_json(path, dict(report, report_sha256=fingerprint(report)))


def verify_report(path, provenance_data):
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
        if not isinstance(data, dict) or data.pop("report_sha256", None) != fingerprint(data):
            raise ValueError("校验和不符")
        if any(data.get(k) != v for k, v in provenance_data.items()):
            raise ValueError("输入文件、参数、后端、能级或程序版本已变化")
        if not isinstance(data.get("recommendations"), list) or not data["recommendations"]:
            raise ValueError("缺少投影建议")
    except (OSError, ValueError, TypeError) as exc:
        raise ValueError(f"{path.name} 不可复用：{exc}。请重新运行 projection 或手动指定 num_band。") from exc
    return data
