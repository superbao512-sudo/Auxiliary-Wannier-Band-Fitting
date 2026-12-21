"""Unmodified AWBF 1.0 projection and window rules. Diagnostics live outside this module."""
from __future__ import annotations
from typing import Dict, List, Optional, Sequence, Tuple
from .models import Context, PdosResult


ORBITAL_DEGENERACY = {
    "s": 1,
    "p": 3,
    "d": 5,
    "f": 7,
    "sp3": 4,
    "px": 1,
    "py": 1,
    "pz": 1,
    "dxy": 1,
    "dyz": 1,
    "dz2": 1,
    "dxz": 1,
    "dx2-y2": 1,
}


def count_num_wann(projections: Sequence[str], elements: Dict[str, int]) -> int:
    total = 0
    for projection in projections:
        if ":" not in projection:
            continue
        element, orbital_text = projection.split(":", 1)
        atom_count = elements.get(element.strip(), 1)
        orbitals = [item.strip() for item in orbital_text.split(",") if item.strip()]
        total += atom_count * sum(ORBITAL_DEGENERACY.get(orb, 1) for orb in orbitals)
    return total


def choose_until(summary: Sequence[Dict[str, object]], threshold: float) -> Tuple[List[str], float]:
    projections: List[str] = []
    cumulative = 0.0
    for row in summary:
        projections.append(f"{row['element']}:{row['orbital_group']}")
        cumulative += float(row["percent"]) / 100.0
        if cumulative >= threshold:
            break
    if not projections and summary:
        row = summary[0]
        projections.append(f"{row['element']}:{row['orbital_group']}")
        cumulative = float(row["percent"]) / 100.0
    return projections, cumulative


def anisotropy_projection(
    detail_rows: Sequence[Dict[str, object]],
    base: Sequence[str],
    ratio: float,
) -> Tuple[Optional[List[str]], List[str]]:
    by_element_group: Dict[Tuple[str, str], List[Dict[str, object]]] = {}
    for row in detail_rows:
        group = str(row["orbital_group"])
        orbital = str(row["orbital"])
        if group in {"p", "d"} and orbital != group:
            by_element_group.setdefault((str(row["element"]), group), []).append(row)
    replacements: Dict[str, List[str]] = {}
    reasons: List[str] = []
    base_set = set(base)
    for (element, group), rows in by_element_group.items():
        projection_key = f"{element}:{group}"
        if projection_key not in base_set:
            continue
        by_orbital: Dict[str, float] = {}
        for row in rows:
            by_orbital[str(row["orbital"])] = by_orbital.get(str(row["orbital"]), 0.0) + float(row["integral_weight"])
        nonzero = [value for value in by_orbital.values() if value > 0]
        if len(nonzero) >= 2 and max(nonzero) / min(nonzero) >= ratio:
            dominant = max(by_orbital, key=by_orbital.get)
            replacements[projection_key] = [f"{element}:{dominant}"]
            reasons.append(f"{element}:{dominant} 明显强于同壳层其他分轨道。")
    if not replacements:
        return None, []
    resolved: List[str] = []
    for projection in base:
        resolved.extend(replacements.get(projection, [projection]))
    return resolved, reasons


def build_recommendations(ctx: Context, result: PdosResult) -> List[Dict[str, object]]:
    threshold1 = float(ctx.cfg.get("projection_threshold_1", "0.85"))
    threshold2 = float(ctx.cfg.get("projection_threshold_2", "0.95"))
    projections1, cumulative1 = choose_until(result.summary_rows, threshold1)
    projections2, cumulative2 = choose_until(result.summary_rows, threshold2)
    recs = [
        {
            "index": 1,
            "title": "Priority recommendation",
            "projections": projections1,
            "num_wann": count_num_wann(projections1, result.structure.elements),
            "cumulative": cumulative1,
            "reason": "该方案使用费米窗口内最主要的元素-轨道壳层。",
        },
        {
            "index": 2,
            "title": "Expanded recommendation",
            "projections": projections2,
            "num_wann": count_num_wann(projections2, result.structure.elements),
            "cumulative": cumulative2,
            "reason": "该方案包含更多杂化轨道，对复杂能带更稳健。",
        },
    ]
    resolved, reasons = anisotropy_projection(
        result.detail_rows,
        projections2,
        float(ctx.cfg.get("orbital_anisotropy_ratio", "3.0")),
    )
    if resolved:
        recs.append(
            {
                "index": 3,
                "title": "Orbital-resolved recommendation",
                "projections": resolved,
                "num_wann": count_num_wann(resolved, result.structure.elements),
                "cumulative": cumulative2,
                "reason": "；".join(reasons),
            }
        )
    return recs


def find_gap_below(stats: Sequence[Dict[str, object]], fermi: float, threshold: float) -> Optional[Tuple[int, float]]:
    best: Optional[Tuple[int, float, float]] = None
    ordered = sorted(stats, key=lambda row: int(row["band_index"]))
    for left, right in zip(ordered[:-1], ordered[1:]):
        left_max = float(left["energy_max_eV"])
        right_min = float(right["energy_min_eV"])
        if left_max < right_min < fermi and right_min - left_max >= threshold:
            gap = 0.5 * (left_max + right_min)
            distance = fermi - gap
            candidate = (int(right["band_index"]), gap, distance)
            if best is None or distance < best[2]:
                best = candidate
    return (best[0], best[1]) if best else None


def window_for_recommendation(
    ctx: Context,
    stats: Sequence[Dict[str, object]],
    rec: Dict[str, object],
    fermi: float,
) -> Dict[str, object]:
    nbands = len(stats)
    m = max(1, min(int(rec["num_wann"]), nbands))
    extra = max(0, int(float(ctx.cfg.get("extra_bands_for_diswin", "8"))))
    force_rule = ctx.cfg.get("force_rule", "auto").lower()
    threshold = float(ctx.cfg.get("min_gap_threshold", "0.05"))
    cross = [int(row["band_index"]) for row in stats if str(row["cross_fermi"]) == "true"]
    gap = find_gap_below(stats, fermi, threshold)
    use_rule1 = gap is not None and force_rule != "rule2"
    if force_rule == "rule1" and gap is None:
        ctx.warnings.append("force_rule=rule1，但未找到满足阈值的费米能级下方空带区域，已回退规则二。")
        use_rule1 = False
    if use_rule1 and gap:
        start, egap = gap
        end = min(nbands, start + m - 1)
        dis_froz_max_idx = min(nbands, start + m)
        dis_win_max_idx = min(nbands, start + m + extra)
        covered = set(range(start, end + 1))
        warnings = []
        if any(index not in covered for index in cross):
            warnings.append("The current num_wann does not include all bands crossing the Fermi level.")
        return {
            "projection_index": rec["index"],
            "projections": rec["projections"],
            "num_wann": rec["num_wann"],
            "num_bands": nbands,
            "fit_start": start,
            "fit_end": end,
            "dis_win_min": egap,
            "dis_win_max": float(stats[dis_win_max_idx - 1]["energy_max_eV"]),
            "dis_froz_min": egap,
            "dis_froz_max": float(stats[dis_froz_max_idx - 1]["energy_min_eV"]),
            "rule": "规则一",
            "warnings": warnings,
            "reason": "费米能级下方存在满足阈值的空带区域。",
        }
    above_count = max(1, int(round(m * float(ctx.cfg.get("above_fermi_ratio", "0.30")))))
    first_above = next((int(row["band_index"]) for row in stats if float(row["energy_min_eV"]) > fermi), nbands)
    start = max(1, min(nbands - m + 1, first_above - (m - above_count)))
    if cross:
        start = min(start, min(cross))
        start = max(1, min(start, max(cross) - m + 1))
    end = min(nbands, start + m - 1)
    lo_idx = max(1, start - extra)
    hi_idx = min(nbands, end + extra)
    froz_hi_idx = min(nbands, end + 1)
    warnings = []
    if len(cross) > int(rec["num_wann"]):
        warnings.append("Critical Warning: The number of bands crossing the Fermi level is larger than num_wann.")
    if gap is None:
        warnings.append("未找到合适空带区域，已使用规则二。")
    return {
        "projection_index": rec["index"],
        "projections": rec["projections"],
        "num_wann": rec["num_wann"],
        "num_bands": nbands,
        "fit_start": start,
        "fit_end": end,
        "dis_win_min": float(stats[lo_idx - 1]["energy_min_eV"]),
        "dis_win_max": float(stats[hi_idx - 1]["energy_max_eV"]),
        "dis_froz_min": float(stats[start - 1]["energy_max_eV"]),
        "dis_froz_max": float(stats[froz_hi_idx - 1]["energy_min_eV"]),
        "rule": "规则二",
        "warnings": warnings,
        "reason": "围绕费米能级选择目标能带并保留一定比例的费米能级以上能带。",
    }
