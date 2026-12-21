"""Shared inputs and outputs for projection and band analysis."""
from __future__ import annotations
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple
import numpy as np


@dataclass
class Context:
    backend: str
    task: str
    cfg: Dict[str, str]
    input_dir: Path
    output_dir: Path
    warnings: List[str]


@dataclass
class StructureInfo:
    structure_file: Optional[Path]
    elements: Dict[str, int]
    formula: str
    atoms: List[str] = field(default_factory=list)


@dataclass
class PdosResult:
    fermi_energy: float
    e_min: float
    e_max: float
    structure: StructureInfo
    spin_mode: str
    soc: bool
    detail_rows: List[Dict[str, object]]
    summary_rows: List[Dict[str, object]]
    energy_curves: Dict[str, Tuple[np.ndarray, np.ndarray]]
    recommendations: List[Dict[str, object]]
    provenance: dict = field(default_factory=dict)


@dataclass
class BandData:
    path: Path
    k_distances: List[float]
    bands: List[List[float]]
    high_symmetry: List[Tuple[float, str]]
    labels_path: Optional[Path] = None
