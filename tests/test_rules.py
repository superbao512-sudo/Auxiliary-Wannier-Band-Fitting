"""Baseline hashes are calculated on stripped UTF-8 function text, LF newlines."""
from pathlib import Path
import json
import re
import hashlib
import unittest
from src.config import read_settings


class FrozenRules(unittest.TestCase):
    root = Path(__file__).resolve().parents[1]

    def test_original_functions(self):
        rules = json.loads((self.root / "tests/rules_v10.json").read_text(encoding="utf-8"))
        self.assertEqual(len(rules), 11)
        for name, rec in rules.items():
            with self.subTest(name=name):
                source = (self.root / "src" / rec["file"]).read_text(encoding="utf-8")
                text = re.search(r"^def "+name+r"\(.*?(?=^def |^class |\Z)", source, re.S | re.M).group().strip()
                self.assertEqual(hashlib.sha256(text.encode("utf-8")).hexdigest(), rec["sha256"])

    def test_empirical_defaults(self):
        settings = read_settings(self.root / "input.dat")
        expected = dict(projection_threshold_1=0.85, projection_threshold_2=0.95,
                        orbital_anisotropy_ratio=3, min_gap_threshold=0.05, extra_bands_for_diswin=8,
                        above_fermi_ratio=0.30, near_fermi_window=1, fermi_tolerance=0.02,
                        max_allowed_rmse=0.05, max_allowed_near_fermi_error=0.03,
                        max_allowed_crossing_shift=0.03)
        self.assertEqual([float(x) for x in settings["fermi_interval"].split()], [-2,2])
        self.assertEqual(settings["force_rule"], "auto")
        self.assertEqual(settings["metric_focus"], "fermi")
        for key, value in expected.items():
            self.assertEqual(float(settings[key]), value)
