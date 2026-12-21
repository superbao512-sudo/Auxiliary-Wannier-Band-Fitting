"""Projection, window and provenance checks. All writes go to temporary workspaces."""
import json
from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from src import utils as core


class CoreTests(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.work = Path(folder.name)
        self.inputs = self.work / "inputs-file" / "QE"
        self.inputs.mkdir(parents=True)
        self.out = self.work / "outputs-file" / "QE"
        self.ctx = core.Context("QE", "all", {}, self.inputs, self.out, [])
        self.scf = self.inputs / "scf.out"
        self.scf.write_text("the Fermi energy is -0.3 ev\nthe Fermi energy is 0.0 ev\n")
        self.structure = self.inputs / "scf.in"
        self.structure.write_text("&SYSTEM\n nat=1, ntyp=1, lspinorb=.false., noncolin=.false.\n/\n"
                                  "ATOMIC_POSITIONS crystal\nB 0 0 0\nK_POINTS gamma\n")
        self.pdos = self.inputs / "run.pdos_atm#1(B)_wfc#1(s)"
        self.pdos.write_text("# E (eV) ldos(E) pdos(E)\n-2 1 1\n0 2 2\n2 1 1\n")
        self.dft = self.inputs / "band.dat.gnu"
        self.dft.write_text("0 -1\n1 1\n\n0 3\n1 4\n")

    def preview(self):
        return core.validate_core_inputs(self.ctx)

    def generate(self):
        with ExitStack() as stack:
            for name in ("plot_pdos", "plot_bar", "plot_band", "plot_band_windows"):
                stack.enter_context(patch.object(core, name))
            result = core.run_projection(self.ctx)
            core.run_band(self.ctx, result)
        return result

    def test_read_only_preview_and_numerics(self):
        before = set(self.work.rglob("*"))
        preview = self.preview()
        self.assertEqual(set(self.work.rglob("*")), before)
        self.assertEqual(preview["num_wann"], [1, 1])
        self.assertEqual(preview["fermi_energy"], 0.0)
        self.assertEqual(preview["spin_mode"], "nonspin")
        self.assertFalse(preview["path_checks"][0]["full_nscf_checked"])
        json.dumps(preview, allow_nan=False)

    def test_numpy_120_integration_fallback(self):
        # Emulate NumPy without trapezoid, including on versions that dropped trapz.
        trap = getattr(np, "trapezoid", None) or np.trapz
        with patch.object(np, "trapz", create=True, side_effect=trap) as integral, \
                patch.object(np, "trapezoid", None, create=True):
            row = core.make_pdos_row("QE", "B", "1", "s", "none",
                                     np.array([-2., 0., 2.]), np.array([1., 2., 1.]), 0., self.ctx)
            integral.assert_called_once()
        self.assertEqual(row["integral_weight"], 6.0)

    def test_legacy_example_regression(self):
        base = Path(__file__).resolve().parents[1] / "example" / "inputs-file"
        if not base.is_dir():
            self.skipTest("Legacy internal fixtures are not included in the public tree")
        for backend, formula, ef, nw, dims in [
            ("VASP", "MgB3", 5.9512, [13, 16, 10], (16, 180)),
            ("QE", "Te3", 8.6256, [9, 12], (60, 201)),
        ]:
            with self.subTest(backend=backend):
                sample = core.Context(backend, "all", {}, base / backend, self.out, [])
                info = core.validate_core_inputs(sample)
                self.assertEqual(info["formula"], formula)
                self.assertEqual(info["fermi_energy"], ef)
                self.assertEqual(info["num_wann"], nw)
                self.assertEqual((info["num_bands"], info["num_kpoints"]), dims)
                self.assertEqual(info["spin_mode"], "nonspin")
                if backend == "QE":
                    self.assertTrue(any("未完整覆盖" in w for w in info["warnings"]))
                    self.assertEqual([w["max_frozen"] for w in info["path_checks"]], [10, 13])
                else:
                    self.assertTrue(all(w["feasible_on_path"] for w in info["path_checks"]))
        self.assertFalse(self.out.exists())

    def test_manual_and_missing_fermi(self):
        self.ctx.cfg["fermi_energy"] = "-1.5D-1"
        self.assertEqual(core.read_fermi(self.ctx), -0.15)
        for value in ("nan", "Infinity", "?", "1.0 eV"):
            self.ctx.cfg["fermi_energy"] = value
            with self.assertRaises(ValueError):
                core.read_fermi(self.ctx)
        self.ctx.cfg.clear()
        self.scf.write_text("the Fermi energy is 0.1 ev\nthe Fermi energy is NaN ev\n")
        with self.assertRaises(ValueError):
            core.read_fermi(self.ctx)
        self.scf.unlink()
        with self.assertRaises(FileNotFoundError):
            core.read_fermi(self.ctx)

    def test_ambiguity_and_explicit_selection(self):
        (self.inputs / "pw.out").write_text("the Fermi energy is 7.0 ev\n")
        with self.assertRaisesRegex(ValueError, "多个"):
            self.preview()
        self.ctx.cfg["qe_scf_out"] = "scf.out"
        self.assertEqual(self.preview()["fermi_energy"], 0.0)
        self.ctx.cfg["qe_band_gnu"] = "missing"
        with self.assertRaises(FileNotFoundError):
            self.preview()
        self.ctx.cfg.pop("qe_band_gnu")
        (self.inputs / "other.pdos_atm#1(B)_wfc#1(s)").write_bytes(self.pdos.read_bytes())
        with self.assertRaises(ValueError):
            self.preview()
        self.ctx.cfg["qe_pdos"] = "run.pdos_atm*"
        self.assertEqual(self.preview()["num_bands"], 2)

    def test_no_epw_fallback(self):
        epw_dir = self.inputs.parent / "EPW"
        epw_dir.mkdir()
        epw = core.Context("EPW", "all", {}, epw_dir, self.out, [])
        with patch.object(core.workspace, "backend_input_dir", return_value=self.inputs):
            with self.assertRaisesRegex(FileNotFoundError, "PDOS"):
                core.validate_core_inputs(epw)
            with self.assertRaises(FileNotFoundError):
                core.read_fermi(epw)
            with self.assertRaises(FileNotFoundError):
                core.read_band(epw, 0.0)

    def test_manual_epw_band_needs_no_default_structure(self):
        epw_dir = self.inputs.parent / "EPW"
        epw_dir.mkdir()
        (epw_dir / "band.dat.gnu").write_bytes(self.dft.read_bytes())
        epw = core.Context("EPW", "band", {"fermi_energy": "0", "num_band": "1",
                           "qe_structure_file": "scf.in"}, epw_dir, self.out, [])
        self.assertEqual(core.validate_core_inputs(epw)["num_wann"], [1])
        epw.cfg["qe_structure_file"] = "custom_scf.in"
        with self.assertRaisesRegex(FileNotFoundError, "custom_scf.in"):
            core.validate_core_inputs(epw)

    def test_invalid_pdos(self):
        for data in ("", "0 0 0\n1 0 0", "-2 1 nan\n2 1 1", "-2 1 1\n2 1",
                     "-2 1 1\n-2 1 1", "-2 x 3\n2 2 2", "0 1 1\n3 1 1"):
            with self.subTest(data=data):
                self.pdos.write_text(data)
                with self.assertRaises(ValueError):
                    self.preview()
        self.pdos.unlink()
        with self.assertRaisesRegex(FileNotFoundError, "PDOS"):
            self.preview()
        self.assertFalse(self.out.exists())

    def test_structure_and_missing_atoms(self):
        for body in ("nat=1\nATOMIC_POSITIONS\nMg 0 0 0", "nat=2\nATOMIC_POSITIONS\nB 0 0 0",
                     "nat=2\nATOMIC_POSITIONS\nB 0 0 0\nB 0 0 0.5", "nat=1\nATOMIC_POSITIONS\nB 0 0 nan"):
            with self.subTest(body=body):
                self.structure.write_text(body)
                with self.assertRaises(ValueError):
                    self.preview()
        self.structure.unlink()
        with self.assertRaises(FileNotFoundError):
            self.preview()

    def test_reversed_bands_and_malformed_grids(self):
        self.dft.write_text("0 -1\n1 1\n\n1 4\n0 3\n")
        self.assertEqual(core.parse_band_file(self.dft), ([[-1, 1], [3, 4]], [0, 1]))
        for invalid in ("0 1\n1 2\n\n0 3\n2 4", "0 1\n1 2\n\n0 3", "0 1\n1 inf",
                        "0 1\n1 2 3", "# NKPTS & NBANDS: 2 4\n0 1\n1 2"):
            self.dft.write_text(invalid)
            with self.assertRaises(ValueError):
                self.preview()

    def test_no_markdown_reuse_and_manual_override(self):
        self.out.mkdir(parents=True)
        (self.out / "projection_suggestion.md").write_text("Fermi_energy = 999\nnum_wann = 70\n")
        self.ctx.task = "band"
        with self.assertRaisesRegex(ValueError, "projection_suggestion.json"):
            self.preview()
        self.ctx.cfg["num_band"] = "2"
        self.assertEqual(self.preview()["num_wann"], [2])
        for n in ("0", "1.5", "3"):
            self.ctx.cfg["num_band"] = n
            with self.assertRaises(ValueError):
                self.preview()

    def test_report_chain_and_changed_inputs(self):
        result = self.generate()
        self.assertEqual(result.summary_rows[0]["integral_weight"], 6.0)
        projection = json.loads((self.out / "projection_suggestion.json").read_text(encoding="utf8"))
        band = json.loads((self.out / "band_suggestion.json").read_text(encoding="utf8"))
        self.assertEqual(projection["input_fingerprint"], band["settings"]["projection_input_fingerprint"])
        self.assertEqual(band["windows"][0]["num_wann"], 1)
        self.ctx.task = "band"
        self.assertEqual(self.preview()["num_wann"], [1, 1])
        self.ctx.cfg["projection_threshold_1"] = "0.8"
        with self.assertRaisesRegex(ValueError, "不可复用"):
            self.preview()
        self.ctx.cfg.clear()
        self.pdos.write_text(self.pdos.read_text().replace("0 2 2", "0 3 3"))
        with self.assertRaisesRegex(ValueError, "不可复用"):
            self.preview()
        self.ctx.cfg["num_band"] = "2"
        self.assertEqual(self.preview()["num_wann"], [2])

    def test_reject_tampering_and_cross_backend(self):
        self.generate()
        path = self.out / "projection_suggestion.json"
        data = json.loads(path.read_text(encoding="utf8"))
        self.ctx.task = "band"
        self.ctx.backend = "EPW"
        with self.assertRaisesRegex(ValueError, "不可复用"):
            self.preview()
        self.ctx.backend = "QE"
        data["recommendations"][0]["num_wann"] = 100
        path.write_text(json.dumps(data), encoding="utf8")
        with self.assertRaisesRegex(ValueError, "校验和"):
            self.preview()
