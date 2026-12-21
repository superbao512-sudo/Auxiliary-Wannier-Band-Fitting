"""Read-only preflight, integrity checks and legacy numerical regression."""
import contextlib
import io
import json
from pathlib import Path
from types import SimpleNamespace
import tempfile
import unittest

import numpy as np

from src import __version__, fit_quality as fit, workspace


class FitQualityTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        old = {name: getattr(workspace, name) for name in ("USER_WORK", "INPUT_DAT", "INPUTS_FILE", "OUTPUTS_FILE")}
        self.addCleanup(lambda: [setattr(workspace, name, value) for name, value in old.items()])
        self.work = Path(self.tmp.name)
        self.directory = self.work / "inputs-file" / "QE"
        self.directory.mkdir(parents=True)
        self.dft = self.directory / "band.dat.gnu"
        self.wan = self.directory / "MgB2_band.dat"
        self.scf = self.directory / "scf.out"
        self.dft.write_text("0 -1\n0.5 0\n1 1\n", encoding="utf-8")
        self.wan.write_text("0 -1\n1 0\n2 1\n", encoding="utf-8")
        self.scf.write_text("the Fermi energy is 0.0000 ev\n", encoding="utf-8")
        self.args = SimpleNamespace(backend="QE", dft_band=None, wannier_band=None)
        self.configure()

    def configure(self, extra=""):
        path = self.work / "input.dat"
        path.write_text("plot_format_pdf = false\nplot_format_png = false\n" + extra, encoding="utf-8")
        workspace.configure(self.work)

    def run_fit(self):
        return fit.run_fit_quality(self.args.backend, fit.load_config(), self.args.dft_band, self.args.wannier_band)

    def test_preview_read_only_and_unverified_alignment(self):
        before = set(self.work.rglob("*"))
        data = fit.validate_fit_inputs(self.args)
        self.assertEqual(before, set(self.work.rglob("*")))
        self.assertEqual(json.loads(json.dumps(data))["align_factor"], 0.5)
        self.assertEqual(data["diagnostics"]["path_evidence"]["status"], "unverified")
        self.assertEqual(data["fermi_energy"], 0.0)  # real zero from a file is valid
        self.assertEqual(self.run_fit().validation_status, "review")

    def test_json_report(self):
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(fit.run_feature_three(self.args), 0)
        path = self.work / "outputs-file" / "QE" / "fit_quality.json"
        data = json.loads(path.read_text(encoding="utf-8"))
        self.assertEqual(data["version"], __version__)
        self.assertEqual(data["quality"], "good")
        self.assertEqual(data["validation_status"], "review")
        self.assertEqual(len(data["sources"]["dft"]["sha256"]), 64)
        self.assertEqual(data["diagnostics"]["all_dft_crossing_bands"], [1])
        self.assertEqual(data["overall_rmse"], 0.0)

    def test_epw_isolation_and_no_historical_or_implicit_fermi(self):
        self.args.backend = "EPW"
        with self.assertRaises(FileNotFoundError):
            fit.validate_fit_inputs(self.args)
        epw = self.directory.parent / "EPW"
        epw.mkdir()
        for p in (self.dft, self.wan):
            (epw / p.name).write_bytes(p.read_bytes())
        old = self.work / "outputs-file" / "EPW"
        old.mkdir(parents=True)
        (old / "band_suggestion.md").write_text("Fermi energy: 3.99 eV", encoding="utf-8")
        self.configure("fermi_energy = 4\n")
        with self.assertRaisesRegex(FileNotFoundError, "scf.out"):
            self.run_fit()
        self.configure("fit_fermi_energy = 0\n")
        self.assertIn("manual", self.run_fit().fermi_source)

    def test_fermi_must_parse_and_manual_priority(self):
        self.scf.write_text("the Fermi energy is NaN ev\n", encoding="utf-8")
        with self.assertRaises(ValueError):
            self.run_fit()
        self.configure("fit_fermi_energy = 0.0D+00\n")
        self.assertEqual(self.run_fit().fermi_energy, 0.0)

    def test_ambiguous_and_literal_hash(self):
        name = "alt#1_band.dat"
        (self.directory / name).write_bytes(self.wan.read_bytes())
        with self.assertRaisesRegex(ValueError, "Wannier"):
            self.run_fit()
        self.configure(f"qe_fit_band = inputs-file/QE/{name}  # explicit\n")
        self.assertEqual(self.run_fit().wannier.path.name, name)
        self.args.wannier_band = str(self.dft)
        with self.assertRaises(ValueError):
            self.run_fit()

    def test_bad_grid_empty_ragged_nonfinite_or_malformed(self):
        cases = ["", "0 1\n", "0 1\n0 1\n", "0 -1\n1 1\n\n0 1\n",
                 "0 -1\n1 1\n\n0 -1\n1.1 1\n", "0 -1\n1 inf\n",
                 "0 -1\n1 1 2\n", "0 -1\nlost row\n1 1\n", "0 -1\n0 1\n1 1\n"]
        for text in cases:
            with self.subTest(data=text):
                self.wan.write_text(text, encoding="utf-8")
                with self.assertRaises(ValueError):
                    self.run_fit()

    def test_custom_source_names_relative_to_backend(self):
        self.dft.rename(self.directory / "trial.gnu")
        self.scf.rename(self.directory / "trial.out")
        self.configure("qe_band_gnu = trial.gnu\nqe_scf_out = trial.out\n")
        data = fit.validate_fit_inputs(self.args)
        self.assertEqual(Path(data["dft_path"]), self.directory / "trial.gnu")
        self.assertEqual(Path(data["fermi_source"]), self.directory / "trial.out")
        self.args.dft_band = "inputs-file/QE/trial.gnu"
        self.assertEqual(self.run_fit().quality, "good")

    def test_endpoint_mismatch(self):
        self.configure("align_x = 0.40\n")
        with self.assertRaises(ValueError):
            self.run_fit()

    def test_missing_near_fermi_samples_cannot_use_full_band(self):
        self.configure("fit_fermi_energy = 10\nnear_fermi_window = 0.1\n")
        with self.assertRaises(ValueError):
            self.run_fit()
        self.configure("metric_energy_min = 10\nmetric_energy_max = 12\n")
        with self.assertRaises(ValueError):
            self.run_fit()

    def test_matched_bands_do_not_cover_fermi_level(self):
        self.dft.write_text("0 -1 10\n0.5 0 11\n1 1 12\n", encoding="utf-8")
        self.wan.write_text("0 10\n1 11\n2 12\n", encoding="utf-8")
        with self.assertRaises(ValueError):
            self.run_fit()

    def test_coverage_separate_from_legacy_score(self):
        self.dft.write_text("0 -1 -2\n0.5 0 0\n1 1 2\n", encoding="utf-8")
        result = self.run_fit()
        self.assertEqual(result.quality, "good")
        self.assertEqual(result.validation_status, "fail")
        self.assertEqual(result.diagnostics["unmatched_dft_crossing_bands"], [2])

    def test_high_symmetry_node_evidence(self):
        raw = " high-symmetry point:  0 0 0  x coordinate    {}\n"
        (self.directory / "band.out").write_text("".join(raw.format(x) for x in (0, 0.5, 1)), encoding="utf-8")
        labels = self.directory / "MgB2_band.labelinfo.dat"
        labels.write_text("G 1 0\nM 2 1\nK 3 2\n", encoding="utf-8")
        self.assertEqual(self.run_fit().diagnostics["path_evidence"]["status"], "distances_only")
        labels.write_text("G 1 0\nM 2 1.5\nK 3 2\n", encoding="utf-8")
        with self.assertRaises(ValueError):
            self.run_fit()

    def test_reversed_vasp_band_grid(self):
        self.dft.write_text("# Band-Index 1\n0 -1\n1 1\n# Band-Index 2\n1 3\n0 2\n", encoding="utf-8")
        bands = fit.read_band_file(self.dft)
        np.testing.assert_array_equal(bands.bands, [[-1, 1], [2, 3]])

    def test_reference_example_scores(self):
        root = Path(__file__).resolve().parents[1] / "example" / "inputs-file"
        if not root.is_dir():
            self.skipTest("Bundled examples not included in this installation")
        # Values captured from the original AWBF code, with EPW explicitly
        # pointed at Mo3N2 and its legacy example EF (not a new SCF result).
        rows = [
            ("VASP", 5.9512, "bad", 1.857381507475347, 1.6030905603777377, 3.737381851936353, 2),
            ("QE", 8.6256, "good", 0.02400489073449694, 0.0030298753677148686, 0.009666296307349498, 0),
            ("EPW", 4.0, "good", 0.14301171711188437, 0.01158884295844491, 0.017636435980927345, 5),
        ]
        for backend, ef, quality, overall, near, maximum, crossings in rows:
            with self.subTest(backend=backend):
                self.args.backend = backend
                self.configure(f"input_root = {root}\nfit_fermi_energy = {ef}\nnear_fermi_window = 1\n")
                result = self.run_fit()
                self.assertEqual(result.quality, quality)
                self.assertEqual(result.dft_cross_count, crossings)
                self.assertAlmostEqual(result.overall_rmse, overall, places=11)
                self.assertAlmostEqual(result.near_rmse, near, places=11)
                self.assertAlmostEqual(result.near_max, maximum, places=11)


if __name__ == "__main__":
    unittest.main()
