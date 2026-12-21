"""Regression checks for the optional refinement gate using synthetic files."""
import contextlib
import io
import json
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

import AWBF
from src import fit_quality, scan, workspace
from src.provenance import digest


WIN = """num_bands = 3
num_wann = 1
mp_grid = 1 1 1
dis_win_min = -0.5
dis_win_max = 2.5
dis_froz_min = -0.25
dis_froz_max = 0.25
bands_plot = true
begin projections
X:s
end projections
begin kpoints
0 0 0
end kpoints
begin kpoint_path
G 0 0 0 X 0.5 0 0
end kpoint_path
"""


class RefineTests(unittest.TestCase):
    def setUp(self):
        area = tempfile.TemporaryDirectory()
        self.addCleanup(area.cleanup)
        self.root = Path(area.name).resolve()
        globals_before = {name: getattr(workspace, name) for name in
                          ("USER_WORK", "INPUT_DAT", "INPUTS_FILE", "OUTPUTS_FILE")}
        saved = patch.multiple(workspace, **globals_before)
        saved.start()
        self.addCleanup(saved.stop)
        (self.root / "input.dat").write_text("backend = QE\n", encoding="ascii")
        workspace.configure(str(self.root))
        (self.root / "band.dat.gnu").write_text("0 0\n1 0\n", encoding="ascii")
        (self.root / "seed.win").write_text(WIN, encoding="ascii")
        (self.root / "seed.eig").write_text("1 1 0\n2 1 2\n3 1 3\n", encoding="ascii")
        (self.root / "seed.amn").write_text("synthetic\n3 1 1\n", encoding="ascii")
        (self.root / "seed.mmn").write_text("synthetic\n3 1 1\n", encoding="ascii")
        spec = self.root / "coarse.json"
        spec.write_text(json.dumps({"seed": "seed", "dft_band": "band.dat.gnu",
                                     "offsets_ev": [{"dis_froz_max": 0.5}, {"dis_win_max": 0.5}]}),
                        encoding="ascii")
        self.coarse = self.root / "coarse"
        self.plan = scan.prepare(self.coarse, spec, "QE")
        self.complete_run("c000")
        scan.rank(self.coarse, self.plan, "QE")
        self.ranking = digest(self.coarse / "ranking.json")

    def complete_run(self, case_id):
        chosen = self.coarse / case_id
        run = chosen / "run"
        run.mkdir()
        (run / "seed.win").write_bytes((chosen / "seed.win").read_bytes())
        (run / "seed.wout").write_text(scan.COMPLETE[0] + "\n" + scan.COMPLETE[1], encoding="ascii")
        (run / "seed_band.dat").write_text("0 0\n1 0\n", encoding="ascii")
        (run / "execution.json").write_text('{"exit_code": 0}', encoding="ascii")

    def call_refine(self, config, alternative=False):
        spec = self.root / "refine-spec.json"
        spec.write_text(json.dumps(config), encoding="ascii")
        output = self.root / "refined"
        result = SimpleNamespace(fermi_energy=0, near_fermi_window=1,
                                 matched_dft=np.array([[0.0, 0.2, 2.0]]),
                                 errors=np.array([[0.03, 0.04, 0.8]]),
                                 quality="warning", validation_status="review",
                                 crossing_consistent=True, near_rmse=0.0354,
                                 near_max=0.04, overall_rmse=0.46)
        def synthetic_fit(backend, settings, dft, band):
            if not alternative:
                return result
            if Path(band).parents[1].name == "c001":
                errors = [0.03, 0.03, 0.8]
            else:
                errors = [0.0, 0.04, 0.8]
            return SimpleNamespace(**{**vars(result), "errors": np.array([errors]),
                                      "near_rmse": float(np.sqrt(np.mean(np.square(errors[:2])))),
                                      "near_max": max(errors[:2])})

        with patch.object(fit_quality, "run_fit_quality", side_effect=synthetic_fit), contextlib.redirect_stdout(io.StringIO()):
            rc = AWBF.main(["--workdir", str(self.root), "--task", "scan", "--scan-action", "refine",
                            "--scan-dir", str(self.coarse), "--refine-dir", str(output),
                            "--scan-spec", str(spec)])
        self.assertEqual(digest(self.coarse / "ranking.json"), self.ranking)
        decision = json.loads((output / "refinement.json").read_text(encoding="utf-8"))
        return rc, output, decision

    def test_overlap_at_threshold_does_not_create_candidate_plan(self):
        rc, output, decision = self.call_refine({"min_overlap": 0.5})
        self.assertEqual(rc, 0)
        self.assertEqual(decision["status"], "overlap_met")
        self.assertEqual(decision["anchor"]["overlap"], 0.5)
        self.assertEqual(decision["anchor"]["near_sample_count"], 2)
        self.assertFalse(decision["anchor"]["localisation"])
        self.assertFalse((output / "prepare.json").exists())

    def test_refine_builds_smaller_grid_and_uses_existing_prepare(self):
        rc, output, decision = self.call_refine({"min_overlap": 0.95})
        self.assertEqual(rc, 0)
        self.assertEqual(decision["status"], "below_threshold")
        self.assertEqual(decision["step_ev"], {"dis_froz_max": 0.1, "dis_win_max": 0.1})
        fine = scan.prepare(output / "windows", output / "prepare.json", "QE")
        self.assertEqual(len(fine["cases"]), 8)
        self.assertTrue(all(case["eligible"] for case in fine["cases"]))
        self.assertNotIn(self.plan["cases"][0]["windows_ev"], [case["windows_ev"] for case in fine["cases"]])

    def test_a_coarse_candidate_already_meeting_the_overlap_avoids_refinement(self):
        self.complete_run("c001")
        rc, output, decision = self.call_refine({"min_overlap": 0.95}, alternative=True)
        self.assertEqual(rc, 0)
        self.assertEqual(decision["status"], "overlap_met")
        self.assertEqual(decision["anchor"]["id"], "c001")
        self.assertFalse((output / "prepare.json").exists())

    def test_convergence_filter_is_optional(self):
        rc, output, decision = self.call_refine({"allow_unconverged": False})
        self.assertEqual(rc, 1)
        self.assertEqual(decision["status"], "no_usable_candidate")
        self.assertFalse((output / "prepare.json").exists())

