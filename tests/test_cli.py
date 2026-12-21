"""CLI, input provenance and common workspace checks. No external executables."""
import contextlib
import io
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import AWBF
from src import workspace as ws
from src.config import read_settings
from src.default_inputs import DEFAULT_INPUTS_DAT
from src.provenance import atomic_json


class CliTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.addCleanup(ws.configure)
        self.root = Path(tmp.name) / "case with space"
        self.config = self.root / "input.dat"

    def run_cli(self, *options):
        stdout, stderr = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(stdout), contextlib.redirect_stderr(stderr):
            rc = AWBF.main(list(map(str, options)))
        self.stdout, self.stderr = stdout.getvalue(), stderr.getvalue()
        return rc

    def init(self):
        self.assertEqual(self.run_cli("--workdir", self.root, "--task", "init"), 0, self.stderr)

    def test_init_template_and_idempotence(self):
        self.init()
        self.assertEqual(self.config.read_bytes(), DEFAULT_INPUTS_DAT.encode("utf8"))
        self.assertEqual(ws.REFERENCE_INPUT_DAT.read_text(encoding="utf8"), DEFAULT_INPUTS_DAT)
        self.assertEqual(read_settings(self.config)["fermi_energy"], "auto")
        old = self.config.read_bytes().replace(b"fermi_energy = auto ", b"fermi_energy = 4 ")
        self.config.write_bytes(old)
        self.init()
        self.assertEqual(self.config.read_bytes(), old)
        self.assertIn("Kept", self.stdout)

    def test_missing_workspace_does_not_write(self):
        self.assertEqual(self.run_cli("--workdir", self.root, "--task", "band"), 1)
        self.assertFalse(self.root.exists())
        self.assertIn("init", self.stderr)

    def test_paths_and_literal_hash(self):
        self.root.mkdir()
        control = self.root / "job #1.dat"
        control.write_text("task=init\nbackend=EPW\ninput_root=raw data\noutput_root=plots\n"
                           "qe_pdos=x.pdos_atm#1(B)_wfc#1(s)  # atom 1\n", encoding="utf-8-sig")
        self.assertEqual(self.run_cli("-in", control), 0, self.stderr)
        self.assertTrue((self.root / "raw data/EPW").is_dir())
        self.assertTrue((self.root / "plots/QE").is_dir())
        self.assertEqual(read_settings(control)["qe_pdos"], "x.pdos_atm#1(B)_wfc#1(s)")
        self.assertFalse(self.config.exists())
        self.assertEqual(self.run_cli("--workdir", self.root, "-in", control.name,
                                      "--backend", "qe", "--task", "check", "--for-task", "fit_quality"), 1)
        info = json.loads((self.root / "plots/QE/input_check.json").read_text(encoding="utf8"))
        self.assertEqual(info["status"], "error")
        self.assertNotIn("Traceback", self.stderr)

    def test_bad_parameters(self):
        self.root.mkdir()
        for line in ("fermi_energy=nan", "fermi_interval=2 -2", "max_allowed_rmse=-1",
                     "num_band=1.5", "force_rule=rule7", "plot_dpi=inf", "align_x=0",
                     "projection_threshold_1=1.5", "backend=QE\nbackend=EPW", "not a parameter",
                     "near_fermi_window=0", "align_y=oops", "metric_energy_min=2\nmetric_energy_max=1"):
            with self.subTest(line=line):
                self.config.write_text(line, encoding="utf8")
                with self.assertRaises(ValueError):
                    read_settings(self.config)

    def test_input_output_alias_refused(self):
        self.root.mkdir()
        self.config.write_text("input_root=inputs\noutput_root=plots/../inputs\n", encoding="utf8")
        self.assertEqual(self.run_cli("-in", self.config), 1)
        self.assertIn("output_root", self.stderr)

    def test_skip_and_history(self):
        self.root.mkdir()
        self.config.write_text("task=fit_quality\nbackend=EPW\n[fit_check]\nenable=false\n", encoding="utf8")
        self.assertEqual(self.run_cli("-in", self.config), 0)
        log = self.root / "run_history.jsonl"
        rec = json.loads(log.read_text(encoding="utf8"))
        self.assertEqual((rec["status"], rec["backend"], rec["task"]), ("skipped", "EPW", "fit_quality"))
        self.assertFalse(rec["outputs"])
        self.assertEqual(len(rec["config_sha256"]), 64)
        self.assertEqual(self.run_cli("-in", self.config, "--task", "band", "--backend", "qe"), 1)
        item = json.loads(log.read_text(encoding="utf8").splitlines()[-1])
        self.assertEqual((item["status"], item["backend"]), ("error", "QE"))

    def test_check_does_not_borrow_qe_for_epw(self):
        self.init()
        d = self.root / "inputs-file/QE"
        (d / "scf.out").write_text("Fermi energy is 2.2 ev\n")
        (d / "band.dat.gnu").write_text("0 2\n1 3\n")
        (self.root / "inputs-file/EPW/A_band.dat").write_text("0 2\n1 3\n")
        rc = self.run_cli("--task", "check", "--for-task", "fit_quality", "--workdir", self.root, "--backend", "EPW")
        self.assertEqual(rc, 1)
        out = self.root / "outputs-file/EPW"
        self.assertEqual(sorted(p.name for p in out.iterdir()), ["input_check.json"])
        self.assertIn("DFT", self.stderr)

    def test_atomic_record_keeps_previous_on_failure(self):
        self.root.mkdir()
        target = self.root / "test.json"
        atomic_json(target, {"a": 1})
        with self.assertRaises(ValueError):
            atomic_json(target, {"a": float("nan")})
        self.assertEqual(json.loads(target.read_text()), {"a": 1})
        self.assertEqual(len(list(self.root.iterdir())), 1)

    def test_menu_init_with_external_path(self):
        with patch("builtins.input", side_effect=["1", "5", "0"]):
            self.assertEqual(self.run_cli("--workdir", self.root, "--task", "menu"), 0)
        self.assertTrue(self.config.is_file())
