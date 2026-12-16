import csv
import tempfile
import unittest
from pathlib import Path

import numpy as np

from neutral_atom.io import read, check, write
from neutral_atom.layers.l5_circuit.d_bell_run import apply_preparation, check_selection
from neutral_atom.layers.l5_circuit.grover import channel_state, control_sequence, run_grover
from neutral_atom.layers.l5_circuit.week2_batch import aggregate, recover_trial
from neutral_atom.runner import execute

ROOT = Path(__file__).resolve().parents[1]
A = ROOT / "results/week2/l2_preparation/representative_inputs/baseline_sufficient"
CONFIG = ROOT / "configs/week2"


class Integration(unittest.TestCase):
    def test_disagreeing_A_selection_stops_pipeline(self):
        data = dict(machine=read(A / "machine.json"), preparation=read(A / "preparation.json"))
        check_selection(data)
        data["machine"]["tweezer"]["depth_mK"] = 1.25
        with self.assertRaisesRegex(ValueError, "inconsistent A"):
            check_selection(data)

    def test_derived_units_follow_A_and_reject_missing_data(self):
        transport = read(ROOT / "configs/knobs/d_transport.json")
        prep = read(A / "preparation.json")
        prep["cooling"]["temperature_final_uK"] = 73
        prep["tweezer"].update(depth_mK=1.5, waist_um=1.25)
        apply_preparation(transport, prep)
        for key, value in [("temperature_k", 73e-6), ("trap_depth_k", .0015), ("waist_m", 1.25e-6)]:
            self.assertEqual(transport["physical_parameters"][key], value)
        prep["tweezer"]["depth_mK"] = None
        with self.assertRaises(ValueError):
            apply_preparation(transport, prep)

    def test_frozen_two_cz_weights_before_normalization(self):
        ids = ["a0", "a1"]
        events = control_sequence(read(ROOT / "results/week1/l4_gates/inputs/control.json"))
        self.assertEqual(sum(e["kind"] == "cz" for e in events), 2)
        cz = np.diag([1., 1., 1., -1.])
        _, ideal = channel_state(cz, events, ids)
        self.assertAlmostEqual(ideal["probabilities"][3], 1.)
        gates = [cz, np.eye(4)*.5]
        states = np.stack([run_grover(lambda _, x: gate @ x)["diffusion"] for gate in gates])
        rho, info = channel_state(gates, events, ids)
        np.testing.assert_allclose(rho*info["logical_survival"], states.T @ states.conj()/2, atol=1e-12)
        self.assertAlmostEqual(info["logical_survival"], (1 + .5**4)/2)

    def test_batch_reconstruction_and_denominators(self):
        with (ROOT / "examples/contracts/a_week2_p04_first64.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual(len(rows), 64)
        self.assertEqual(recover_trial(A, rows[8])["preparation"]["loading"]["n_atoms"], 3)
        with self.assertRaises(ValueError):
            recover_trial(A, dict(rows[0], occupancy_sha256="bad"))
        def item(n):
            return dict(bell=dict(successes=n, valid=n, attempts=10, terminals={"ok": n}))
        summary = aggregate([item(0), item(8)], "bell")
        self.assertEqual(summary["conditional_success"]["rate"], 1.)
        self.assertEqual(summary["full_success"]["rate"], .4)
        self.assertIsNone(aggregate([item(0)], "bell")["conditional_success"])

    def test_no_gate_on_insufficient_layout(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d) / "failed"
            report = execute(CONFIG / "d_a3.json", root, True)
            self.assertEqual(report["failure_reason"], "insufficient_atoms")
            self.assertFalse((root / "L4").exists())
            self.assertIsNone(report["comparison"])
            self.assertFalse(read(root / "L3/gate_arrival.json")["success"])
            for name in ("bell", "grover"):
                self.assertIsNone(report[name]["conditional_success"])
                self.assertIsNone(report[name]["full_success"])
                self.assertEqual(report[name]["given_layout_success"]["successes"], 0)

    def test_end_to_end_handoffs(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d) / "success"
            report = execute(CONFIG / "d_a5.json", root, True)
            e = read(root / "L2/e_preparation.json")
            self.assertEqual(e["atoms"], read(A / "e_preparation.json")["atoms"])
            arrival = read(root / "L3/gate_arrival.json")
            check("arrival", arrival)
            self.assertTrue(all(a["residual_phase_rad"] is None for a in arrival["atoms"]))
            self.assertEqual(report["bell"]["terminal_counts"]["load_failed"], 0)
            self.assertEqual(report["grover"]["terminal_counts"]["marked"], report["grover"]["observed_z"]["11"])
            self.assertIsNone(report["full_process_success_rate"])
            self.assertEqual(report["comparison"]["distance"], 3)
            mapping = read(root / "L4/mapping.json")
            self.assertTrue(mapping["validated"] and mapping["conditional_on_no_leakage"])
            self.assertEqual(len(mapping["cx_pauli_channel_2"]), 15)
            self.assertIn("PAULI_CHANNEL_2", (root / "L5/memory_x.stim").read_text())
            config = root / "inputs/bundle.json"
            opts = read(config)
            opts["d_bell"]["loading_mode"] = "fixture"
            write(config, opts)
            with self.assertRaisesRegex(ValueError, "already include loading"):
                execute(config, Path(d) / "double", True)
