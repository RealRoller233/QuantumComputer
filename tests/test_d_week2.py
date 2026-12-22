import csv
import math
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))

from neutral_atom.layers.l5_circuit.d_measure import measure
from neutral_atom.layers.l5_circuit.bell import CZ
from neutral_atom.layers.l5_circuit.d_bell_run import control_table
from neutral_atom.layers.l5_circuit.grover import ideal_report, run_grover


def reference_schedule():
    events = [("load", ["r0", "r1"], 0.12), ("move", ["r0", "r1"], 0.0001),
              ("h", ["r0"], 1e-7), ("h", ["r1"], 1e-7),
              ("cz", ["r0", "r1"], 4.4e-7), ("h", ["r1"], 1e-7),
              ("readout", ["r0", "r1"], 0.0001)]
    return dict(gate={"atom_ids": ["r0", "r1"]}, control=[
        dict(event_id=f"ref-{i}", kind=kind, atom_ids=ids, duration_s=duration, start_s=0.)
        for i, (kind, ids, duration) in enumerate(events)])


class TestWeekTwo(unittest.TestCase):
    def test_grover_marked_phase_and_injected_gate_events(self):
        seen = []

        def gate(event, state):
            seen.append(event)
            return CZ @ state

        stages = run_grover(gate)
        self.assertEqual(seen, ["oracle", "diffusion"])
        np.testing.assert_allclose(stages["uniform"], [0.5, 0.5, 0.5, 0.5])
        np.testing.assert_allclose(stages["oracle"], [0.5, 0.5, 0.5, -0.5])
        np.testing.assert_allclose(stages["diffusion"], [0, 0, 0, 1], atol=1e-13)
        self.assertGreaterEqual(ideal_report()["marked_probability"], 0.999)

    def test_controls_use_physical_sample_time_and_ordered_d_pair(self):
        source_ids = ["a", "b", "c", "d"]
        handoff = {"sample_time_s": 0.000255, "atom_ids": ["c", "a"], "schedule": [
            dict(event_id="D-local-move-000", move_index=0, atom_id="c", start_s=0.,
                 duration_s=0.000205, start_xyz_m=[0, 0, 0], end_xyz_m=[0, 4e-6, 0]),
            dict(event_id="D-local-gate-hold", kind="hold", start_s=0.000205, duration_s=0.00005)]}
        schedule = control_table(reference_schedule(), source_ids, handoff)
        self.assertEqual([e["kind"] for e in schedule], ["load", "move", "hold", "h", "h", "cz", "h", "readout"])
        self.assertEqual(schedule[0]["atom_ids"], source_ids)
        self.assertEqual(schedule[1]["atom_ids"], ["c"])
        self.assertEqual(schedule[4]["atom_ids"], ["a"])
        self.assertEqual(schedule[5]["atom_ids"], ["c", "a"])
        self.assertTrue(math.isclose(schedule[5]["start_s"], 0.120255, abs_tol=1e-12))
        for a, b in zip(schedule, schedule[1:]):
            self.assertLessEqual(a["start_s"] + a["duration_s"], b["start_s"] + 1e-12)

    def test_attempts_account_for_initial_binding_and_transport_loss(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            data = {"bell": {"load_per_atom": 1., "readout_survival_per_atom": 1.,
                             "readout_flip_per_atom": 0.}, "gate": {"atom_ids": ["a", "b"]},
                    "arrival": {"success": True}, "precision": {"shots": 60, "seed": 42}}
            handoff = {"sample_time_s": 0.00005, "atom_ids": ["a", "b"], "schedule": []}
            schedule = control_table(reference_schedule(), ["a", "b", "c"], handoff)
            masks = dict(initially_bound=np.array([[True, False], [True, True], [True, True]]),
                         retained=np.array([[False, False], [True, False], [True, True]]))
            report = measure(root, data, schedule, None, np.array([CZ]), masks, source_atom_ids=["a", "b", "c"])
            counts = report["terminal_counts"]
            self.assertGreater(counts["transport_initially_unbound"], 0)
            self.assertGreater(counts["transport_loss"], 0)
            self.assertEqual(sum(counts.values()), 60)
            self.assertEqual(report["conditional_success"]["rate"], 1.)
            self.assertLess(report["full_success"]["rate"], 1.)
            with (root / "L5" / "attempts.csv").open(newline="") as stream:
                rows = list(csv.DictReader(stream))
            self.assertTrue(all(row["cz_executed"] == str(int(row["thermal_pair_draw"] == "2")) for row in rows))

            masks["retained"][:] = False
            failed = measure(root, data, schedule, None, np.empty((0, 4, 4)), masks, source_atom_ids=["a", "b", "c"])
            self.assertIsNone(failed["conditional_success"])
            self.assertEqual(failed["full_success"]["rate"], 0.)

            data["gate"]["atom_ids"] = []
            data["arrival"]["success"] = False
            geometry_failed = measure(root, data, schedule[:1], None, source_atom_ids=["a"])
            self.assertEqual(geometry_failed["terminal_counts"]["rearrangement_failed"], 60)
            self.assertIsNone(geometry_failed["conditional_success"])

    def test_measure_camera_without_transport_draws(self):
        class StubCamera:
            retention = [[1., 1.], [1., 1.]]

            def __init__(self):
                self.report = {}
                self.saved = False

            def observe(self, _attempt, state):
                return state

            def save(self, _out):
                self.saved = True

        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            data = {"bell": {"load_per_atom": 1., "transport_survival_per_atom": 1.,
                             "readout_survival_per_atom": 1., "readout_flip_per_atom": 0.},
                    "gate": {"atom_ids": ["a", "b"]},
                    "arrival": {"success": True}, "precision": {"shots": 20, "seed": 7}}
            handoff = {"sample_time_s": 0.00005, "atom_ids": ["a", "b"], "schedule": []}
            schedule = control_table(reference_schedule(), ["a", "b"], handoff)
            cam = StubCamera()
            report = measure(root, data, schedule, 0., None, None, source_atom_ids=["a", "b"], camera=cam)
            self.assertTrue(cam.saved)
            self.assertEqual(report["terminal_counts"]["correct_parity"], 20)
            self.assertEqual(report["conditional_success"]["rate"], 1.)


if __name__ == "__main__":
    unittest.main()
