import hashlib
from pathlib import Path
import tempfile
import unittest

from neutral_atom.io import read, load
from neutral_atom.layers.l3_rearrangement.d_to_b import export
from neutral_atom.layers.l3_rearrangement.json_interface import create_input_json
from neutral_atom.layers.l5_circuit.d_candidate import bind_candidate
from neutral_atom.runner import execute


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results/week2"
A = RESULTS / "l2_preparation"
B = RESULTS / "l4_70s_candidate"


class Alignment(unittest.TestCase):
    def test_a_batch_geometry_and_provenance(self):
        for name, success in [("success", True), ("insufficient_atoms", False)]:
            path = A / "d_artifacts/representative" / (name + ".json")
            record = read(path)
            result = export(path)
            self.assertEqual(result["geometry_success"], success)
            self.assertEqual(result["source"]["input_sha256"], hashlib.sha256(path.read_bytes()).hexdigest())
            self.assertEqual(result["source"]["occupancy"], record["source_input"]["occupancy"])
            self.assertFalse(result["ready_for_physical_gate"])
            if success:
                self.assertEqual(result["gate"]["atom_ids"], record["selected_pair"]["atom_ids"])
            else:
                self.assertIsNone(result["gate"])

    def test_70s_requires_A_direct_point(self):
        template = create_input_json(A / "representative_inputs/baseline_sufficient")
        ref = load(ROOT / "results/week1/l4_gates/inputs/bundle.json")
        atom = template["preparation"]["rydberg"]
        atom["direct_blockade"][0]["v_over_omega"] = atom["gate_v_over_omega_ARC"]
        with self.assertRaisesRegex(ValueError, "A/B candidate"):
            bind_candidate(B, template, ref)

    def test_70s_duration_scope_and_snapshot_replay(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "candidate"
            report = execute(ROOT / "configs/week2/d_a5_70s.json", path, True)
            self.assertEqual(report["gate_mode"], "70S_nominal_control")
            self.assertEqual(report["thermal_counts"]["retained_pairs"], 482)
            self.assertIsNone(report["full_process_success_rate"])
            self.assertIsNone(read(path / "L4/thermal_gate.json")["metrics"])
            self.assertEqual(read(path / "L4/mapping.json")["source"], "nominal channel only")
            channel = read(path / "L4/gate_channel.json")
            self.assertEqual(channel["nominal"]["kraus_real"], read(B / "gate_channel.json")["nominal"]["kraus_real"])
            self.assertEqual(channel["nominal"]["kraus_imag"], read(B / "gate_channel.json")["nominal"]["kraus_imag"])
            for file, n in [("control_table.json", 1), ("grover_control_table.json", 2)]:
                gates = [e for e in read(path / file) if e["kind"] == "cz"]
                self.assertEqual(len(gates), n)
                self.assertEqual(gates[0]["event_id"], channel["event_ref"])
                for gate in gates:
                    self.assertEqual(gate["duration_s"], read(B / "fit.json")["pulse"]["total_duration_s"])
            self.assertEqual(export(path / "L3/transport.json"), read(path / "L3/bell_handoff.json"))
            self.assertEqual(execute(path / "inputs/bundle.json", Path(d) / "repeat", True), report)
