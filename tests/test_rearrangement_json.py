"""JSON producer → D → JSON-only consumer 的本地文件联调。"""

import copy
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
from neutral_atom.layers.l3_rearrangement.a_adapter import adapt_a_inputs, load_a_inputs
from neutral_atom.layers.l3_rearrangement.a_demo import run
from neutral_atom.layers.l3_rearrangement.json_interface import (
    create_input_json, load_input_json, read_output_json,
)

FIXTURE = ROOT / "examples/team_inputs/a-week1"
JSON_INPUT = ROOT / "examples/contracts/d_rearrangement_input_v1.json"


class RearrangementJsonTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp = tempfile.TemporaryDirectory()
        cls.report, cls.directory = run(None, cls.temp.name, input_json=JSON_INPUT)
        cls.output = read_output_json(cls.directory / "rearrangement.json")

    @classmethod
    def tearDownClass(cls):
        cls.temp.cleanup()

    def write(self, directory, name, data):
        path = Path(directory) / name
        path.write_text(json.dumps(data, ensure_ascii=False, allow_nan=False), encoding="utf-8")
        return path

    def test_json_input_matches_pinned_csv_adapter_without_changing_source(self):
        legacy = load_a_inputs(FIXTURE)
        candidate = load_input_json(JSON_INPUT)
        self.assertEqual(adapt_a_inputs(*legacy[:4]), adapt_a_inputs(*candidate[:4]))
        self.assertEqual(create_input_json(FIXTURE), json.loads(JSON_INPUT.read_text(encoding="utf-8")))

    def test_single_json_input_needs_no_csv_or_external_paths(self):
        with tempfile.TemporaryDirectory() as temp:
            path = self.write(temp, "upstream.json", json.loads(JSON_INPUT.read_text(encoding="utf-8")))
            with patch("neutral_atom.layers.l3_rearrangement.a_demo.load_a_inputs", side_effect=AssertionError("CSV used")):
                report, directory = run(None, temp, input_json=path)
            self.assertTrue(report["success"])
            self.assertEqual([p.name for p in (directory / "inputs").iterdir()], ["l3_input.json"])

    def test_output_contains_all_si_data_for_downstream(self):
        output = self.output
        self.assertEqual(output["coordinate_unit"], "m")
        self.assertEqual(len(output["occupancy_final"]), 20)
        self.assertEqual(len(output["moves"]), 4)
        self.assertEqual(len(output["atoms"]), 7)
        self.assertAlmostEqual(output["moves"][0]["start_xyz_m"][1], 9e-6)
        self.assertAlmostEqual(output["moves"][0]["end_xyz_m"][1], 28.2e-6)
        self.assertAlmostEqual(output["selected_pair"]["distance_m"], 3.6e-6)
        self.assertAlmostEqual(output["metrics"]["total_distance_m"], self.report["metrics"]["total_distance_um"] * 1e-6)
        self.assertEqual(output["warnings"], self.report["upstream"]["warnings"])
        self.assertEqual(output["upstream_status"], "passed_with_warnings")
        self.assertEqual(output["demo_input"], 1)

    def test_output_can_be_read_alone_without_solver_or_csv(self):
        with tempfile.TemporaryDirectory() as temp:
            path = self.write(temp, "rearrangement.json", self.output)
            with patch("neutral_atom.layers.l3_rearrangement.planner.plan_rearrangement", side_effect=AssertionError("recompute")):
                self.assertEqual(read_output_json(path), self.output)

    def test_snapshotted_json_replays_same_plan(self):
        with tempfile.TemporaryDirectory() as temp:
            report, _ = run(None, temp, input_json=self.directory / "inputs/l3_input.json")
            self.assertEqual(report["moves"], self.report["moves"])
            self.assertEqual(report["occupancy_final"], self.report["occupancy_final"])

    def test_failure_json_contains_no_usable_pair_or_partial_moves(self):
        with tempfile.TemporaryDirectory() as temp:
            _, directory = run(None, temp, input_json=JSON_INPUT, max_search_states=1)
            output = read_output_json(directory / "rearrangement.json")
            self.assertFalse(output["geometry_success"])
            self.assertEqual(output["failure_reason"], "search_limit_reached")
            self.assertEqual(output["moves"], [])
            self.assertIsNone(output["selected_pair"])

    def test_bad_input_version_unit_or_missing_payload_is_rejected(self):
        original = json.loads(JSON_INPUT.read_text(encoding="utf-8"))
        cases = []
        for key, value in [("schema_version", "future-v9"), ("coordinate_unit", "m"), ("occupancy", None)]:
            data = copy.deepcopy(original)
            data[key] = value
            cases.append(data)
        data = copy.deepcopy(original)
        data["occupancy"][0]["x_um"] = "-9"
        cases.append(data)
        data = copy.deepcopy(original)
        del data["upstream_report"]
        cases.append(data)
        with tempfile.TemporaryDirectory() as temp:
            for data in cases:
                with self.subTest(data=data), self.assertRaises(ValueError):
                    load_input_json(self.write(temp, "bad.json", data))

    def test_changed_output_units_positions_or_versions_are_rejected(self):
        cases = []
        for key, value in [("schema_version", "future-v9"), ("coordinate_unit", "um"), ("ready_for_physical_gate", True)]:
            data = copy.deepcopy(self.output)
            data[key] = value
            cases.append(data)
        data = copy.deepcopy(self.output)
        data["moves"][0]["end_xyz_m"][0] *= 1e6
        cases.append(data)
        data = copy.deepcopy(self.output)
        data["selected_pair"]["atom_ids"].reverse()
        cases.append(data)
        data = copy.deepcopy(self.output)
        data["atoms"][0]["velocity_m_s"] = [0, 0, 0]
        cases.append(data)
        with tempfile.TemporaryDirectory() as temp:
            for data in cases:
                with self.subTest(data=data), self.assertRaises(ValueError):
                    read_output_json(self.write(temp, "bad.json", data))


if __name__ == "__main__":
    unittest.main()
