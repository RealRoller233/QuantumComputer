"""A 的固定文件契约、完整回溯计划和 E 几何交接验收。"""

import copy
import csv
import json
import math
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
from neutral_atom.layers.l3_rearrangement.a_adapter import (
    INPUT_FILES, adapt_a_inputs, load_a_inputs, make_handoff, occupancy_records,
)
from neutral_atom.layers.l3_rearrangement.a_demo import run
from neutral_atom.layers.l3_rearrangement.planner import plan_rearrangement

FIXTURE = ROOT / "examples/team_inputs/a-week1"


class ARearrangementTests(unittest.TestCase):
    def setUp(self):
        self.records, self.machine, self.preparation, self.upstream, self.provenance = load_a_inputs(FIXTURE)
        self.scenario, self.metadata = adapt_a_inputs(self.records, self.machine, self.preparation, self.upstream)

    def solve(self, **options):
        return plan_rearrangement(self.scenario, strategy="greedy_then_backtracking", **options)

    def test_pinned_sample_and_gate_geometry(self):
        self.assertEqual(self.provenance["source_manifest"]["commit"], "a97e2b5c68e956b3bd6f88767fabedbf2dd90261")
        self.assertEqual(len(self.scenario["atoms"]), 7)
        self.assertEqual(len(self.scenario["sites"]), 20)
        self.assertEqual(self.scenario["sites"][16], {"site_id": "gate:r0c0", "position_um": [-1.8, 28.2]})
        self.assertEqual(self.scenario["sites"][19], {"site_id": "gate:r1c1", "position_um": [1.8, 31.8]})

    def test_greedy_fails_but_backtracking_fills_four_without_losing_atoms(self):
        greedy = plan_rearrangement(self.scenario)
        self.assertFalse(greedy["success"])
        self.assertEqual(greedy["metrics"]["filled_target_count"], 2)
        result = self.solve()
        self.assertTrue(result["success"])
        self.assertTrue(result["search"]["used_backtracking"])
        self.assertEqual(len(result["moves"]), 4)
        self.assertEqual(result["metrics"]["filled_target_count"], 4)
        self.assertEqual(result["metrics"]["atom_count_final"], 7)
        self.assertEqual({a["atom_id"] for a in result["occupancy_initial"]},
                         {a["atom_id"] for a in result["occupancy_final"]})

    def test_replay_checks_full_segment_clearance_and_final_occupancy(self):
        result = self.solve()
        sites = {site["site_id"]: site["position_um"] for site in self.scenario["sites"]}
        occupied = {atom["atom_id"]: atom["site_id"] for atom in result["occupancy_initial"]}
        distance_sum = 0
        for move in result["moves"]:
            self.assertEqual(move["from_site"], occupied[move["atom_id"]])
            self.assertNotIn(move["to_site"], occupied.values())
            x0, y0 = sites[move["from_site"]]
            x1, y1 = sites[move["to_site"]]
            length = math.hypot(x1 - x0, y1 - y0)
            distance_sum += length
            for other, site in occupied.items():
                if other == move["atom_id"]:
                    continue
                px, py = sites[site]
                projection = ((px - x0) * (x1 - x0) + (py - y0) * (y1 - y0)) / length
                if projection < 0:
                    separation = math.hypot(px - x0, py - y0)
                elif projection > length:
                    separation = math.hypot(px - x1, py - y1)
                else:
                    separation = abs((px - x0) * (y1 - y0) - (py - y0) * (x1 - x0)) / length
                self.assertGreaterEqual(separation + 1e-12, 1.5)
            occupied[move["atom_id"]] = move["to_site"]
        self.assertEqual(occupied, {atom["atom_id"]: atom["site_id"] for atom in result["occupancy_final"]})
        self.assertEqual(len(set(occupied.values())), 7)
        self.assertAlmostEqual(distance_sum, result["metrics"]["total_distance_um"])

    def test_limits_do_not_publish_partial_greedy_moves_or_gate_pair(self):
        result = self.solve(max_search_states=1)
        self.assertEqual(result["failure_reason"], "search_limit_reached")
        self.assertEqual(result["moves"], [])
        self.assertEqual(result["occupancy_final"], result["occupancy_initial"])
        self.assertIsNone(make_handoff(result, self.metadata)["selected_pair"])

    def test_exhausted_policy_is_not_claimed_to_be_a_universal_no_path(self):
        fixture = json.loads((ROOT / "configs/machine/rearrangement_demo.json").read_text(encoding="utf-8"))
        blocked = {key: value for key, value in fixture.items() if key != "cases"}
        blocked.update(fixture["cases"]["blocked"])
        result = plan_rearrangement(blocked, strategy="greedy_then_backtracking")
        self.assertEqual(result["failure_reason"], "no_clear_straight_plan")
        self.assertEqual(result["moves"], [])

    def test_insufficient_and_empty_arrays(self):
        for number in (0, 3):
            scene = copy.deepcopy(self.scenario)
            scene["atoms"] = scene["atoms"][:number]
            result = plan_rearrangement(scene, strategy="greedy_then_backtracking")
            self.assertEqual(result["failure_reason"], "insufficient_atoms")
            self.assertFalse(result["search"]["used_backtracking"])
            self.assertIsNone(make_handoff(result, self.metadata)["selected_pair"])

    def test_handoff_has_real_atom_ids_si_coordinates_and_unknown_dynamics(self):
        result = self.solve()
        handoff = make_handoff(result, self.metadata)
        pair = handoff["selected_pair"]
        self.assertEqual([a["site_id"] for a in pair["atoms"]], ["gate:r0c0", "gate:r0c1"])
        self.assertAlmostEqual(pair["distance_m"], 3.6e-6)
        self.assertAlmostEqual(pair["atoms"][0]["xyz_m"][1], 28.2e-6)
        self.assertTrue(set(pair["atom_ids"]) <= {atom["atom_id"] for atom in self.scenario["atoms"]})
        self.assertEqual(len(handoff["atoms"]), 7)
        self.assertFalse(handoff["ready_for_physical_gate"])
        self.assertFalse(handoff["e_arrival_schema_compatible"])
        for atom in handoff["atoms"]:
            self.assertIsNone(atom["velocity_m_s"])
            self.assertIsNone(atom["residual_phase_rad"])
        self.assertEqual(handoff["demo_input"], 1)
        self.assertEqual(handoff["upstream_validation"], "physical_validation_pending")
        self.assertEqual(handoff["warnings"], self.upstream["warnings"])
        self.assertEqual(handoff["upstream_missing_sources"], self.preparation["missing_sources"])

    def test_final_csv_records_include_empty_sites_and_preserve_metadata(self):
        rows = occupancy_records(self.solve(), self.metadata)
        self.assertEqual(len(rows), 20)
        self.assertEqual(sum(row["occupied"] for row in rows), 7)
        self.assertEqual(sum(row["occupied"] for row in rows if row["zone"] == "gate"), 4)
        self.assertTrue(all(not row["atom_id"] for row in rows if not row["occupied"]))
        self.assertTrue(all(row["demo_input"] == 1 for row in rows))

    def test_repeated_planning_is_deterministic_and_does_not_edit_input(self):
        before = copy.deepcopy(self.scenario)
        self.assertEqual(self.solve(), self.solve())
        self.assertEqual(before, self.scenario)

    def test_bad_csv_data_is_rejected(self):
        cases = []
        for field, value in [("occupied", "2"), ("demo_input", "yes"), ("x_um", "nan"),
                             ("z_um", "1"), ("zone", "gate"), ("atom_id", "ghost")]:
            records = copy.deepcopy(self.records)
            records[0][field] = value
            cases.append(records)
        records = copy.deepcopy(self.records)
        records[4]["atom_id"] = records[1]["atom_id"]
        cases.append(records)
        records = copy.deepcopy(self.records)
        records[0]["site_id"] = records[1]["site_id"]
        cases.append(records)
        records = copy.deepcopy(self.records)
        del records[0]["zone"]
        cases.append(records)
        for records in cases:
            with self.subTest(records=records), self.assertRaises(ValueError):
                adapt_a_inputs(records, self.machine, self.preparation, self.upstream)

    def test_mismatched_summary_and_bad_gate_geometry_are_rejected(self):
        preparation = copy.deepcopy(self.preparation)
        preparation["loading"]["n_atoms"] = 6
        with self.assertRaises(ValueError):
            adapt_a_inputs(self.records, self.machine, preparation, self.upstream)
        machine = copy.deepcopy(self.machine)
        machine["zones"][1]["spacing_um"] = -3.6
        with self.assertRaises(ValueError):
            adapt_a_inputs(self.records, machine, self.preparation, self.upstream)

    def test_modified_snapshot_fails_hash_check(self):
        with tempfile.TemporaryDirectory() as temp:
            directory = Path(temp) / "input"
            shutil.copytree(FIXTURE, directory)
            with (directory / "machine.json").open("a", encoding="utf-8") as handle:
                handle.write(" ")
            with self.assertRaisesRegex(ValueError, "哈希"):
                load_a_inputs(directory)

    def test_custom_input_does_not_claim_pinned_source(self):
        with tempfile.TemporaryDirectory() as temp:
            directory = Path(temp)
            for name in INPUT_FILES:
                shutil.copyfile(FIXTURE / name, directory / name)
            self.assertIsNone(load_a_inputs(directory)[-1]["source_manifest"])

    def test_end_to_end_exports_replayable_inputs_and_saved_results(self):
        with tempfile.TemporaryDirectory() as temp:
            report, directory = run(FIXTURE, temp)
            self.assertTrue(report["success"])
            self.assertEqual(report["upstream"]["upstream_status"], "passed_with_warnings")
            saved = json.loads((directory / "report.json").read_text(encoding="utf-8"))
            self.assertEqual(saved, report)
            self.assertTrue((directory / "rearrangement.png").exists())
            with (directory / "occupancy_final.csv").open(encoding="utf-8", newline="") as handle:
                rows = list(csv.DictReader(handle))
            self.assertEqual(len(rows), 20)
            reloaded = load_a_inputs(directory / "inputs")
            self.assertEqual(reloaded[0], self.records)
            handoff = json.loads((directory / "e_handoff_candidate.json").read_text(encoding="utf-8"))
            self.assertEqual(handoff["selected_pair"], report["selected_pair"])


if __name__ == "__main__":
    unittest.main()
