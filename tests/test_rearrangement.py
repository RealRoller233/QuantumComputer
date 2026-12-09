"""几何约束与失败分支验收；不需要 pytest。"""

import copy
import json
import math
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
from neutral_atom.layers.l3_rearrangement import plan_rearrangement


class RearrangementTests(unittest.TestCase):
    def setUp(self):
        self.config = json.loads((ROOT / "configs/machine/rearrangement_demo.json").read_text(encoding="utf-8"))

    def scenario(self, name):
        scene = copy.deepcopy(self.config)
        cases = scene.pop("cases")
        scene.update(cases[name])
        return scene

    def test_success_conserves_atoms_and_replay_matches_final_state(self):
        scene = self.scenario("success")
        original = copy.deepcopy(scene)
        result = plan_rearrangement(scene)
        self.assertTrue(result["success"])
        self.assertEqual(result["metrics"]["filled_target_count"], 4)
        self.assertEqual(result["metrics"]["move_count"], 3)
        self.assertAlmostEqual(result["metrics"]["total_distance_um"], 12 + math.sqrt(72))
        locations = {atom["atom_id"]: atom["site_id"] for atom in scene["atoms"]}
        coordinates = {site["site_id"]: site["position_um"] for site in scene["sites"]}
        for move in result["moves"]:
            self.assertEqual(locations[move["atom_id"]], move["from_site"])
            self.assertNotIn(move["to_site"], locations.values())
            start, end = move["start_um"], move["end_um"]
            # 独立采样轨迹，确认串行执行时没有穿过静止原子的避让区。
            for step in range(101):
                point = [a + (b - a) * step / 100 for a, b in zip(start, end)]
                for atom_id, site_id in locations.items():
                    if atom_id != move["atom_id"]:
                        self.assertGreaterEqual(math.dist(point, coordinates[site_id]), scene["min_separation_um"])
            locations[move["atom_id"]] = move["to_site"]
        self.assertEqual(locations, {atom["atom_id"]: atom["site_id"] for atom in result["occupancy_final"]})
        self.assertEqual(len(locations), len(set(locations.values())))
        self.assertEqual(scene, original, "规划函数不能改写调用者的输入")
        self.assertFalse(result["ready_for_physical_gate"])
        self.assertIsNone(result["metrics"]["loss_probability"])

    def test_insufficient_atoms_fails_without_moves(self):
        result = plan_rearrangement(self.scenario("insufficient_atoms"))
        self.assertFalse(result["success"])
        self.assertEqual(result["failure_reason"], "insufficient_atoms")
        self.assertEqual(result["moves"], [])
        self.assertEqual(result["occupancy_initial"], result["occupancy_final"])

    def test_empty_array_is_insufficient(self):
        scene = self.scenario("success")
        scene["atoms"] = []
        self.assertEqual(plan_rearrangement(scene)["failure_reason"], "insufficient_atoms")

    def test_already_filled_does_not_move_atoms(self):
        result = plan_rearrangement(self.scenario("already_filled"))
        self.assertTrue(result["success"])
        self.assertEqual(result["moves"], [])

    def test_blocker_is_not_ignored(self):
        result = plan_rearrangement(self.scenario("blocked"))
        self.assertFalse(result["success"])
        self.assertEqual(result["failure_reason"], "no_clear_straight_path")
        self.assertEqual(result["rejected_paths"][0]["blocking_atoms"], ["a1"])
        self.assertEqual(result["moves"], [])

    def test_nearby_atom_blocks_segment_without_being_on_it(self):
        scene = {
            "coordinate_unit": "um", "min_separation_um": 1.5,
            "sites": [{"site_id": "s", "position_um": [0, 0]},
                      {"site_id": "t", "position_um": [12, 0]},
                      {"site_id": "b", "position_um": [6, 1]}],
            "target_sites": ["b", "t"],
            "atoms": [{"atom_id": "moving", "site_id": "s"},
                      {"atom_id": "blocker", "site_id": "b"}],
        }
        self.assertEqual(plan_rearrangement(scene)["failure_reason"], "no_clear_straight_path")

    def test_exactly_enough_atoms_can_fill_targets(self):
        scene = self.scenario("success")
        scene["atoms"] = [atom for atom in scene["atoms"] if atom["atom_id"] not in ("a0", "a5")]
        result = plan_rearrangement(scene)
        self.assertTrue(result["success"])
        self.assertEqual(result["metrics"]["atom_count_final"], 4)

    def test_bad_inputs_are_rejected(self):
        bad_scenes = []
        scene = self.scenario("success")
        scene["atoms"].append(dict(scene["atoms"][0]))
        bad_scenes.append(scene)
        scene = self.scenario("success")
        scene["atoms"].append({"atom_id": "new", "site_id": "s00"})
        bad_scenes.append(scene)
        scene = self.scenario("success")
        scene["target_sites"].append("missing")
        bad_scenes.append(scene)
        scene = self.scenario("success")
        scene["coordinate_unit"] = "m"
        bad_scenes.append(scene)
        scene = self.scenario("success")
        scene["sites"][0]["position_um"][0] = float("nan")
        bad_scenes.append(scene)
        for scene in bad_scenes:
            with self.subTest(scene=scene), self.assertRaises(ValueError):
                plan_rearrangement(scene)

    def test_initial_separation_violation_is_a_failure(self):
        scene = self.scenario("already_filled")
        scene["min_separation_um"] = 7
        result = plan_rearrangement(scene)
        self.assertFalse(result["success"])
        self.assertEqual(result["failure_reason"], "initial_separation_violation")


if __name__ == "__main__":
    unittest.main()
