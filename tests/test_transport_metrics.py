"""有效搬运模型的解析极限、连续时序、统计分母、优化与 JSON 检查。"""

import copy
import json
import math
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"code"))
from neutral_atom.layers.l3_rearrangement.a_adapter import read_json
from neutral_atom.layers.l3_rearrangement.benchmark import geometry_benchmark, scan_transport
from neutral_atom.layers.l3_rearrangement.device_comparison import run as compare_devices, slm_result
from neutral_atom.layers.l3_rearrangement.json_interface import load_input_json, read_output_json
from neutral_atom.layers.l3_rearrangement.a_adapter import adapt_a_inputs
from neutral_atom.layers.l3_rearrangement.transport import (
    KB, energy_above_bottom, evaluate_transport, force_acceleration, interval, validate_config, validate_transport_result,
)


class TransportTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.geometry = read_output_json(ROOT/"examples/contracts/d_rearrangement_success_v1.json")
        cls.config = read_json(ROOT/"configs/knobs/d_transport.json")
        cls.config["precision"].update(samples=16, steps_per_period=40)
        cls.config["schedule"].update(move_duration_s=1e-4, gate_hold_s=2e-5)
        cls.result = evaluate_transport(cls.geometry, cls.config)

    def stationary_geometry(self):
        geometry = copy.deepcopy(self.geometry)
        geometry["occupancy_initial"] = copy.deepcopy(geometry["occupancy_final"])
        geometry["moves"] = []
        geometry["metrics"]["total_distance_m"] = 0.
        return geometry

    def test_force_agrees_with_finite_difference_potential(self):
        physical = self.config["physical_parameters"]
        position = np.array([.2e-6, -.1e-6])
        gradient = []
        h = 1e-11
        for axis in range(2):
            delta = np.zeros(2)
            delta[axis] = h
            high = energy_above_bottom(position+delta, np.zeros(2), np.zeros(2), physical)
            low = energy_above_bottom(position-delta, np.zeros(2), np.zeros(2), physical)
            gradient.append((high-low)/(2*h))
        np.testing.assert_allclose(force_acceleration(position, np.zeros(2), physical), -np.array(gradient)/physical["mass_kg"], rtol=1e-8)

    def test_stationary_zero_temperature_stays_at_rest_without_losses(self):
        config = copy.deepcopy(self.config)
        config["physical_parameters"]["temperature_k"] = 0.
        result = evaluate_transport(self.stationary_geometry(), config)
        self.assertEqual(result["metrics"]["model_target_transport_loss_probability"], 0.)
        self.assertEqual(result["metrics"]["target_cold_offset_max_m"], 0.)
        self.assertEqual(result["metrics"]["target_cold_speed_max_m_s"], 0.)
        self.assertTrue(all(a["residual_phase_rad"] is None for a in result["atoms"]))

    def test_low_temperature_stationary_motion_matches_harmonic_analytic_limit(self):
        config = copy.deepcopy(self.config)
        config["physical_parameters"]["temperature_k"] = 1e-10
        config["precision"]["steps_per_period"] = 160
        config["schedule"]["gate_hold_s"] = 3e-6
        result = evaluate_transport(self.stationary_geometry(), config)
        p = config["physical_parameters"]
        omega = math.sqrt(4*KB*p["trap_depth_k"]/(p["mass_kg"]*p["waist_m"]**2))
        rng = np.random.default_rng(config["precision"]["seed"])
        sigma_v = math.sqrt(KB*p["temperature_k"]/p["mass_kg"])
        shape = (config["precision"]["samples"], len(result["atoms"]), 2)
        x0 = rng.normal(size=shape)*sigma_v/omega
        v0 = rng.normal(size=shape)*sigma_v
        time = config["schedule"]["gate_hold_s"]
        expected_x = x0*math.cos(omega*time)+v0/omega*math.sin(omega*time)
        centers = np.array([a["trap_center_xyz_m"][:2] for a in result["atoms"]])
        np.testing.assert_allclose(np.array(result["thermal_samples"]["gate_xy_m"])-centers, expected_x, atol=1e-13, rtol=0)
        e0 = energy_above_bottom(x0, v0, np.zeros(2), p)/KB
        np.testing.assert_allclose(result["thermal_samples"]["gate_energy_k"], e0, rtol=.002, atol=1e-15)

    def test_common_gate_time_includes_waiting_of_earlier_atoms(self):
        result = self.result
        self.assertAlmostEqual(result["gate_start_s"], 4*1e-4+2e-5)
        by_id = {a["atom_id"]: a for a in result["atoms"]}
        first, last = self.geometry["moves"][0]["atom_id"], self.geometry["moves"][-1]["atom_id"]
        self.assertAlmostEqual(by_id[first]["wait_until_gate_s"], 3e-4+2e-5)
        self.assertAlmostEqual(by_id[last]["wait_until_gate_s"], 2e-5)
        self.assertGreater(by_id[first]["wait_until_gate_s"], by_id[last]["wait_until_gate_s"])
        self.assertTrue(all(a["residual_phase_rad"] is None for a in result["atoms"]))
        self.assertTrue(all(len(a["velocity_m_s"]) == 3 for a in result["atoms"]))

    def test_reference_timing_charges_each_segment_and_device_settling(self):
        geometry = copy.deepcopy(self.geometry)
        move = geometry["moves"][0]
        start = np.array(move["start_xyz_m"])
        end = np.array(move["end_xyz_m"])
        move["waypoints_xyz_m"] = [((start + end) / 2 + np.array([1e-6, 0., 0.])).tolist()]
        config = copy.deepcopy(self.config)
        config["schedule"].update(reference_distance_m=22e-6, settle_per_move_s=10e-6)
        result = evaluate_transport(geometry, config, include_trace=False)
        event = result["schedule"][0]
        points = [start, *move["waypoints_xyz_m"], end]
        expected = [config["schedule"]["move_duration_s"] * math.sqrt(math.dist(a, b) / 22e-6)
                    for a, b in zip(points, points[1:])]
        np.testing.assert_allclose(event["segment_durations_s"], expected)
        self.assertAlmostEqual(event["duration_s"], sum(expected) + 10e-6)
        self.assertAlmostEqual(result["schedule"][1]["start_s"], event["duration_s"])
        self.assertEqual(result["trace"], [])
        validate_transport_result(result)

    def test_slm_proxy_charges_frame_rounding_at_each_bend(self):
        moves = [{"start_um": [0, 0], "waypoints_um": [[.19, 0]], "end_um": [.19, .19], "distance_um": .38}]
        settings = {"reference_retention": .99, "reference_distance_um": 5., "refresh_hz": 60.,
                    "max_displacement_um_per_frame": .18}
        modeled = slm_result(moves, settings, 50e-6, 20)
        self.assertEqual(modeled["frame_count"], 4)
        self.assertAlmostEqual(modeled["duration_ms"], 1000 * (4/60 + 50e-6))
        self.assertAlmostEqual(modeled["retained"], 20 * .99**(.38/5))

    def test_device_benchmark_completes_all_success_and_keeps_blocked_case_separate(self):
        settings = read_json(ROOT/"configs/knobs/d_device_comparison.json")
        settings.update(trials=1, load_probability=1., thermal_samples=4, clearances_um=[1.5])
        result = compare_devices(ROOT/"examples/contracts/d_rearrangement_input_v1.json", settings, self.config)
        self.assertEqual(len(result["summary"]), 6)
        self.assertTrue(all(row["geometry_successes"] == 1 for row in result["summary"]))
        blocked = result["blocking_stress"]["conditions"]
        self.assertFalse(blocked["straight@1.5"]["success"])
        self.assertTrue(blocked["detour@1.5"]["success"])
        move, = blocked["detour@1.5"]["moves"]
        self.assertTrue(move["waypoints_um"])

    def test_gate_statistics_match_sample_masks_and_do_not_hide_initial_rejections(self):
        result = self.result
        samples = result["thermal_samples"]
        ids = samples["atom_order"]
        targets = [row["atom_id"] for row in self.geometry["occupancy_final"] if row["zone"] == "gate"]
        slots = [ids.index(i) for i in targets]
        initially = np.asarray(samples["initially_bound"])[:, slots].all(axis=1)
        retained = np.asarray(samples["retained"])[:, slots].all(axis=1)
        record = result["retention"]["targets"]
        self.assertEqual(record["initially_bound"], int(initially.sum()))
        self.assertEqual(record["retained"], int(retained.sum()))
        self.assertEqual(record["initially_bound"]+record["initially_unbound"], record["draws"])
        self.assertEqual(record["conditional_retention"], interval(int(retained.sum()), int(initially.sum())))
        self.assertIsNone(result["metrics"]["total_physical_loss_probability"])

    def test_wilson_endpoints_and_zero_denominator(self):
        self.assertEqual(interval(0, 0)["rate"], None)
        self.assertEqual(interval(0, 10)["wilson95"][0], 0.)
        self.assertEqual(interval(10, 10)["wilson95"][1], 1.)
        self.assertLess(interval(10, 10)["wilson95"][0], 1.)

    def test_invalid_parameters_and_work_limit_are_rejected(self):
        for key, value in [("samples", 0), ("seed", -1), ("steps_per_period", 2)]:
            config = copy.deepcopy(self.config)
            config["precision"][key] = value
            with self.assertRaises(ValueError):
                validate_config(config)
        config = copy.deepcopy(self.config)
        config["precision"]["max_steps"] = 1
        with self.assertRaises(ValueError):
            evaluate_transport(self.geometry, config)

    def test_failed_geometry_skips_physics(self):
        geometry = read_output_json(ROOT/"examples/contracts/d_rearrangement_failed_v1.json")
        result = evaluate_transport(geometry, self.config)
        self.assertEqual(result["status"], "skipped_geometry_failed")
        self.assertIsNone(result["metrics"])
        self.assertFalse(result["atoms"])
        validate_transport_result(result)

    def test_scan_uses_common_draws_and_does_not_invent_feasible_solution(self):
        config = copy.deepcopy(self.config)
        config["optimization"]["move_durations_s"] = [1e-4, 2e-4]
        config["optimization"]["constraints"]["minimum_target_retention_wilson_lower95"] = 1.
        scan = scan_transport(self.geometry, config)
        self.assertEqual(scan["status"], "no_feasible_grid_candidate")
        self.assertIsNone(scan["selected_move_duration_s"])
        self.assertEqual([c["result"]["retention"]["targets"]["initially_bound"] for c in scan["candidates"]],
                         [scan["candidates"][0]["result"]["retention"]["targets"]["initially_bound"]]*2)

    def test_benchmark_pairs_identical_inputs_and_counts_insufficient_trials(self):
        inputs = load_input_json(ROOT/"examples/contracts/d_rearrangement_input_v1.json")
        scene, _ = adapt_a_inputs(*inputs[:4])
        settings = {"trials": 3, "seed": 10, "load_probability": 0., "max_search_states": 10}
        result = geometry_benchmark(scene, settings)
        for policy in result["summaries"].values():
            self.assertEqual(policy["all_trials"]["total"], 3)
            self.assertIsNone(policy["resource_sufficient_trials"]["rate"])
            self.assertEqual(policy["failure_reasons"], {"insufficient_atoms": 3})
        for number in range(3):
            rows = [row for row in result["trials"] if row["trial"] == number]
            self.assertEqual(rows[0]["occupied_sites"], rows[1]["occupied_sites"])

    def test_downstream_reader_accepts_quantified_motion_but_rejects_phase_fabrication(self):
        validate_transport_result(self.result)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/"transport.json"
            path.write_text(json.dumps(self.result, allow_nan=False), encoding="utf-8")
            self.assertEqual(read_output_json(path)["schema_version"], "neutral_atom/d-transport-v1")
            data = copy.deepcopy(self.result)
            data["atoms"][0]["residual_phase_rad"] = 0.
            path.write_text(json.dumps(data, allow_nan=False), encoding="utf-8")
            with self.assertRaises(ValueError):
                read_output_json(path)

    def test_common_seed_repeats_bitwise_state(self):
        repeated = evaluate_transport(self.geometry, self.config)
        self.assertEqual(repeated["thermal_samples"], self.result["thermal_samples"])
        self.assertEqual(repeated["metrics"], self.result["metrics"])


if __name__ == "__main__":
    unittest.main()
