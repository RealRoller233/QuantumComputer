import csv
import shutil
import tempfile
import unittest
from pathlib import Path

import numpy as np

from neutral_atom.io import read, write
from neutral_atom.layers.l5_circuit.d_thermal import CoverageError, interactions
from neutral_atom.layers.l5_circuit.week2_batch import aggregate, compact
from neutral_atom.runner import execute

ROOT = Path(__file__).resolve().parents[1]
CONFIG = ROOT/"configs/week2"
PACKET = ROOT/"results/week2/a_thermal_handoff"


class ThermalIntegration(unittest.TestCase):
    def test_interpolation_sign_boundary_and_missing_draw(self):
        with (PACKET/"70S_direct.csv").open() as f:
            direct = list(csv.DictReader(f))
        def sample(r, keep):
            return dict(draw_id=0, atoms=[
                dict(atom_id=name, xyz_m=[x, 0., 0.], retained=keep, initially_bound=True)
                for name, x in (("a", 0.), ("b", r*1e-6))])
        def run(r, keep=True):
            return interactions(ROOT/"results/week1/l2_preparation",
                                {"draws": [sample(r, keep)]}, direct)[0]
        self.assertEqual(run(2.4)["source"], "A_n200_extension")
        self.assertEqual(run(5.15)["source"], "A_n200_extension")
        self.assertEqual(run(3.6)["source"], "A_direct")
        self.assertAlmostEqual(run(3.6)["V1_over_hbar_rad_s"]/2e9/np.pi, .3359082737844409)
        self.assertEqual(run(2.1, False)["V1_over_hbar_rad_s"], "")
        for r in [2., 2.12, 8.1]:
            with self.assertRaises(CoverageError):
                run(r)

    def test_explicit_short_range_candidate_and_coverage_floor(self):
        direct_path = PACKET/"70S_direct.csv"
        candidate_path = ROOT/"review/a-short-range-70s-review/candidate_short_positive_branch.csv"
        def sample(r):
            return dict(draw_id=0, atoms=[
                dict(atom_id=name, xyz_m=[x, 0., 0.], retained=True, initially_bound=True)
                for name, x in (("a", 0.), ("b", r*1e-6))])
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            shutil.copyfile(candidate_path, folder/"70S_short_positive_surrogate.csv")
            for name in ("r", "energyLevels", "highlight"):
                shutil.copyfile(ROOT/f"results/week1/l2_preparation/arc_theta90_{name}.csv",
                                folder/f"arc_theta90_{name}.csv")
            with direct_path.open() as stream:
                direct = list(csv.DictReader(stream))
            short = interactions(folder, {"draws": [sample(2.1)]}, direct)[0]
            self.assertEqual(short["source"], "A_short_positive_surrogate")
            self.assertAlmostEqual(short["V1_over_hbar_rad_s"],
                                   2*np.pi*1e6*3556.566380847603, delta=1e-4)
            seam = interactions(folder, {"draws": [sample(2.5)]}, direct)[0]
            self.assertEqual(seam["source"], "A_direct")
            with self.assertRaises(CoverageError):
                interactions(folder, {"draws": [sample(2.039)]}, direct)

    def test_empty_and_unresolved_keep_denominators(self):
        with (PACKET/"loading/index_p11.csv").open() as f:
            empty = next(r for r in csv.DictReader(f) if r["n_atoms"] == "0")
        known = compact((CONFIG/"d_70s_thermal.json", empty, None, 64, 512))
        self.assertEqual(known["bell"]["terminals"], {"insufficient_atoms": 512})
        result = aggregate([known, dict(status="unresolved_arc", attempts=512)], "bell")
        self.assertIsNone(result["full_success"])
        self.assertEqual(result["full_success_bounds"], [0, .5])
        self.assertEqual(result["total"], 1024)

    def test_thermal_replay_and_cold(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            hot = execute(CONFIG/"d_70s_thermal.json", folder/"hot", True)
            self.assertEqual(hot["gate_mode"], "70S_thermal")
            self.assertEqual(hot["thermal_counts"]["retained_pairs"], 482)
            self.assertAlmostEqual(hot["bell"]["fidelity"], .9907387572, places=7)
            self.assertAlmostEqual(hot["grover"]["marked_probability"], .974187914, places=7)
            self.assertIn("retained thermal", read(folder/"hot/L4/mapping.json")["source"])
            packet = folder/"hot/L4/b_packet"
            self.assertEqual((packet/"inputs/bell_handoff.json").read_bytes(),
                             (folder/"hot/L3/bell_handoff.json").read_bytes())
            with (packet/"70S_by_draw.csv").open() as stream:
                self.assertEqual(len(list(csv.DictReader(stream))), 512)
            with np.load(folder/"hot/L4/thermal_channels.npz") as data:
                self.assertEqual(data["kraus"].shape, (482,9,4))
                self.assertGreater(np.std(data["kraus"][:,4,3]), .001)
            self.assertEqual(hot, execute(folder/"hot/inputs/bundle.json", folder/"again", True))
            zero = read(folder/"hot/validation/zero_noise.json")
            self.assertTrue(all(r["errors"] == 0 for b in zero["bases"].values() for r in b.values()))
            meta = read(folder/"hot/run.json")
            self.assertIn("ARC-Alkali-Rydberg-Calculator", meta["dependencies"])
            self.assertEqual(meta["seed"], read(folder/"hot/inputs/reference/precision.json")["seed"])
            cold = execute(CONFIG/"d_70s_cold.json", folder/"cold", True)
            self.assertEqual(cold["thermal_counts"]["retained_pairs"], 512)
            self.assertEqual(cold["transport_parameters"]["temperature_k"], 5e-6)
            self.assertGreater(cold["bell"]["fidelity"], hot["bell"]["fidelity"])

    @unittest.skipUnless((ROOT/"configs/experiment.json").exists(), "requires C/E #13")
    def test_ce_optics(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)/"run"
            report = execute(CONFIG/"d_70s_ce.json", root, True)
            with np.load(root/"L4/thermal_channels.npz") as data:
                draws = data["draw_indices"]
            for name, prefix, count in [("bell", "", 3), ("grover", "grover", 6)]:
                with np.load(root/"L4"/prefix/"raman_thermal.npz") as optics:
                    np.testing.assert_array_equal(draws, optics["draw_indices"])
                    self.assertEqual(optics["angle_rad"].shape, (count, len(draws), 2))
                    self.assertGreater(np.abs(optics["xyz_m"][0]-optics["xyz_m"][2]).max(), 1e-10)
                cam = read(root/"L5"/prefix/"camera.json")
                self.assertEqual(cam["frame_count"], sum(report[name]["observed_z"].values()))
                self.assertEqual(cam["frame_count"], np.sum(cam[name+"_counts"]))
                self.assertEqual(sum(report[name]["terminal_counts"].values()), report[name]["attempts"])
            self.assertTrue((root/"L1/ce/calculated_fields.json").is_file())
            self.assertFalse((root/"ce").exists())
            with (np.load(root/"L5/camera.npz") as bell_cam,
                  np.load(root/"L5/grover/camera.npz") as grover_cam):
                self.assertFalse(np.array_equal(bell_cam["examples_adu"], grover_cam["examples_adu"]))
            replay = execute(root/"inputs/bundle.json", Path(tmp)/"replay", True)
            self.assertEqual(report, replay)
