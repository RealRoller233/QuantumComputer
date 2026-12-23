"""D course screen, independent geometry replay and comparison with the existing solver."""
import json
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"code"))
from neutral_atom.layers.l3_rearrangement.array_transport import grids, plan, simulate_moves
from neutral_atom.layers.l3_rearrangement.hundred_atom_batch import run_scenario, summarize
from neutral_atom.layers.l3_rearrangement.transport import evaluate_transport


class D100(unittest.TestCase):
    def setUp(self):
        path = ROOT/"configs/machine/d_100_atom.json"
        self.cfg = json.loads(path.read_text(encoding="utf-8"))
        self.dyn = json.loads((path.parent/self.cfg["transport"]).read_text(encoding="utf-8"))
        self.sc = self.cfg["scenarios"][0]

    def test_layout_and_every_segment(self):
        for sc in self.cfg["scenarios"]:
            res, dest = grids(self.cfg, sc)
            self.assertEqual(len(res), sc["sites"])
            self.assertEqual(len(dest), 100)
            self.assertEqual(len(np.unique(res, axis=0)), len(res))
            # Dense case and a sparse case that requires travel to the back row.
            for step in (1, len(res) // 100):
                occ = np.arange(len(res))[::-1] % step == 0
                state, ids, routes = plan(self.cfg, res, dest, occ)
                self.assertEqual(state, "planned")
                self.assertEqual(len(set(ids)), 100)
                xy = res.copy()
                for source, route in zip(ids, routes):
                    self.assertTrue(occ[source])
                    np.testing.assert_array_equal(xy[source], route[0])
                    obs = xy[occ & (np.arange(len(res)) != source)]
                    for a, b in zip(route, route[1:]):
                        # Exact distance to an axis-aligned segment via bounding box.
                        self.assertTrue(np.count_nonzero(a != b) <= 1)
                        closest = np.clip(obs, np.minimum(a,b), np.maximum(a,b))
                        d = np.linalg.norm(obs-closest, axis=1)
                        self.assertGreaterEqual(d.min(), self.cfg["clearance_um"])
                    xy[source] = route[-1]
                np.testing.assert_array_equal(xy[ids], dest)
                self.assertEqual(len(np.unique(xy[occ],axis=0)), occ.sum())

    def test_capacity_and_blocks(self):
        res, dest = grids(self.cfg, self.sc)
        self.assertEqual(plan(self.cfg,res,dest,np.arange(len(res)) < 99)[0], "insufficient_atoms")
        occ = np.arange(len(res)) < 100
        self.assertEqual(plan(self.cfg,res,dest,occ)[0], "planned")
        self.cfg["clearance_um"] = 3.1
        self.assertEqual(plan(self.cfg,res,dest,occ)[0], "lane_clearance_failed")

    def test_matches_reference_first_move(self):
        # Match pickup-time samples for the first atom of the old serial solver.
        res, dest = grids(self.cfg, self.sc)
        _, ids, paths = plan(self.cfg, res, dest, np.ones(len(res), bool))
        path = np.column_stack((paths[0]*1e-6, np.zeros(5))).tolist()
        pair = ["a", "b"]
        geo = dict(run_id="ref", geometry_success=True, demo_input=1, warnings=[], upstream_missing_sources=[],
                   atoms=[dict(atom_id=i) for i in pair], selected_pair=dict(atom_ids=pair),
                   occupancy_initial=[dict(atom_id=i, occupied=True, xyz_m=xyz)
                                      for i,xyz in zip(pair, [path[0],[1e-3,0.,0.]])],
                   occupancy_final=[dict(zone="gate", atom_id=i, occupied=True) for i in pair],
                   moves=[dict(atom_id="a", move_index=0, start_xyz_m=path[0],
                               waypoints_xyz_m=path[1:-1], end_xyz_m=path[-1])])
        n = 128
        self.dyn["precision"]["samples"] = n
        self.dyn["schedule"].update(move_duration_s=self.cfg["move_duration_s"],gate_hold_s=0)
        rng = np.random.default_rng(self.dyn["precision"]["seed"])
        noise = np.hstack([rng.normal(size=(n,2,2))[:,0,:] for _ in range(2)])
        old = evaluate_transport(geo,self.dyn,include_trace=False)["thermal_samples"]
        before, after = simulate_moves(np.repeat(paths[:1],n,axis=0), self.cfg, self.dyn, noise)
        np.testing.assert_array_equal(before, np.asarray(old["initially_bound"])[:,0])
        np.testing.assert_array_equal(after, np.asarray(old["retained"])[:,0])
        self.assertTrue(0 < after.sum() < n)

    def test_denominators(self):
        rows = [dict(status=status, initial_bound=a, retained=b,
                     lost_after_pickup=None if a is None else a-b, distance_um=1, serial_time_s=1)
                for status,a,b in [("insufficient_atoms",None,None), ("lane_clearance_failed",None,None),
                                   ("initially_unbound",98,97), ("transport_loss",100,99),
                                   ("all_retained",100,100)]]
        s = summarize(rows,100)
        self.assertEqual(s["kept_all_overall"]["rate"], 1/5)
        self.assertEqual(s["filled_given_enough"]["rate"], 3/4)
        self.assertEqual(s["any_loss_after_pickup_given_filled"]["rate"], 2/3)
        self.assertEqual(s["target_atom_counts"]["lost_after_pickup"], 2)
        self.assertIsNone(summarize(rows[:1],100)["filled_given_enough"]["rate"])

    def test_replay_batch_size_and_closed_files(self):
        self.cfg.update(trials=4, target_rows=2, target_cols=2)
        self.sc.update(sites=5,cols=3,probability=1.0)
        self.dyn["precision"]["steps_per_period"] = 20
        with tempfile.TemporaryDirectory() as tmp:
            a,b = Path(tmp)/"one", Path(tmp)/"two"
            self.assertEqual(run_scenario(self.cfg,self.sc,self.dyn,a,1),
                             run_scenario(self.cfg,self.sc,self.dyn,b,4))
            with np.load(a/"layouts.npz") as left, np.load(b/"layouts.npz") as right:
                for key in left.files:
                    np.testing.assert_array_equal(left[key],right[key])
                self.assertFalse(np.any(left["retained"] & ~left["initially_bound"]))


if __name__ == "__main__":
    unittest.main()
