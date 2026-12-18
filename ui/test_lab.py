import tempfile
import gzip
import hashlib
import json
import unittest
from pathlib import Path

from ui import lab


class LabTest(unittest.TestCase):
    def test_blender_export(self):
        model = json.loads(gzip.decompress((lab.UI / "bench.json.gz").read_bytes()))
        source = lab.ROOT / "results/ce-assembly/vacuum_bench.blend"
        self.assertEqual(model["sha256"], hashlib.sha256(source.read_bytes()).hexdigest())
        self.assertEqual(len(model["objects"]), 1178)
        for obj in model["objects"]:
            self.assertIn(obj["material"], model["palette"])
            self.assertLess(obj["mesh"], len(model["meshes"]))
        for mesh in model["meshes"]:
            if "v" in mesh:
                self.assertLess(max(mesh["i"]), len(mesh["v"]) // 3)
                self.assertEqual(len(mesh["i"]) % 3, 0)
        board = next(o for o in model["objects"] if o["name"] == "Optical breadboard")
        verts = model["meshes"][board["mesh"]]["v"]
        for axis, length in enumerate([.75, .77, .05]):
            self.assertAlmostEqual(max(verts[axis::3]) - min(verts[axis::3]), length, places=5)

    def test_replay_targets(self):
        for name, p in lab.PRESETS.items():
            data = lab.result(lab.REFERENCE / "d_handoff" / name, p)
            atoms = {s["atom_id"] for s in data["sites"] if s["atom_id"]}
            for events in [data["events"], data["groverEvents"]]:
                for e in events:
                    self.assertTrue(set(e["atom_ids"]) <= atoms)
                    if e["kind"] == "cz":
                        self.assertEqual(len(e["atom_ids"]), 2)
                    if e["kind"] == "move":
                        self.assertEqual(len(e["end_xyz_m"]), 3)
                        self.assertEqual(len(e["start_xyz_m"]), 3)

    def test_references(self):
        for name, p in lab.PRESETS.items():
            with self.subTest(name=name):
                data = lab.result(lab.REFERENCE / "d_handoff" / name, p)
                for algorithm in ("bell", "grover"):
                    r = data[algorithm]
                    self.assertEqual(sum(r["terminal_counts"].values()), r["attempts"])
                    self.assertEqual(sum(r["observed_z"].values()), r["conditional_success"]["total"])
                for events in (data["events"], data["groverEvents"]):
                    self.assertEqual(sum(e["kind"] == "move" for e in events), 4)

    def test_reject_invalid_inputs(self):
        for patch in [dict(mode="53S"), dict(move=True), dict(move=-1),
                      dict(exposure=501), dict(path="x"), dict(camera=1)]:
            with self.assertRaises(ValueError):
                lab.check(dict(lab.PRESETS["ce"], **patch))

    def test_scene_copies(self):
        original = lab.ROOT / "configs/knobs/experiment.json"
        before = original.read_bytes()
        for preset in [*lab.PRESETS.values(), dict(lab.PRESETS["ce_cold"], mode="53S")]:
            with tempfile.TemporaryDirectory() as tmp:
                work = Path(tmp)
                p = dict(preset, move=110, exposure=120)
                data = lab.read(Path(lab.prepare(work, p)))
                if p["mode"] == "70S":
                    d = data["d_bell"]
                    self.assertEqual(d["move_duration_s"], 110e-6)
                    self.assertEqual(d.get("temperature_override_uK"), 5 if p["cold"] else None)
                    self.assertEqual("ce_experiment" in d, p["camera"])
                    for path in d["thermal_70s"].values():
                        self.assertTrue(Path(path).exists())
                    if p["camera"]:
                        data = lab.read(Path(d["ce_experiment"]))
                if p["camera"]:
                    self.assertEqual(Path(data["experiment"]).parent, work)
                    knobs = lab.read(Path(data["experiment"]))
                    self.assertEqual(knobs["camera"]["exposure_us"], 120)
                    if p["mode"] == "53S":
                        self.assertEqual(knobs["control"]["move_us"], 110)
        self.assertEqual(before, original.read_bytes())

    def test_inspector_overrides(self):
        values = {"precision.shots": 500, "precision.seed": 0,
                  "camera.qe": .75, "lasers.moving_aod.power_mw": 10}
        p = dict(lab.PRESETS["ce_cold"], mode="53S", values=values)
        with tempfile.TemporaryDirectory() as tmp:
            scene = lab.read(Path(lab.prepare(Path(tmp), p)))
            knobs = lab.read(Path(scene["experiment"]))
            self.assertEqual(knobs["lasers"]["moving_aod"]["power_mw"], 10)
            self.assertEqual(knobs["camera"]["qe"], .75)
            self.assertEqual(lab.read(Path(scene["precision"])), {"shots": 500, "seed": 0})
        self.assertEqual(lab.controls.DEFAULT["lasers"]["moving_aod"]["power_mw"], 8)

    def test_inspector_scope_and_bounds(self):
        for values in ({"camera.qe": 1.1}, {"camera.qe": float("nan")},
                       {"precision.seed": 3}, {"lasers.static_slm.power_mw": 1},
                       {"camera.path": 2}, {"camera.qe": True}):
            with self.assertRaises(ValueError):
                lab.check(dict(lab.PRESETS["ce"], values=values))
        with self.assertRaises(ValueError):
            lab.check(dict(lab.PRESETS["cold"], values={"camera.qe": .5}))
        valid = dict(lab.PRESETS["ce"], values={"control.raman_pulse_ns": 120})
        with tempfile.TemporaryDirectory() as tmp:
            scene = lab.read(Path(lab.prepare(Path(tmp), valid)))
            refs = lab.read(Path(scene["d_bell"]["ce_experiment"]))
            self.assertEqual(lab.read(Path(refs["experiment"]))["control"]["raman_pulse_ns"], 120)

    def test_cancel_between_points(self):
        from unittest.mock import patch

        with patch.object(lab, "job", {}), patch.object(lab, "CANCEL", lab.Event()), \
                patch.object(lab, "simulate", side_effect=lambda *_: lab.CANCEL.set()) as simulate:
            lab.batch([("a", {}), ("b", {})])
            simulate.assert_called_once_with("a", {})
            self.assertEqual(lab.job["completed"], ["a"])
            self.assertEqual(lab.job["state"], "cancelled")

    def test_recommended_profiles(self):
        report = lab.read(lab.BENCHMARK/"performance.json")
        for entry in report["profiles"].values():
            p = entry["params"]
            with tempfile.TemporaryDirectory() as tmp:
                scene = lab.read(Path(lab.prepare(Path(tmp),p)))
                if p["mode"] == "53S":
                    source = lab.read(Path(scene["source"]))
                    self.assertEqual(source["speed_y_m_s"],p["values"].get("source.speed_y_m_s",14))
                    events = lab.read(Path(scene["control"]))
                    self.assertEqual(events[0]["duration_s"],p["values"].get("timing.load_ms",120)/1000)
                    for a,b in zip(events,events[1:]):
                        self.assertAlmostEqual(a["start_s"]+a["duration_s"],b["start_s"])
        replay = lab.read(lab.BENCHMARK/"optimized70.json")
        self.assertEqual(replay["params"],report["profiles"]["best70"]["params"])
        self.assertEqual(replay["bell"]["attempts"],20000)

    def test_array_limits(self):
        p = dict(side=20,width=10,probability=.41,seed=42)
        self.assertEqual(lab.array_args(p), ["20","10","0.41","42"])
        for changes in [dict(side=21),dict(side=4),dict(width=11),dict(probability=1.01),
                        dict(probability=float("nan")),dict(seed=True),dict(width=2.5)]:
            with self.assertRaises(ValueError):
                lab.array_args(dict(p,**changes))
