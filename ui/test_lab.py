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

    def test_result_reads_run_local_sites_and_grover_camera(self):
        import shutil

        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "run"
            shutil.copytree(lab.REFERENCE / "d_handoff/ce", out)
            (out / "L2").mkdir(exist_ok=True)
            (out / "L2/occupancy_initial.csv").write_text(
                "site_id,x_um,y_um,z_um,occupied,atom_id\nR00,0,0,0,1,custom_A0000\n",
                encoding="utf-8",
            )
            (out / "camera.html").write_text("<html>bell</html>", encoding="utf-8")
            (out / "grover_camera.html").write_text("<html>grover</html>", encoding="utf-8")
            data = lab.result(out, lab.PRESETS["ce"])
            self.assertTrue(data["camera"])
            self.assertTrue(data["groverCamera"])
            self.assertEqual(len(data["sites"]), 1)
            self.assertEqual(data["sites"][0]["atom_id"], "custom_A0000")

    def test_http_query_string_and_grover_camera_route(self):
        import threading
        import urllib.request
        from unittest.mock import patch

        with tempfile.TemporaryDirectory() as tmp:
            runs = Path(tmp) / "runs"
            run_dir = runs / "20261222-120000-abcdef"
            (run_dir / "output").mkdir(parents=True)
            (run_dir / "ready").touch()
            (run_dir / "params.json").write_text(json.dumps(lab.PRESETS["ce"]), encoding="utf-8")
            (run_dir / "output/camera.html").write_text("BELL_CAM", encoding="utf-8")
            (run_dir / "output/grover_camera.html").write_text("GROVER_CAM", encoding="utf-8")
            with patch.object(lab, "RUNS", runs):
                server = lab.ThreadingHTTPServer(("127.0.0.1", 0), lab.Handler)
                port = server.server_port
                thread = threading.Thread(target=server.serve_forever, daemon=True)
                thread.start()
                try:
                    with urllib.request.urlopen(f"http://127.0.0.1:{port}/studio.js?v=123") as resp:
                        self.assertEqual(resp.status, 200)
                        self.assertIn("text/javascript", resp.headers["Content-Type"])
                    with urllib.request.urlopen(f"http://127.0.0.1:{port}/camera/20261222-120000-abcdef") as resp:
                        self.assertEqual(resp.read().decode("utf-8"), "BELL_CAM")
                    with urllib.request.urlopen(f"http://127.0.0.1:{port}/camera/20261222-120000-abcdef/grover") as resp:
                        self.assertEqual(resp.read().decode("utf-8"), "GROVER_CAM")
                finally:
                    server.shutdown()
                    server.server_close()
