"""Local experiment console. Run with python ui/lab.py from the project root."""
import argparse
import time
from threading import Event
if __package__:
    from . import controls, shor_service
else:
    import controls
    import shor_service

CANCEL = Event()
import gzip
import http.client
import webbrowser
import csv
from datetime import datetime
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import os
from pathlib import Path
import re
import subprocess
import sys
from threading import Lock, Thread
from uuid import uuid4

UI = Path(__file__).resolve().parent
ROOT = UI.parent
RUNS = ROOT / "runs" / "ui"
REFERENCE = ROOT / "results" / "week2"
PRESETS = {name: dict(mode="70S", cold="cold" in name, camera=name.startswith("ce"),
                      move=205, exposure=150) for name in ("ce", "ce_cold", "thermal", "cold")}
LOCK = Lock()
job = {"state": "idle"}


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def save(path, data):
    path.write_text(json.dumps(data, indent=2), encoding="utf-8")
    return str(path)


def check(p):
    if not isinstance(p, dict) or set(p) - {"values"} != set(PRESETS["ce"]):
        raise ValueError("缺少实验参数")
    if p["mode"] not in ("53S", "70S") or any(type(p[k]) is not bool for k in ("cold", "camera")):
        raise ValueError("场景选项无效")
    if p["mode"] == "53S" and (not p["cold"] or not p["camera"]):
        raise ValueError("53S 需要使用 5 μK 和像素读出")
    controls.validate(p)
    for key, low, high in (("move", 50, 300), ("exposure", 50, 500)):
        if type(p[key]) is not int or not low <= p[key] <= high:
            raise ValueError("参数超出范围")


def prepare(work, p):
    """Write private copies with resolved references. Never edit tracked configs."""
    check(p)
    configs = ROOT / "configs"
    if p["camera"]:
        refs = {k: str((configs / v).resolve()) for k, v in read(configs / "experiment.json").items()}
        knobs = read(Path(refs["experiment"]))
        precision = read(Path(refs["precision"]))
        controls.apply(p, knobs, precision)
        refs["precision"] = save(work / "precision.json", precision)
        knobs["camera"]["exposure_us"] = p["exposure"]
        if p["mode"] == "53S":
            knobs["control"]["move_us"] = p["move"]
        refs["experiment"] = save(work / "knobs.json", knobs)
        scene = save(work / "experiment.json", refs)
        if p["mode"] == "53S":
            return scene

    base = configs / "week2"
    name = next(k for k, v in PRESETS.items() if v["cold"] == p["cold"] and v["camera"] == p["camera"])
    data = read(base / ("d_70s_" + name + ".json"))
    d = data["d_bell"]
    for key in ("reference", "occupancy", "transport"):
        d[key] = str((base / d[key]).resolve())
    d["thermal_70s"] = {k: str((base / v).resolve()) for k, v in d["thermal_70s"].items()}
    if p["camera"]:
        d["ce_experiment"] = scene
    d["move_duration_s"] = p["move"] / 1e6
    return save(work / "scene.json", data)


def batch(items):
    finished = []
    try:
        for key, p in items:
            if CANCEL.is_set():
                break
            with LOCK:
                job.update(key=key, params=p, phase="准备配置")
            simulate(key, p)
            finished.append(key)
            with LOCK:
                job.update(completed=finished.copy())
        state = dict(state="cancelled" if CANCEL.is_set() else "done")
    except Exception as exc:
        message = str(exc)
        log = RUNS / key / "run.log"
        if isinstance(exc, subprocess.CalledProcessError) and log.is_file():
            lines = log.read_text(encoding="utf-8", errors="replace").strip().splitlines()
            if lines:
                message = lines[-1][:250]
        state = dict(state="cancelled" if CANCEL.is_set() else "error", message=message)
    with LOCK:
        job.update(state)


def shor_batch(key, p):
    try:
        with LOCK:
            job.update(key=key, params=p, phase="准备 Shor 配置", kind="shor")

        def set_phase(text):
            with LOCK:
                job.update(phase=text)

        shor_service.simulate_shor(
            key,
            p,
            root=ROOT,
            reference_dir=REFERENCE,
            runs_dir=RUNS,
            cancel_event=CANCEL,
            set_phase=set_phase,
        )
        with LOCK:
            job.update(completed=[key], state="cancelled" if CANCEL.is_set() else "done")
    except Exception as exc:
        message = str(exc)
        log = RUNS / key / "run.log"
        if isinstance(exc, subprocess.CalledProcessError) and log.is_file():
            lines = log.read_text(encoding="utf-8", errors="replace").strip().splitlines()
            if lines:
                message = lines[-1][:250]
        with LOCK:
            job.update(state="cancelled" if CANCEL.is_set() else "error", message=message)


def simulate(key, p):
    work = RUNS / key
    work.mkdir(parents=True)
    config = prepare(work, p)
    save(work / "params.json", p)
    out = work / "output"
    env = dict(os.environ, MPLBACKEND="Agg", PYTHONUTF8="1", OPENBLAS_NUM_THREADS="1")
    env["PYTHONPATH"] = os.pathsep.join(filter(None, [str(ROOT / "code"), env.get("PYTHONPATH")]))
    with (work / "run.log").open("w", encoding="utf-8") as log:
        def run(*args):
            with LOCK:
                job.update(phase="计算线路" if args[0] == "-m" else "生成相机帧")
            with subprocess.Popen([sys.executable, *args], cwd=ROOT, env=env,
                                  stdout=log, stderr=subprocess.STDOUT) as proc:
                deadline = time.monotonic() + 900
                while proc.poll() is None:
                    if CANCEL.wait(.2) or time.monotonic() >= deadline:
                        proc.kill()
                        raise RuntimeError("运行中止或超时")
                if proc.returncode:
                    raise subprocess.CalledProcessError(proc.returncode, args)
        run("-m", "neutral_atom", "validate", "--config", config, "--out", str(out))
        if (out / "L5/camera.npz").exists():
            run("scripts/camera_viewer.py", str(out))
        if (out / "L5/grover/camera.npz").exists():
            run("scripts/camera_viewer.py", str(out), "--circuit", "grover")
    result(out, p)
    (work / "ready").touch()

def result(out, p):
    report = read(out / "report.json")
    if not report.get("bell"):
        raise ValueError("本次仿真没有生成 Bell 数据，请调整搬运时间后重试")
    data = dict(params=p, bell=report["bell"], grover=report.get("grover"),
                events=read(out / "control_table.json"), camera=(out / "camera.html").is_file(),
                groverCamera=(out / "grover_camera.html").is_file())
    trace = out / "L5/bell_state.json"
    if trace.is_file():
        data["populations"] = {}
        for item in read(trace)["trace"]:
            diag = [item["rho_real"][i][i] for i in range(4)]
            total = sum(diag)
            if total > 0:
                data["populations"][item["event_id"]] = [v / total for v in diag]
    if p["mode"] == "70S":
        table = out / "L2/occupancy_initial.csv"
        if not table.is_file():
            table = REFERENCE / "l2_preparation/representative_inputs/baseline_sufficient/occupancy_initial.csv"
        with table.open(encoding="utf-8-sig") as f:
            data["sites"] = list(csv.DictReader(f))
        data["groverEvents"] = read(out / "grover_control_table.json")
    else:
        with (out / "L3/moves.csv").open(encoding="utf-8") as f:
            data["moves"] = list(csv.DictReader(f))
        data["tracks"] = {}
        with (out / "L3/trajectory.csv").open(encoding="utf-8") as f:
            for row in csv.DictReader(f):
                data["tracks"].setdefault(row["atom_id"], []).append(
                    [float(row["t_s"]), float(row["atom_along_path_m"]) * 1e6])
        data["optics"] = read(out / "L1/optical_schedule.json")["events"]
    return data


class Handler(BaseHTTPRequestHandler):
    def send(self, content, mime="application/json", compressed=False):
        if mime == "application/json" and not compressed:
            content = json.dumps(content, allow_nan=False).encode()
        self.send_response(200)
        if compressed:
            self.send_header("Content-Encoding", "gzip")
        self.send_header("Content-Type", mime + "; charset=utf-8")
        self.send_header("Content-Length", str(len(content)))
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("X-Frame-Options", "DENY")
        self.end_headers()
        self.wfile.write(content)

    def send_json_error(self, code, message):
        body = json.dumps({"error": str(message)}, ensure_ascii=False).encode("utf-8")
        self.send_response(code)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("X-Frame-Options", "DENY")
        self.end_headers()
        self.wfile.write(body)

    def allowed(self):
        return self.headers.get("Host") in (f"127.0.0.1:{self.server.server_port}",
                                             f"localhost:{self.server.server_port}")

    def do_GET(self):
        if not self.allowed():
            return self.send_error(403)
        path = self.path.split("?")[0]
        if path in ("/", "/index.html"):
            return self.send((UI / "index.html").read_bytes(), "text/html")
        if path in ("/viewer.js", "/studio.js", "/shor_panel.js", "/vendor/OrbitControls.js",
                    "/vendor/three.module.min.js", "/vendor/three.core.min.js"):
            return self.send((UI / path[1:]).read_bytes(), "text/javascript")
        if path == "/studio.css":
            return self.send((UI / "studio.css").read_bytes(), "text/css")
        if path == "/bench.json":
            return self.send((UI / "bench.json.gz").read_bytes(), compressed=True)
        if path == "/status":
            all_ready = sorted((f.parent.name for f in RUNS.glob("*/ready")), reverse=True)
            runs = [name for name in all_ready if not name.startswith("shor-")]
            shor_runs = [name for name in all_ready if name.startswith("shor-")]
            with LOCK:
                state = dict(job)
            return self.send(
                dict(
                    job=state,
                    runs=runs,
                    presets=PRESETS,
                    fields=controls.FIELDS,
                    shorRuns=shor_runs,
                    shorPresets=shor_service.SHOR_PRESETS,
                    shorPhysicsSources=shor_service.list_physics_sources(ROOT, REFERENCE, RUNS),
                    version="studio-2",
                )
            )
        shor_match = re.fullmatch(r"/shor/(result|report|csv)/([a-z0-9_-]+)", path)
        if shor_match:
            kind, key = shor_match.groups()
            work = RUNS / key
            if not (key.startswith("shor-") and (work / "ready").is_file()):
                return self.send_error(404)
            if kind == "result":
                try:
                    return self.send(shor_service.load_shor_result(work))
                except (OSError, KeyError, ValueError):
                    return self.send_error(422, "Shor run data missing or invalid")
            if kind == "report":
                return self.send(read(work / "output/report.json"))
            csv_file = work / "output/L5/shor/attempts.csv"
            if csv_file.is_file():
                return self.send(csv_file.read_bytes(), "text/csv")
            return self.send_error(404)
        match = re.fullmatch(r"/(result|report|camera)/([a-z0-9_-]+)(?:/(grover))?", path)
        if match:
            kind, key, sub = match.groups()
            if sub and kind != "camera":
                return self.send_error(404)
            if key in PRESETS:
                out, p = REFERENCE / "d_handoff" / key, PRESETS[key]
            elif (RUNS / key / "ready").is_file():
                out, p = RUNS / key / "output", read(RUNS / key / "params.json")
            else:
                return self.send_error(404)
            if kind == "result":
                try:
                    return self.send(result(out, p))
                except (OSError, KeyError, ValueError):
                    return self.send_error(422, "Run data missing or invalid")
            if kind == "report":
                return self.send(read(out / "report.json"))
            cam_file = out / ("grover_camera.html" if sub == "grover" else "camera.html")
            if cam_file.is_file():
                return self.send(cam_file.read_bytes(), "text/html")
        self.send_error(404)

    def do_POST(self):
        if (not self.allowed() or self.path not in ("/run", "/cancel", "/shor/run", "/shor/estimate", "/shor/preview") or
                self.headers.get("Origin") != "http://" + self.headers["Host"] or
                self.headers.get_content_type() != "application/json"):
            return self.send_error(403)
        if self.path == "/cancel":
            with LOCK:
                if job["state"] == "running":
                    CANCEL.set()
            return self.send({})
        try:
            length = int(self.headers.get("Content-Length", 0))
            if not 0 < length <= 131072:
                raise ValueError("请求体长度无效")
            payload = json.loads(self.rfile.read(length))
        except ValueError:
            return self.send_error(400)

        if self.path == "/shor/estimate":
            try:
                return self.send(shor_service.estimate_payload(payload))
            except ValueError as exc:
                return self.send_json_error(400, str(exc))

        if self.path == "/shor/preview":
            try:
                return self.send(shor_service.preview_shor_replay(payload))
            except ValueError as exc:
                return self.send_json_error(400, str(exc))

        if self.path == "/shor/run":
            try:
                clean = shor_service.check_shor(payload, ROOT, REFERENCE, RUNS)
            except ValueError as exc:
                return self.send_json_error(400, str(exc))
            with LOCK:
                if job["state"] == "running":
                    return self.send_error(409)
                key = "shor-" + datetime.now().strftime("%Y%m%d-%H%M%S-") + uuid4().hex[:6]
                CANCEL.clear()
                job.clear()
                job.update(state="running", kind="shor", key=key, params=clean, total=1,
                           completed=[], phase="准备 Shor 配置", started=time.time())
                Thread(target=shor_batch, args=(key, clean), daemon=True).start()
            return self.send({"key": key})

        try:
            points = payload if isinstance(payload, list) else [payload]
            if not 1 <= len(points) <= 40:
                raise ValueError()
            for point in points:
                check(point)
        except ValueError:
            return self.send_error(400)
        with LOCK:
            if job["state"] == "running":
                return self.send_error(409)
            key = datetime.now().strftime("%Y%m%d-%H%M%S-") + uuid4().hex[:6]
            items = [(key if len(points)==1 else f"{key}-{i:02d}", p) for i,p in enumerate(points)]
            CANCEL.clear()
            job.clear()
            job.update(state="running", kind="optical", key=items[0][0], params=points[0], total=len(items),
                       completed=[], phase="准备配置", started=time.time())
            Thread(target=batch, args=(items,), daemon=True).start()
        self.send({"key": key})


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--port", type=int, default=8766)
    parser.add_argument("--open", action="store_true", help="Open the browser after binding")
    args = parser.parse_args()
    url = f"http://127.0.0.1:{args.port}/"
    if args.open:
        conn = http.client.HTTPConnection("127.0.0.1", args.port, timeout=2)
        try:
            conn.request("GET", "/status")
            if json.loads(conn.getresponse().read()).get("version") == "studio-2":
                webbrowser.open(url)
                sys.exit(0)
            sys.exit("Port in use by another version. Close it or use --port 8767.")
        except ConnectionRefusedError:
            pass
        finally:
            conn.close()
    with ThreadingHTTPServer(("127.0.0.1", args.port), Handler) as server:
        print(f"http://127.0.0.1:{server.server_port}", flush=True)
        if args.open:
            webbrowser.open(url)
        server.serve_forever()
