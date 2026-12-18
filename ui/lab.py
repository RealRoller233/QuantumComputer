"""Local experiment console. Run with python ui/lab.py from the project root."""
import argparse
import time
from threading import Event
if __package__:
    from . import controls
else:
    import controls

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
BENCHMARK = ROOT / "results/atomlab"
REFERENCE = ROOT / "results" / "week2"
PRESETS = {name: dict(mode="70S", cold="cold" in name, camera=name.startswith("ce"),
                      move=205, exposure=150) for name in ("ce", "ce_cold", "thermal", "cold")}
LOCK = Lock()
ARRAY_LOCK = Lock()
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
        raise ValueError("53S 需要启用冷却和像素读出")
    controls.validate(p)
    for key, low, high in (("move", 50, 300), ("exposure", 50, 500)):
        if type(p[key]) is not int or not low <= p[key] <= high:
            raise ValueError("参数超出范围")


def qec_args(p):
    required = {"model", "rounds", "shots", "seed", "measurement"}
    if not isinstance(p, dict) or not required <= set(p) <= required | {"idle_hz", "round_us", "source"}:
        raise ValueError("纠错参数不完整")
    if p["model"] == "active":
        source = p.get("source")
        if not isinstance(source, str):
            raise ValueError("请选择带相机的 70S 记录")
        if source not in ("ce", "ce_cold", "optimized70"):
            if (not re.fullmatch(r"\d{8}-\d{6}-[a-f0-9]{6}(-\d{2})?", source)
                    or not (RUNS/source/"ready").is_file()):
                raise ValueError("无效实验记录")
    elif "source" in p:
        raise ValueError("只允许联动场景指定实验记录")
    if (p["model"] not in ("cold", "warm", "ideal", "stress", "camera", "optimized", "active")
            or any(type(p[k]) is not int for k in ("rounds", "shots", "seed"))
            or not 1 <= p["rounds"] <= 15 or not 1000 <= p["shots"] <= 100000
            or not 0 <= p["seed"] <= 2147483647):
        raise ValueError("纠错参数超出范围")
    for k, lo, hi in (("measurement", 0, .1), ("idle_hz", 0, 1000), ("round_us", 2, 1000)):
        if k in p and (type(p[k]) not in (int, float) or not lo <= p[k] <= hi):
            raise ValueError("噪声参数超出范围")
    return [json.dumps(p, allow_nan=False)]


def array_args(p):
    if not isinstance(p, dict) or set(p) != {"side", "width", "probability", "seed"}:
        raise ValueError("阵列参数不完整")
    side, width, probability, seed = (p[k] for k in ("side", "width", "probability", "seed"))
    if (any(type(v) is not int for v in (side, width, seed))
            or not 2 <= width <= min(side, 10) or side > 20
            or type(probability) not in (float, int) or not 0 <= probability <= 1
            or not 0 <= seed <= 2147483647):
        raise ValueError("阵列参数超出范围")
    return list(map(str, (side, width, probability, seed)))


def prepare(work, p):
    """Write private copies with resolved references. Never edit tracked configs."""
    check(p)
    configs = ROOT / "configs"
    if p["camera"]:
        refs = {k: str((configs / v).resolve()) for k, v in read(configs / "experiment.json").items()}
        knobs = read(Path(refs["experiment"]))
        precision = read(Path(refs["precision"]))
        source = read(Path(refs["source"]))
        timing = {}
        controls.apply(p, knobs, precision, source, timing)
        if p["mode"] == "53S":
            refs["source"] = save(work / "source.json", source)
            schedule = read(Path(refs["control"]))
            if "load_ms" in timing:
                schedule[0]["duration_s"] = timing["load_ms"] / 1000
                start = 0.
                for event in schedule:
                    event["start_s"] = start
                    start += event["duration_s"]
            refs["control"] = save(work / "control.json", schedule)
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
        if p["mode"] == "53S" and (out / "L5/camera.npz").exists():
            run("scripts/camera_viewer.py", str(out))
    result(out, p)
    (work / "ready").touch()

def result(out, p):
    report = read(out / "report.json")
    if not report.get("bell"):
        raise ValueError("本次仿真没有生成 Bell 数据，请调整搬运时间后重试")
    data = dict(params=p, bell=report["bell"], grover=report.get("grover"),
                events=read(out / "control_table.json"), camera=(out / "camera.html").is_file())
    trace = out / "L5/bell_state.json"
    if trace.is_file():
        data["populations"] = {}
        for item in read(trace)["trace"]:
            diag = [item["rho_real"][i][i] for i in range(4)]
            total = sum(diag)
            if total > 0:
                data["populations"][item["event_id"]] = [v / total for v in diag]
    if p["mode"] == "70S":
        table = REFERENCE / "l2_preparation/representative_inputs/baseline_sufficient/occupancy_initial.csv"
        with table.open(encoding="utf-8-sig") as f:
            data["sites"] = list(csv.DictReader(f))
        data["groverEvents"] = read(out / "grover_control_table.json")
    else:
        with (out / "L3/moves.csv").open(encoding="utf-8") as f:
            data["moves"] = list(csv.DictReader(f))
        data["loading"] = report.get("source_loading", {}).get("applied_load_per_atom")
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

    def allowed(self):
        return self.headers.get("Host") in (f"127.0.0.1:{self.server.server_port}",
                                             f"localhost:{self.server.server_port}")

    def do_GET(self):
        if not self.allowed():
            return self.send_error(403)
        if self.path.split("?")[0] in ("/", "/index.html"):
            return self.send((UI / "index.html").read_bytes(), "text/html")
        if self.path in ("/viewer.js", "/studio.js", "/performance.js", "/qec.js", "/vendor/OrbitControls.js", "/vendor/three.module.min.js",
                         "/vendor/three.core.min.js"):
            return self.send((UI / self.path[1:]).read_bytes(), "text/javascript")
        if self.path == "/studio.css":
            return self.send((UI / "studio.css").read_bytes(), "text/css")
        if self.path == "/bench.json":
            return self.send((UI / "bench.json.gz").read_bytes(), compressed=True)
        if self.path in ("/qec_camera.json", "/qec_optimized.json", "/qec_cold.json", "/qec_warm.json", "/qec_stress.json", "/qec_ideal.json", "/performance.json", "/validation.json", "/search.json"):
            return self.send(read(BENCHMARK/self.path[1:]))
        if self.path == "/status":
            runs = sorted((f.parent.name for f in RUNS.glob("*/ready")), reverse=True)
            with LOCK:
                state = dict(job)
            return self.send(dict(job=state, runs=runs, presets=PRESETS, fields=controls.FIELDS, version="studio-5"))
        match = re.fullmatch(r"/(result|report|camera)/([a-z0-9_-]+)", self.path)
        if match:
            kind, key = match.groups()
            if key == "optimized70":
                if kind == "camera":
                    return self.send_error(404)
                return self.send(read(BENCHMARK/("optimized70.json" if kind=="result" else "report70.json")))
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
            if (out / "camera.html").is_file():
                return self.send((out / "camera.html").read_bytes(), "text/html")
        self.send_error(404)

    def do_POST(self):
        if (not self.allowed() or self.path not in ("/run", "/cancel", "/array", "/qec") or self.headers.get("Origin") !=
                "http://" + self.headers["Host"] or self.headers.get_content_type() != "application/json"):
            return self.send_error(403)
        if self.path == "/cancel":
            with LOCK:
                if job["state"] == "running":
                    CANCEL.set()
            return self.send({})
        try:
            length = int(self.headers.get("Content-Length", 0))
            if not 0 < length <= 131072:
                raise ValueError()
            p = json.loads(self.rfile.read(length))
            if self.path in ("/array", "/qec"):
                is_qec = self.path == "/qec"
                args = qec_args(p) if is_qec else array_args(p)
                script = "qec_run.py" if is_qec else "array_run.py"
                if not ARRAY_LOCK.acquire(blocking=False):
                    return self.send_error(409)
                try:
                    proc = subprocess.run([sys.executable, str(UI/script), *args],
                                          cwd=ROOT, capture_output=True, timeout=30,
                                          env=dict(os.environ, PYTHONPATH=str(ROOT/"code"),
                                                   OPENBLAS_NUM_THREADS="1"))
                    if proc.returncode:
                        return self.send_error(422)
                    return self.send(json.loads(proc.stdout))
                except subprocess.TimeoutExpired:
                    return self.send_error(504)
                finally:
                    ARRAY_LOCK.release()
            points = p if isinstance(p, list) else [p]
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
            job.update(state="running", key=items[0][0], params=points[0], total=len(items),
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
            if json.loads(conn.getresponse().read()).get("version") == "studio-5":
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
