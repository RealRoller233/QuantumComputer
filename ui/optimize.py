"""Run bounded experimental design through the actual 53S and 70S simulators."""
import os
import tempfile
from pathlib import Path
import json
from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy

from ui import lab, controls

BASE = dict(mode="53S", cold=True, camera=True, move=100, exposure=150, values={})
ARRAY = dict(lab.PRESETS["ce_cold"], values={})


def trial(args, inspect_output=None):
    from neutral_atom.runner import execute
    p, seed, shots = args
    params = deepcopy(p)
    try:
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            if p["mode"] == "53S":
                params["values"].update({"precision.seed": seed, "precision.shots": shots})
            config = Path(lab.prepare(root, params))
            scene = lab.read(config)
            if "d_bell" in scene:
                d = scene["d_bell"]
                bundle = Path(d["reference"])
                refs = {k: str((bundle.parent/v).resolve()) for k,v in lab.read(bundle).items()}
                refs["precision"] = lab.save(root/"precision_ref.json", dict(seed=seed, shots=shots))
                d["reference"] = lab.save(root/"reference.json", refs)
                tr = lab.read(Path(d["transport"]))
                tr["independent_validation"]["seed"] = seed+20261211-42
                d["transport"] = lab.save(root/"transport.json", tr)
            else:
                scene["output"] = lab.save(root/"output.json", {"plot": False})
            lab.save(config, scene)
            r = execute(config, root/"out", validate=True)
            if inspect_output is not None:
                return inspect_output(root/"out", seed)
            b = r["bell"]
            x = b.get("given_layout_success") or b["full_success"]
            row = dict(params=p, seed=seed, attempts=b["attempts"], hits=x["successes"],
                       rate=x["rate"], fidelity=b["fidelity"], counts=b["terminal_counts"])
            if p["mode"] == "53S":
                row.update(load=r["source_loading"]["applied_load_per_atom"],
                           camera=r["camera"]["balanced_retained_correct"])
            else:
                row.update(grover=r["grover"]["given_layout_success"]["rate"])
            return row
    except Exception as e:
        return dict(params=p, seed=seed, error=repr(e)[:280])


def run(pool, configs, seeds, shots):
    rows = list(pool.map(trial, [(c,s,shots) for c in configs for s in seeds]))
    return rows


def setting(p, **changes):
    q = deepcopy(p)
    for key, value in changes.items():
        if key in ("move", "exposure"):
            q[key] = value
        elif value == controls.FIELDS[key]["default"]:
            q["values"].pop(key, None)
        else:
            q["values"][key] = value
    return q


def score(row):
    if "error" in row or (row["fidelity"] or 0) < .99:
        return -1
    if "grover" in row:
        return (row["rate"] + row["grover"])/2
    # Balanced test states guard against a classifier that always returns 00.
    return row["load"][0]*row["load"][1]*row["camera"]*row["fidelity"]


def search(pool, folder, start, grids):
    best = start
    for name, grid in grids:
        candidates = [best] + [setting(best, **delta) for delta in grid]
        rows = run(pool, candidates, [42], 4000)
        lab.save(folder/(name+".json"), rows)
        winner = max(rows,key=score)
        print(name, len(rows), 'failed', sum('error' in r for r in rows), winner, flush=True)
        if score(winner) < 0:
            raise RuntimeError("No qualifying candidate")
        best = winner["params"]
    return best


def optimize():
    folder = lab.ROOT/"runs/atomlab-search"
    folder.mkdir(exist_ok=True, parents=True)
    with ProcessPoolExecutor(max_workers=5) as pool:
        common = [
            ("readout", [dict(exposure=t, **{"camera.magnification":m})
                         for t in [60,90,120,150,200,250] for m in [8,12,16]]),
            ("imaging", [{"lasers.local_imaging.power_mw":power, "camera.detuning_mhz":d}
                         for power in [.002,.004,.008] for d in [-3,-6,-9]] +
                        [{"camera.defocus_um":z} for z in [-1,1]]),
            ("pulse", [{"control.raman_pulse_ns":t} for t in [96,98,102,104]] +
                      [{f"lasers.{laser}.power_mw":controls.FIELDS[f"lasers.{laser}.power_mw"]["default"]*scale}
                       for laser in ["global_raman","local_raman"] for scale in [.96,1.04]]),
            ("motion", [dict(move=t) for t in [60,80,100,125,150,180,205,240]])]
        full = search(pool, folder, BASE, [
            ("source", [{"timing.load_ms":t, "source.speed_y_m_s":v}
                        for t in [120,400,800,1200] for v in [14,16,17,18,19]]),
            ("mot", [{"lasers.mot_each.power_mw":power, "coil.current_a":amps,
                      "lasers.mot_each.waist_um":w} for power in [20,30] for amps in [2,2.5] for w in [3500,4000]]),
            ("traps", [{"lasers.static_slm.power_mw":power, "lasers.moving_aod.power_mw":power,
                        "lasers.static_slm.waist_um":w,"lasers.moving_aod.waist_um":w}
                       for power in [8,12,16] for w in [.8,.9,1.0]]),
            ("thermal", [{"traps.after_cooling_uk":t} for t in [1,2,10,20]]),
            ("cz", [{f"lasers.{laser}.power_mw":power*factor}
                    for laser,power in [("blue420",10),("infrared1013",50)] for factor in [.98,.99,1.01,1.02]])]+common)
        lab.save(folder/"best53.json",full)
        array = search(pool, folder, ARRAY, [("array_"+n,g) for n,g in common])
        lab.save(folder/"best70.json",array)
        rows = run(pool, [BASE,full,dict(ARRAY,cold=False),ARRAY,array], [91,173,269], 20000)
        lab.save(folder/"validation.json",rows)
        print("validation", [(r.get("rate"),r.get("error")) for r in rows])


if __name__ == "__main__":
    optimize()
