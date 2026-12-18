"""Rebuild transport, gate and camera data with fresh seeds before decoding."""
from concurrent.futures import ProcessPoolExecutor
from ui import lab, optimize, qec_run


def inspect_output(folder, seed):
    def load(source):
        return qec_run.channel_summary(source, lab.read(folder/"L4/mapping.json"),
                                       lab.read(folder/"L4/thermal_gate.json"),
                                       lab.read(folder/"report.json"))
    result = qec_run.run(model="active", source="audit", seed=seed, shots=20000, load_source=load)
    return dict(seed=seed, thermal_seed=result["physical"]["thermal_seed"],
                gate=result["gate_probability"], leakage=result["physical"]["leakage"],
                measurement=result["measurement"], bare=result["bare"],
                shots=result["shots"], codes=[dict(distance=c["distance"],
                    keep=c["no_leakage_estimate"],
                    errors=[c["bases"][b]["decoded"]["errors"] for b in "xz"])
                    for c in result["codes"]])


def evaluate(task):
    return optimize.trial(task, inspect_output=inspect_output)


if __name__ == "__main__":
    profiles = lab.read(lab.BENCHMARK/"performance.json")["profiles"]
    seeds = [7313, 8431, 9503, 10607, 11719]
    data = {}
    with ProcessPoolExecutor(max_workers=3) as pool:
        for name in ("cold70", "best70"):
            p = profiles[name]["params"]
            rows = list(pool.map(evaluate, [(p, s, 4000) for s in seeds]))
            print(name, [r.get("error", r.get("measurement")) for r in rows], flush=True)
            data[name] = dict(params=p, trials=rows)
    lab.save(lab.BENCHMARK/"qec_audit.json", data)
