"""Summarize held-out trials and reproduce the array showcase."""
from statistics import mean
import json
from pathlib import Path

from neutral_atom.array_lab import experiment, ghz, hop_scan, interval
from ui import lab


def aggregate(rows):
    good = [r for r in rows if "error" not in r]
    hits = sum(r["hits"] for r in good)
    count = sum(r["attempts"] for r in good)
    p = good[0]["params"]
    result = dict(params=p, bell=interval(hits,count), fidelity=mean(r["fidelity"] for r in good),
                  seeds=[r["seed"] for r in good], rates=[r["rate"] for r in good],
                  failures=[dict(seed=r["seed"], reason=r["error"]) for r in rows if "error" in r])
    if p["mode"] == "70S":
        result["grover"] = interval(sum(round(r["grover"]*r["attempts"]) for r in good),count)
    else:
        result.update(load=mean(mean(r["load"]) for r in good),
                      camera=mean(r["camera"] for r in good),
                      per_load_second=hits/count*1000/p["values"].get("timing.load_ms",120))
    return result


def generate():
    folder = lab.ROOT/"runs/atomlab-search"
    data = lab.read(folder/"holdout.json")
    profiles = {k:aggregate(v) for k,v in data.items()}
    mapping = lab.read(lab.REFERENCE/"d_handoff/ce_cold/L4/mapping.json")
    hops = hop_scan(lab.read(lab.ROOT/"configs/knobs/d_transport.json"),20261218)
    scenarios = []
    for n,w in [(8,4),(14,8),(18,10),(20,10)]:
        scenario=experiment(n,w,profiles["best53"]["load"],20261218,1000)
        scenario["ghz"]=ghz(w,mapping,20261218)
        scenarios.append(scenario)
    grid = {}
    for file in sorted(folder.glob("*.json")):
        rows=lab.read(file)
        if isinstance(rows,list) and rows and rows[0].get("seed")==42:
            grid[file.stem]=rows
    target = lab.ROOT/"results/atomlab"
    target.mkdir(parents=True,exist_ok=True)
    lab.save(target/"validation.json",data)
    lab.save(target/"performance.json",dict(profiles=profiles, arrays=scenarios, hops=hops,
             evaluations=sum(map(len,grid.values())), status="physical_validation_pending"))
    with (target/"search.json").open("w") as output:
        json.dump(grid,output,allow_nan=False,separators=(",",":"))
    for k,v in profiles.items():
        print(k, v["bell"]["total"], v["bell"]["rate"],v["fidelity"],v.get("load"),
              v.get("per_load_second"),v.get("grover",{}).get("rate"))
    for a in scenarios:
        print(a["side"],a["geometric"],a["mean_moves"],a["array_mw"])




def replay():
    """Export a single reference separate from the multi-seed statistics."""
    from tempfile import TemporaryDirectory
    from neutral_atom.runner import execute
    target = lab.ROOT/"results/atomlab"
    p = lab.read(target/"performance.json")["profiles"]["best70"]["params"]
    with TemporaryDirectory() as tmp:
        work=Path(tmp)
        out=work/"output"
        report=execute(Path(lab.prepare(work,p)),out,validate=True)
        lab.save(target/"optimized70.json",lab.result(out,p))
        lab.save(target/"report70.json",report)
        for name in ("mapping", "thermal_gate"):
            lab.save(target/f"{name}70.json", lab.read(out/f"L4/{name}.json"))


if __name__ == "__main__":
    generate()
    replay()
