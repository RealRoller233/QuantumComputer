"""Compare equal-time surface-code memories and save actual detector examples."""
import json
import math
import sys
import re
from pathlib import Path

import numpy as np
import pymatching
from neutral_atom.qec import interval, memory_circuit

ROOT = Path(__file__).resolve().parents[1]


def read(path):
    return json.loads((ROOT/path).read_text(encoding="utf-8"))


def sample(circuit, shots, seed):
    decoder = pymatching.Matching.from_detector_error_model(
        circuit.detector_error_model(decompose_errors=True, approximate_disjoint_errors=True))
    sampler = circuit.compile_detector_sampler(seed=seed)
    coords = circuit.get_detector_coordinates()
    examples = {}
    errors = raw = 0
    for start in range(0, shots, 4096):
        det, obs = sampler.sample(min(4096, shots-start), separate_observables=True)
        predicted = decoder.decode_batch(det)
        wrong = np.any(predicted != obs, axis=1)
        errors += int(wrong.sum())
        raw += int(obs[:,0].sum())
        for label, mask in (("corrected", obs[:,0] & ~wrong), ("failed", wrong),
                            ("detected", det.any(axis=1) & ~wrong)):
            if label in examples or not mask.any():
                continue
            i = int(np.argmax(mask))
            examples[label] = dict(shot=start+i+1, actual=int(obs[i,0]),
                                   prediction=int(predicted[i,0]),
                                   events=[coords[j] for j in np.flatnonzero(det[i])])
    return dict(decoded=interval(errors,shots), raw=interval(raw,shots), examples=examples)


def camera_flip(camera):
    """Balanced marginal bit error, without treating pair failure as a bit error."""
    counts = np.asarray(camera["calibration_counts"])
    if (camera["basis"] != ["00", "01", "10", "11"] or counts.shape != (4, 4)
            or not np.isfinite(counts).all() or np.any(counts < 0)
            or not np.all(counts.sum(axis=1) == camera["calibration_per_state"])
            or counts.sum() <= 0):
        raise ValueError("invalid camera calibration")
    distance = np.array([[(i ^ j).bit_count() for j in range(4)] for i in range(4)])
    return float((counts * distance).sum() / (2 * counts.sum()))


def physical_source(source):
    if source == "optimized70":
        folder = ROOT / "results/atomlab"
        channel, thermal, report = (read(folder/f"{name}70.json")
                                    for name in ("mapping", "thermal_gate", "report"))
    else:
        if source in ("ce", "ce_cold"):
            folder = ROOT/"results/week2/d_handoff"/source
        elif isinstance(source, str) and re.fullmatch(r"\d{8}-\d{6}-[a-f0-9]{6}(-\d{2})?", source):
            folder = ROOT/"runs/ui"/source/"output"
            if not (folder.parent/"ready").is_file():
                raise ValueError("unfinished run")
        else:
            raise ValueError("unknown reference")
        channel, thermal, report = (read(folder/name) for name in
                                    ("L4/mapping.json", "L4/thermal_gate.json", "report.json"))
    return channel_summary(source, channel, thermal, report)


def channel_summary(source, channel, thermal, report):
    metrics = thermal["metrics"]
    survival = channel["survival_probability"]
    paulis = channel["cx_pauli_channel_2"]
    if (report["gate_mode"] != "70S_thermal" or not channel["validated"]
            or not channel["conditional_on_no_leakage"]
            or channel["event_ref"] != thermal["event_ref"]
            or channel["cx_pauli_labels"] != [a+b for a in "IXYZ" for b in "IXYZ"][1:]
            or len(paulis) != 15 or not all(0 <= x <= 1 for x in paulis)
            or not 0 < survival <= 1 or not math.isclose(survival, metrics["mean_logical_survival"])
            or not math.isclose((1-sum(paulis))*survival, metrics["cz_process_overlap_including_leakage"])
            or report["thermal_counts"]["retained_pairs"] != thermal["retained_pairs"]):
        raise ValueError("inconsistent 70S channel")
    camera = report["camera"]
    audit = dict(source=source, temperature_uk=thermal["temperature_k"]*1e6,
                 thermal_seed=thermal["seed"], pairs=thermal["thermal_pairs"],
                 retained=thermal["retained_pairs"], leakage=1-survival,
                 cz_infidelity=metrics["cz_average_state_infidelity_including_leakage"],
                 camera_flip=camera_flip(camera), exposure_us=camera["exposure_s"]*1e6,
                 calibration_pairs=sum(map(sum, camera["calibration_counts"])),
                 excluded=channel["excluded"], pauli=dict(zip(channel["cx_pauli_labels"], paulis)))
    return {"pauli2": paulis}, audit


def run(rounds=3, shots=100000, seed=20261218, model="cold", measurement=0.,
        source=None, idle_hz=None, round_us=None, *, load_source=physical_source):
    time = read("configs/machine/table_machine.json")["round_time_s"] if round_us is None else round_us*1e-6
    rate = read("configs/knobs/physics.json")["idle_flip_rate_hz"] if idle_hz is None else idle_hz
    audit = None
    linked = model in ("camera", "optimized", "active")
    if model in ("cold", "warm") or linked:
        source = dict(cold="ce_cold", warm="ce", camera="ce_cold", optimized="optimized70").get(model, source)
        gate, audit = load_source(source)
        probability = sum(gate["pauli2"])
        if linked:
            measurement = audit["camera_flip"]
            pulse = read("results/week2/l4_70s_candidate/rydberg_gate.json")
            audit["cz_us"] = sum(pulse["pulse_durations_s"])*1e6
            time = (audit["exposure_us"] + 4*audit["cz_us"])*1e-6
    elif model in ("stress", "ideal"):
        probability = gate = .01 if model == "stress" else 0.
        if model == "ideal":
            rate = 0.
    else:
        raise ValueError("unknown gate model")
    idle = -.75*math.expm1(-2*rate*time)
    bare = -.5*math.expm1(-2*rate*time*rounds)
    bare = bare*(1-measurement)+(1-bare)*measurement
    codes = []
    for d in (3,5,7):
        results = {}
        for index,basis in enumerate("xz"):
            circuit = memory_circuit(basis, rounds, gate, idle, d, measurement)
            results[basis] = sample(circuit,shots,seed+2*d+index)
        layout = list(circuit.get_final_qubit_coordinates().values())
        cx_layers = [op for op in circuit if op.name == "CX"]
        if len(cx_layers) != 4*rounds:
            raise ValueError("check syndrome schedule")
        count = sum(len(op.targets_copy())//2 for op in cx_layers)
        keep = (1-audit["leakage"])**count if audit else None
        codes.append(dict(distance=d, atoms=len(layout), layout=layout, bases=results,
                          cx_count=count, no_leakage_estimate=keep))
    return dict(rounds=rounds, shots=shots, seed=seed, model=model, measurement=measurement,
                gate_probability=probability, idle_rate_hz=rate, duration_us=rounds*time*1e6,
                bare=bare, codes=codes, physical=audit, camera_proxy=linked, round_us=time*1e6,
                scope="memory only; conditional on no loss or leakage")


def audit_summary(rows):
    """Equal-weight independent runs. Preserve per-seed variation instead of pooling CIs."""
    if not rows or any("error" in r for r in rows):
        raise ValueError("incomplete audit")
    codes = []
    for i, d in enumerate((3, 5, 7)):
        errors, kept = [], []
        for r in rows:
            c = r["codes"][i]
            if c["distance"] != d:
                raise ValueError("wrong distance")
            rates = np.asarray(c["errors"])/r["shots"]
            errors.append(rates)
            kept.append(c["keep"]*(1-rates.mean()))
        codes.append(dict(distance=d, logical=np.mean(errors, axis=0).tolist(),
                          kept_correct=float(np.mean(kept)), span=[float(min(kept)), float(max(kept))]))
    return dict(seeds=[r["seed"] for r in rows], shots=[r["shots"] for r in rows],
                bare=float(np.mean([r["bare"] for r in rows])), codes=codes)


def references():
    for model in ("camera", "optimized", "warm", "stress", "ideal", "cold"):
        result = run(model=model, shots=1000000 if model == "cold" else 100000)
        if model in ("optimized", "camera"):
            name = "best70" if model == "optimized" else "cold70"
            result["audit"] = audit_summary(read("results/atomlab/qec_audit.json")[name]["trials"])
        path = ROOT/f"results/atomlab/qec_{model}.json"
        path.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
        print(model, result["measurement"], result["bare"],
              [(c["cx_count"], c["no_leakage_estimate"],
                [v["decoded"]["errors"] for v in c["bases"].values()]) for c in result["codes"]], flush=True)


if __name__ == "__main__":
    result = run(**json.loads(sys.argv[1])) if len(sys.argv)>1 else run()
    print(json.dumps(result,allow_nan=False))
