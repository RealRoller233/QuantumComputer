"""Controlled B/D comparisons. Run from the repository root with PYTHONPATH=code."""
import argparse
import copy
import hashlib
import math
from pathlib import Path

import numpy as np

from neutral_atom.bell import evolve
from neutral_atom.io import load, read, write, table
from neutral_atom.runner import execute
from neutral_atom.layers.l3_rearrangement.bell_handoff import build_handoff
from neutral_atom.layers.l3_rearrangement.transport import evaluate_transport
from neutral_atom.layers.l5_circuit.bell_replay import LOGICAL_ROWS, make_channels, read_channels
from neutral_atom.layers.l5_circuit.d_bell_run import map_and_decode


def summarize(label, state, thermal, comparison, readout, eligible, retained):
    # Integrate readout exactly to avoid comparing 89 B observations with thousands from D.
    p = readout["readout_flip_per_atom"]
    parity_flip = 2*p*(1-p)
    even = sum(state["probabilities"][::3])
    observed = even*(1-parity_flip) + (1-even)*parity_flip
    after = state["logical_survival"] * readout["readout_survival_per_atom"]**2 * observed
    return dict(case=label, eligible=eligible, retained=retained,
                distance_std_um=1e6*thermal["distance_std_m"] if thermal["metrics"] else None,
                doppler_rms_khz=np.linalg.norm(thermal["doppler_std_hz"])/math.sqrt(2)/1000
                if thermal["metrics"] else None,
                bell_fidelity=state["fidelity"], logical_survival=state["logical_survival"],
                expected_even_given_readable=observed, expected_success_given_retained=after,
                expected_success_after_loading=retained/eligible*after,
                **{basis+"_"+key: comparison["bases"][basis][key]["rate"]
                   for basis in "xz" for key in ("encoded", "bare")})


def reference_run(root, label, data, temperature):
    inputs = root / (label + "_inputs")
    case = copy.deepcopy(data)
    case["transport"]["thermal"]["temperature_k"] = temperature
    case["output"]["plot"] = False
    for key, record in case.items():
        write(inputs / (key+".json"), record)
    config = inputs / "bundle.json"
    write(config, {k:k+".json" for k in case})
    out = root / label
    report = execute(config, out, True)
    bound = report["transport_for_bell"]["initially_bound_pairs"]
    stats = summarize(label, read(out/"L5/bell_state.json"), report["thermal_gate"],
                      report["comparison"], case["bell"], bound, report["thermal_gate"]["retained_pairs"])
    return stats, report


def gate_input(handoff, spacing, pin, no_doppler):
    """Modify gate inputs only, leaving selection, draw indices and retention fixed."""
    result = copy.deepcopy(handoff)
    pair = result["representative_atoms"]
    old = np.array([a["trap_center_xyz_m"] for a in pair])
    axis = old[1] - old[0]
    centers = old.copy()
    if spacing is not None:
        direction = axis / np.linalg.norm(axis)
        centers = old.mean(axis=0) + np.outer([-.5, .5], direction)*spacing
    for atoms in [pair, *(d["atoms"] for d in result["draws"])]:
        for i, atom in enumerate(atoms):
            if pin:
                atom["xyz_m"] = centers[i].tolist()
            elif spacing is not None:
                atom["xyz_m"] = (atom["xyz_m"] + (centers[i] - old[i])).tolist()
            if no_doppler:
                atom["velocity_m_s"] = [0., 0., 0.]
    for i, atom in enumerate(pair):
        atom["trap_center_xyz_m"] = centers[i].tolist()
    result["diagnostic_only"] = dict(shift_spacing_m=spacing, pin_to_traps=pin, disable_doppler=no_doppler)
    return result


def diagnostic(root, label, ref, schedule, handoff, spacing=None, pin=False, no_doppler=False):
    out = root / label
    path = out / "L3/diagnostic_input.json"
    data = gate_input(handoff, spacing, pin, no_doppler)
    write(path, data)
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    event = make_channels(out, data, ref, digest)
    if not event:
        raise ValueError(f"No retained pair in {label}")
    channels = read_channels(out, data, digest)
    _, comparison = map_and_decode(out, ref, channels, event)
    blocks = np.stack([op[LOGICAL_ROWS] for op in channels.values()])
    _, state = evolve(schedule, data["atom_ids"], None, logical_block=blocks)
    write(out / "L5/bell_state.json", state)
    return summarize(label, state, read(out/"L4/thermal_gate.json"), comparison, ref["bell"],
                     data["counts"]["draws"], len(blocks))


def d_controls(root, geometry, transport, ref, schedule, cold, seed):
    config = copy.deepcopy(transport["config"])
    config["precision"]["seed"] = seed
    hot = config["physical_parameters"]["temperature_k"]
    spacing = ref["gate"]["distance_m"]
    rows = []
    for label, temperature, stationary in [("D_hot", hot, False), ("D_cold", cold, False),
                                           ("D_static_hot", hot, True), ("D_static_cold", cold, True)]:
        # Stationary counterfactual: same final traps, atom ordering, thermal seed and total duration.
        settings = copy.deepcopy(config)
        settings["physical_parameters"]["temperature_k"] = temperature
        settings["parameter_sources"]["temperature_k"] = "D diagnostic: A final temperature or B reference"
        inputs = copy.deepcopy(geometry)
        if stationary:
            inputs.update(occupancy_initial=inputs["occupancy_final"], moves=[])
            settings["schedule"]["gate_hold_s"] = transport["gate_start_s"]
        path = root / label / "L3/transport.json"
        write(path, evaluate_transport(inputs, settings, include_trace=False))
        data = build_handoff(path)
        if not math.isclose(data["sample_time_s"], transport["gate_start_s"], abs_tol=1e-12):
            raise ValueError("duration mismatch")
        rows.append(diagnostic(root, label, ref, schedule, data))
        if not stationary:
            rows.append(diagnostic(root, label+"_34", ref, schedule, data, spacing=spacing))
        if label == "D_hot":
            rows.append(diagnostic(root, "D_no_doppler", ref, schedule, data, no_doppler=True))
            rows.append(diagnostic(root, "D_pin", ref, schedule, data, pin=True))
            rows.append(diagnostic(root, "D_pin_no_doppler", ref, schedule, data, pin=True, no_doppler=True))
            rows.append(diagnostic(root, "D_pin_no_doppler_34", ref, schedule, data, spacing, True, True))
    return rows


def run(root, repeats):
    root.mkdir(parents=True, exist_ok=False)
    d = root/"D_baseline"
    report = execute(Path("configs/week2/d_a5.json"), d, True)
    ref = load(d/"inputs/reference/bundle.json")
    transport = read(d/"L3/transport.json")
    geometry = read(d/"L3/rearrangement.json")
    schedule = read(d/"control_table.json")
    hot = report["transport_parameters"]["temperature_k"]
    cold = ref["transport"]["thermal"]["temperature_k"]
    baseline, b = reference_run(root, "B_cold", ref, cold)
    if (b["bell"]["terminal_counts"] != read(Path("results/week2/bell_loss_aware/baseline/bell.json"))["terminal_counts"]
            or b["comparison"]["bases"] != read(Path("results/week2/l4_53s_reference/L5/comparison.json"))["bases"]):
        raise ValueError("B reference differs from published result; check runtime versions")
    heated, _ = reference_run(root, "B_hot", ref, hot)
    rows = [baseline, heated]
    seed = transport["config"]["precision"]["seed"]
    for i in range(repeats):
        controls = d_controls(root / f"seed-{seed+i}", geometry, transport, ref, schedule, cold, seed+i)
        if i == 0 and (not math.isclose(controls[0]["bell_fidelity"], report["bell"]["fidelity"], rel_tol=1e-12)
                       or controls[0]["x_encoded"] != report["comparison"]["bases"]["x"]["encoded"]["rate"]):
            raise ValueError("D diagnostic failed to reproduce D baseline")
        rows.extend(dict(row, case=row["case"]+f"_{seed+i}") for row in controls)
        print("completed", seed+i, flush=True)
    p_b = b["source_loading"]["applied_load_per_atom"]
    p_a = report["loading"]["upstream"]["p_load"]
    n = report["loading"]["upstream"]["n_sites"]
    target = report["loading"]["upstream"]["target_needed_atoms"]
    # Resource availability only. Never treat it as measured transport success.
    loading = [dict(p=p, fixed_pair=p**2,
                    four_or_more=sum(math.comb(n,k)*p**k*(1-p)**(n-k) for k in range(target,n+1)),
                    expected_fixed_pair_bell=p**2*baseline["expected_success_after_loading"]) for p in (p_b, p_a)]
    write(root/"summary.json", dict(validation="physical_validation_pending", loading=loading,
          cold_k=cold, hot_k=hot, repeats=repeats, qec_shots=ref["precision"]["shots"],
          qec_seed=ref["precision"]["seed"], d_samples=transport["config"]["precision"]["samples"],
          rows=rows, notes=["53S pulse throughout; QEC conditional on no leakage",
          "B eligible = initially bound, D eligible = all thermal draws",
          "Gate interventions preserve transport masks. Static controls start at final sites.",
          "Bell rates are expectations over recorded channels and independent symmetric readout."]))
    table(root/"summary.csv", list(rows[0]), rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--repeats", type=int, default=3, choices=range(1, 21))
    args = parser.parse_args()
    run(args.out, args.repeats)
