"""D-specific sampling over an already generated layout and each retained CZ draw."""
import csv

import numpy as np

from ...bell import evolve, success_interval
from ...io import write
from .grover import channel_state


def measure(root, data, schedule, p, logical_block=None, transport_draws=None, *, source_atom_ids,
            grover=False, pulses=None, camera=None):
    config = data["bell"]
    ids = data["gate"]["atom_ids"]
    arrived = data["arrival"]["success"]
    physics = None
    per_pair = {}
    confusion = np.zeros((4, 4), dtype=int)
    good, bad = ("marked", "unmarked") if grover else ("correct_parity", "wrong_parity")
    out = root/"L5"/"grover" if grover else root/"L5"
    def simulate(block, slot=None):
        local = pulses
        if slot is not None and pulses is not None:
            local = {k: v[slot:slot+1] for k,v in pulses.items()}
        if grover:
            return channel_state(block, schedule, ids, local)
        if local is not None:
            return evolve(schedule, ids, p, logical_block=block, pulses=local)
        return evolve(schedule, ids, p, data["gate"].get("bell_channel"), block)

    if arrived and (logical_block is None or logical_block.size):
        rho, physics = simulate(logical_block)
        probs = np.maximum(0., np.diag(rho).real)
        if probs.sum():
            probs /= probs.sum()
        write(out/("grover_state.json" if grover else "bell_state.json"), physics)
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(data["precision"]["seed"])
    n = data["precision"]["shots"]
    counts = {k:0 for k in ("load_failed","rearrangement_failed","transport_loss",
                             "readout_loss",good,bad)}
    counts.update(transport_initially_unbound=0, gate_leakage=0, insufficient_atoms=0)
    loading_rng = np.random.default_rng([data["precision"]["seed"], 1])
    pair_slots = [source_atom_ids.index(atom_id) for atom_id in ids]
    if transport_draws is not None:
        initial_mask = transport_draws["initially_bound"]
        eligible = np.arange(len(initial_mask))
        if not len(eligible):
            raise ValueError("no initially bound pair; cannot estimate conditional transport")
        retained_indices = np.flatnonzero(transport_draws["retained"].all(axis=1))
        for slot, (draw, block) in enumerate(zip(retained_indices, logical_block, strict=True)):
            _, stats = simulate(block, slot)
            weights = np.maximum(0.,stats["probabilities"])
            per_pair[draw] = (stats["logical_survival"], weights/weights.sum() if weights.sum() else weights)
    observed = {format(i,"02b"):0 for i in range(4)}
    # Same random values per attempt across variants, even when one branch fails early.
    uniforms = rng.random((n,9)) if transport_draws is not None else None
    with (out/"attempts.csv").open("w",newline="") as f:
        writer = csv.writer(f)
        headers = ["attempt","loaded_q0q1","arrived_q0q1","readable_q0q1",
                   "true_z","observed_z","terminal_status"]
        if transport_draws is not None:
            headers.append("thermal_pair_draw")
        headers.extend(["loaded_source_atoms", "cz_executed"])
        writer.writerow(headers)
        for i in range(n):
            draw_values = uniforms[i] if uniforms is not None else None
            source_loaded = loading_rng.random(len(source_atom_ids)) < config["load_per_atom"]
            loaded = source_loaded[pair_slots]
            load_ok = all(source_loaded)
            moved = readable = ()
            truth = result = ""
            draw = ""
            if not load_ok:
                status = "load_failed"
            elif not arrived:
                status = "insufficient_atoms" if data["arrival"].get("insufficient_atoms") else "rearrangement_failed"
            else:
                survival = physics["logical_survival"] if physics else 0.
                weights = probs if physics else None
                if transport_draws is None:
                    moved = rng.random(2) < config["transport_survival_per_atom"]
                else:
                    draw = int(eligible[int(draw_values[2]*len(eligible))])
                    moved = transport_draws["retained"][draw]
                    if all(moved):
                        survival,weights = per_pair[draw]
                if transport_draws is not None and not all(initial_mask[draw]):
                    status = "transport_initially_unbound"
                elif not all(moved):
                    status = "transport_loss"
                elif logical_block is not None and (rng.random() if draw_values is None else draw_values[3]) >= survival:
                    status = "gate_leakage"
                else:
                    read_draw = rng.random(2) if draw_values is None else draw_values[4:6]
                    if camera is not None:
                        u = rng.random() if draw_values is None else draw_values[6]
                        cumulative = weights.cumsum()
                        cumulative[-1] = 1.
                        truth = format(int(np.searchsorted(cumulative, u, side="right")), "02b")
                        keep = np.array([pair[int(bit)] for pair,bit in zip(camera.retention,truth,strict=True)])
                        readable = read_draw < config["readout_survival_per_atom"] * keep
                    else:
                        readable = read_draw < config["readout_survival_per_atom"]
                    if not all(readable):
                        status = "readout_loss"
                    elif camera is not None:
                        result = camera.observe(i+1, truth)
                        confusion[int(truth, 2), int(result, 2)] += 1
                    else:
                        if draw_values is None:
                            outcome = rng.choice(4,p=weights)
                            flip_draw = rng.random(2)
                        else:
                            cumulative = weights.cumsum()
                            cumulative[-1] = 1.
                            outcome = int(np.searchsorted(cumulative,draw_values[6],side="right"))
                            flip_draw = draw_values[7:]
                        truth = format(outcome,"02b")
                        flips = flip_draw < config["readout_flip_per_atom"]
                        result = "".join(str(int(bit)^int(flip)) for bit,flip in zip(truth,flips))
                    if result:
                        observed[result] += 1
                        correct = result == "11" if grover else result in ("00","11")
                        status = good if correct else bad
            counts[status] += 1
            masks = ["".join(str(int(v)) for v in mask) for mask in (loaded,moved,readable)]
            row = [i+1,*masks,truth,result,status]
            if transport_draws is not None:
                row.append(draw)
            row.extend(["".join(str(int(v)) for v in source_loaded),
                            int(status in ("gate_leakage", "readout_loss", good, bad))])
            writer.writerow(row)
    valid = sum(observed.values())
    if camera is not None:
        even = np.array([True, False, False, True])
        matches = confusion[even[:, None] == even[None, :]].sum()
        camera.report.update(exact_pair_agreement=float(confusion.trace()/valid) if valid else None,
                             parity_agreement=float(matches/valid) if valid else None,
                             even_probability_before_detection=float(probs[0]+probs[3]) if physics else None)
        camera.report["grover_counts" if grover else "bell_counts"] = confusion.tolist()
        camera.save(out)
    correct = counts[good]
    result = dict(attempts=n, terminal_counts=counts, observed_z=observed,
                full_process_success_rate=correct/n,
                full_success=success_interval(correct,n),
                conditional_success=success_interval(correct,valid) if valid else None,
                logical_survival=physics["logical_survival"] if physics else None,
                thermal_sampling_denominator=(
                    "all_thermal_draws_with_unbound_terminal"
                    if transport_draws is not None else "parametric_survival"
                ),
                success_definition="both atoms retained and observed Z parity even")
    if grover:
        return dict(result, marked_probability=physics["probabilities"][3] if physics and physics["logical_survival"] else None,
                    success_definition="both atoms retained and observed Z = 11",
                    approximation="reuse each draw's frozen CZ twice, absorbing leakage, ideal X, "
                                  + ("C/E Raman H" if pulses is not None else "ideal H"))
    return dict(result, fidelity=physics["fidelity"] if physics else None, xx=physics["xx"] if physics else None)
