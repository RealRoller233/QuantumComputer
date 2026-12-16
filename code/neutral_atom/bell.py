"""Two-atom Bell reference experiment with a per-attempt audit trail."""
import csv

import numpy as np

from .io import write
from .qec import interval

H = np.array([[1., 1.], [1., -1.]]) / np.sqrt(2.)
I = np.eye(2)
CZ = np.diag([1., 1., 1., -1.])
PLUS = np.array([1., 0., 0., 1.]) / np.sqrt(2.)


def channel_operators(record):
    pairs = np.asarray(record["kraus"], dtype=float)
    operators = pairs[..., 0] + 1j * pairs[..., 1]
    norm = sum(k.conj().T @ k for k in operators)
    if not np.allclose(norm, np.eye(4), atol=1e-9, rtol=0):
        raise ValueError("Bell Kraus channel must be trace preserving")
    return operators


def evolve(schedule, ids, p, channel=None, logical_block=None):
    rho = np.diag([1., 0., 0., 0.])
    operators = channel_operators(channel) if channel is not None else None
    trace = []
    for event in schedule:
        kind = event["kind"]
        if kind == "h":
            q = ids.index(event["atom_ids"][0])
            op = np.kron(H, I) if q == 0 else np.kron(I, H)
        elif kind == "cz":
            op = CZ
        else:
            continue
        if kind == "cz" and logical_block is not None:
            if logical_block.ndim == 3:
                rho = np.mean(logical_block @ rho @ logical_block.conj().transpose(0,2,1),axis=0)
            else:
                rho = logical_block @ rho @ logical_block.conj().T
        elif kind == "cz" and operators is not None:
            rho = sum(k @ rho @ k.conj().T for k in operators)
        else:
            rho = op @ rho @ op.T
        if kind == "cz" and operators is None and logical_block is None:
            # Equal mixture over 15 nonidentity two-qubit Paulis with total mass p.
            rho = (1 - 16*p/15)*rho + (4*p/15)*np.eye(4)
        trace.append(dict(event_id=event["event_id"], rho_real=rho.real.tolist(), rho_imag=rho.imag.tolist()))
    survival = float(np.clip(np.trace(rho).real,0,1))
    rho = rho/np.trace(rho).real if survival else rho
    x = np.array([[0., 1.], [1., 0.]])
    return rho, dict(trace=trace, logical_survival=survival, fidelity=float((PLUS @ rho @ PLUS).real),
                     xx=float(np.trace(rho @ np.kron(x,x)).real),
                     probabilities=np.diag(rho).real.tolist())


def measure(root, data, schedule, p, logical_block=None, transport_draws=None):
    config = data["bell"]
    ids = data["gate"]["atom_ids"]
    arrived = data["arrival"]["success"]
    physics = None
    per_pair = {}
    if arrived and (logical_block is None or logical_block.size):
        rho, physics = evolve(schedule, ids, p, data["gate"].get("bell_channel"), logical_block)
        probs = np.maximum(0., np.diag(rho).real)
        if probs.sum():
            probs /= probs.sum()
        write(root/"L5"/"bell_state.json", physics)
    out = root/"L5"
    out.mkdir(exist_ok=True)
    rng = np.random.default_rng(data["precision"]["seed"])
    n = data["precision"]["shots"]
    counts = {k:0 for k in ("load_failed","rearrangement_failed","transport_loss",
                             "readout_loss","correct_parity","wrong_parity")}
    if logical_block is not None:
        counts["gate_leakage"] = 0
    if transport_draws is not None:
        eligible = np.flatnonzero(transport_draws["initially_bound"].all(axis=1))
        if not len(eligible):
            raise ValueError("no initially bound pair; cannot estimate conditional transport")
        retained_indices = np.flatnonzero(transport_draws["retained"].all(axis=1))
        for draw, block in zip(retained_indices, logical_block, strict=True):
            _, stats = evolve(schedule, ids, p, logical_block=block)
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
        writer.writerow(headers)
        for i in range(n):
            draw_values = uniforms[i] if uniforms is not None else None
            loaded = (rng.random(2) if draw_values is None else draw_values[:2]) < config["load_per_atom"]
            moved = readable = ()
            truth = result = ""
            draw = ""
            if not all(loaded):
                status = "load_failed"
            elif not arrived:
                status = "rearrangement_failed"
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
                if not all(moved):
                    status = "transport_loss"
                elif logical_block is not None and (rng.random() if draw_values is None else draw_values[3]) >= survival:
                    status = "gate_leakage"
                else:
                    read_draw = rng.random(2) if draw_values is None else draw_values[4:6]
                    readable = read_draw < config["readout_survival_per_atom"]
                    if not all(readable):
                        status = "readout_loss"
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
                        observed[result] += 1
                        status = "correct_parity" if result in ("00","11") else "wrong_parity"
            counts[status] += 1
            masks = ["".join(str(int(v)) for v in mask) for mask in (loaded,moved,readable)]
            row = [i+1,*masks,truth,result,status]
            if transport_draws is not None:
                row.append(draw)
            writer.writerow(row)
    valid = sum(observed.values())
    correct = counts["correct_parity"]
    return dict(attempts=n, terminal_counts=counts, observed_z=observed,
                full_process_success_rate=correct/n,
                full_success=success_interval(correct,n),
                conditional_success=success_interval(correct,valid) if valid else None,
                logical_survival=physics["logical_survival"] if physics else None,
                fidelity=physics["fidelity"] if physics else None,
                xx=physics["xx"] if physics else None,
                success_definition="both atoms retained and observed Z parity even")


def success_interval(correct, total):
    stats = interval(correct,total)
    return dict(successes=correct,total=total,rate=stats["rate"],wilson95=stats["wilson95"])
