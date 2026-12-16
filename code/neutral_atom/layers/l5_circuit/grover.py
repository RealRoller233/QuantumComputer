"""One Grover iteration with a CZ oracle marking |11>."""

import numpy as np

from .bell import BASIS, CONTROL_H, CZ, TARGET_H, X, pack_complex


def run_grover(apply_cz=None):
    """Return stage states, with an injectable logical CZ at both gate events."""
    if apply_cz is None:
        def apply_cz(_event, state):
            return CZ @ state

    h_both = TARGET_H @ CONTROL_H
    x_both = np.kron(X, X)
    start = np.array([1, 0, 0, 0], dtype=complex)
    uniform = h_both @ start
    marked = apply_cz("oracle", uniform)
    diffusion_input = x_both @ h_both @ marked
    amplified = -h_both @ x_both @ apply_cz("diffusion", diffusion_input)
    return {"initialize": start, "uniform": uniform, "oracle": marked, "diffusion": amplified}


def ideal_report():
    stages = run_grover()
    probabilities = {name: (np.abs(state) ** 2).tolist() for name, state in stages.items()}
    marked_probability = probabilities["diffusion"][BASIS.index("11")]
    return {"status": "ideal_reference_passed" if marked_probability >= 0.999 else "failed",
            "validation": "physical_validation_pending", "scope": "ideal_statevector",
            "basis_order": BASIS, "marked_state": "11", "grover_iterations": 1,
            "gate_sequence": {"uniform": ["H(q0)", "H(q1)"], "oracle": ["CZ"],
                              "diffusion": ["H(q0)", "H(q1)", "X(q0)", "X(q1)", "CZ",
                                            "X(q0)", "X(q1)", "H(q0)", "H(q1)"]},
            "diffusion_global_phase": -1, "probabilities": probabilities,
            "statevectors": {name: pack_complex(state) for name, state in stages.items()},
            "marked_probability": marked_probability}


def channel_state(block, schedule, ids, pulses=None):
    """Keep each draw paired across both CZs. Leakage is absorbing between gates."""
    blocks = np.asarray(block, dtype=complex).reshape(-1, 4, 4)
    vectors = np.zeros((len(blocks), 4), dtype=complex)
    vectors[:, 0] = 1.
    count = 0
    for event in schedule:
        kind = event["kind"]
        if kind == "cz":
            if event["atom_ids"] != ids:
                raise ValueError("CZ atom order mismatch")
            vectors = np.einsum("bij,bj->bi", blocks, vectors)
            count += 1
        elif kind in ("h", "x"):
            if kind == "h" and pulses is not None:
                vectors = np.einsum("bij,bj->bi", pulses[event["event_id"]], vectors)
                continue
            slot = ids.index(event["atom_ids"][0])
            op = (CONTROL_H, TARGET_H)[slot] if kind == "h" else (
                np.kron(X, np.eye(2)) if slot == 0 else np.kron(np.eye(2), X))
            vectors = vectors @ op.T
        elif kind not in ("load", "move", "hold", "readout"):
            raise ValueError("unrecognized Grover operation")
    if count != 2:
        raise ValueError("one Grover iteration requires two CZ events")
    rho = vectors.T @ vectors.conj() / len(vectors)
    survival = float(np.trace(rho).real)
    if survival > 1 + 1e-9:
        raise ValueError("Grover branch increases probability")
    if survival:
        rho /= survival
    return rho, dict(logical_survival=min(1., survival), probabilities=np.diag(rho).real.tolist(),
                     rho_real=rho.real.tolist(), rho_imag=rho.imag.tolist())


def control_sequence(schedule):
    """Alternative experiment on the same prepared pair, not gates following Bell."""
    if not any(event["kind"] == "cz" for event in schedule):
        return schedule
    prefix = schedule[:-2]
    cz = prefix[-1]
    pair = cz["atom_ids"]
    time = cz["start_s"] + cz["duration_s"]
    for index, kind in enumerate(("h", "h", "x", "x", "cz", "x", "x", "h", "h")):
        if kind == "cz":
            event = dict(cz, event_id="grover-cz-002", source="frozen reuse of " + cz["event_id"])
        else:
            slot = (index if index < 4 else index-5) % 2
            source = schedule[-2].get("source", "ideal H") if kind == "h" else "ideal X, assumed H duration"
            event = dict(schedule[-2], event_id=f"grover-{kind}-{index}", kind=kind,
                         atom_ids=[pair[slot]], source=source)
        prefix.append(dict(event, start_s=time))
        time += event["duration_s"]
    return [*prefix, dict(schedule[-1], start_s=time)]
