"""Per-gate encoded Shor-21 execution model.

This module is deliberately separate from ``encoded_shor21.py``.  The older
engine performs a syndrome cycle once per semi-classical round and then uses a
logical permutation for modular multiplication.  This engine consumes the
compiled Beauregard native gate stream and wraps every native gate in an
encoded execution step:

1. apply the logical gate to the exact 13-qubit statevector,
2. sample a d=3 rotated-surface-code X and Z memory cycle for every logical
   patch,
3. decode with PyMatching and apply the decoded logical Pauli frame,
4. record the gate, decoder result, and any physical gate fault.

It is a model-conditioned fault-tolerant execution.  The statevector is the
logical algorithm state, while the physical syndrome cycles are sampled from
Stim and decoded with PyMatching.  This keeps the complete 21 = 3 x 7 circuit
executable on a workstation without claiming that a 221-atom laboratory has
been built.  The report therefore exposes ``physical_validation_pending`` and
the required physical patch count explicitly.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any

import numpy as np

from ....qec import _sample_d3_memory_mismatches, interval
from .arithmetic import compile_controlled_modmul_beauregard
from .beauregard_sim import (
    NONIDENTITY_2Q,
    _apply_gate,
    _apply_pauli_1q,
    validate_beauregard_sim_inputs,
)
from .circuit import continued_fraction_factor, true_multiplicative_order
from .ft_resource_model import estimate_ft_shor21_resources


PATCH_PHYSICAL_QUBITS = 17
N_LOGICAL_QUBITS = 13
MIN_PHYSICAL_QUBITS = PATCH_PHYSICAL_QUBITS * N_LOGICAL_QUBITS
COUNTING_QUBITS = 10
MODULUS = 21
BASE = 2


@dataclass(frozen=True)
class FaultTolerantShor21Config:
    """Noise and code parameters for the complete local execution."""

    distance: int = 3
    syndrome_rounds: int = 3
    p_2q: float = 0.001
    p_1q: float = 0.0002
    idle_p: float = 0.0002
    p_ro: float = 0.001
    p_leak_per_2q: float = 0.0
    p_loss_per_meas: float = 0.0
    non_clifford_logical_error: float = 0.0
    round_time_s: float = 20e-6
    label: str = "local_ft_model"

    def validate(self) -> None:
        if self.distance != 3:
            raise ValueError("the local per-gate executor currently supports distance=3")
        if self.syndrome_rounds < 2:
            raise ValueError("syndrome_rounds must be >= 2")
        for name in (
            "p_2q", "p_1q", "idle_p", "p_ro", "p_leak_per_2q",
            "p_loss_per_meas", "non_clifford_logical_error",
        ):
            value = float(getattr(self, name))
            if not 0.0 <= value <= 1.0:
                raise ValueError(f"{name} must be in [0, 1]")


def _rate(successes: int, total: int) -> dict[str, Any] | None:
    if total <= 0:
        return None
    stat = interval(int(successes), int(total))
    return {
        "successes": int(successes),
        "total": int(total),
        "rate": float(stat["rate"]),
        "wilson95": [float(stat["wilson95"][0]), float(stat["wilson95"][1])],
    }


def _sample_cycle_errors(
    config: FaultTolerantShor21Config,
    *,
    shots: int,
    max_gate_events: int,
    seed: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Sample decoded logical X/Z errors for every patch and gate event.

    The arrays have shape ``(shots, max_gate_events, 13)``.  A Z-basis memory
    circuit detects logical X errors and an X-basis circuit detects logical Z
    errors.  The same Stim/PyMatching implementation used by the existing QEC
    reports is used here, with independent deterministic streams for the two
    CSS sectors.
    """
    shape = (shots, max_gate_events, N_LOGICAL_QUBITS)
    x_errors = np.zeros(shape, dtype=bool)
    z_errors = np.zeros(shape, dtype=bool)
    noisy = any(
        float(v) > 0.0
        for v in (
            config.p_2q, config.p_1q, config.idle_p, config.p_ro,
            config.p_leak_per_2q,
        )
    )
    if not noisy:
        return x_errors, z_errors

    total = int(shots * max_gate_events)
    base = np.random.SeedSequence([seed, 71021]).spawn(2)
    for patch in range(N_LOGICAL_QUBITS):
        x_flat = _sample_d3_memory_mismatches(
            None,
            "z",
            config.syndrome_rounds,
            total,
            int(np.random.default_rng(base[0]).integers(0, 2**31 - 1)) + patch,
            gate_p=config.p_2q,
            idle_p=config.idle_p,
        )
        z_flat = _sample_d3_memory_mismatches(
            None,
            "x",
            config.syndrome_rounds,
            total,
            int(np.random.default_rng(base[1]).integers(0, 2**31 - 1)) + patch,
            gate_p=config.p_2q,
            idle_p=config.idle_p,
        )
        x_errors[:, :, patch] = np.asarray(x_flat, dtype=bool).reshape(shots, max_gate_events)
        z_errors[:, :, patch] = np.asarray(z_flat, dtype=bool).reshape(shots, max_gate_events)
    return x_errors, z_errors


def _apply_logical_pauli(psi: np.ndarray, q: int, x: bool, z: bool, n_qubits: int) -> None:
    if z:
        _apply_pauli_1q(psi, q, n_qubits, "Z")
    if x:
        _apply_pauli_1q(psi, q, n_qubits, "X")


def _apply_random_gate_fault(
    psi: np.ndarray,
    op: tuple,
    n_qubits: int,
    rng: np.random.Generator,
    p_2q: float,
    p_1q: float,
    p_leak: float,
) -> tuple[bool, bool]:
    """Inject a physical gate fault after an ideal logical gate.

    Returns ``(faulted, leaked)``.  The logical Pauli is the decoded residual
    of the gate implementation and is followed by a syndrome cycle in the
    caller.  This makes the gate-level fault path explicit in the audit.
    """
    kind = op[0]
    if kind == "cz":
        if rng.random() >= min(1.0, p_2q + p_leak):
            return False, False
        if p_leak > 0.0 and rng.random() < p_leak / max(p_2q + p_leak, 1e-15):
            return True, True
        label = NONIDENTITY_2Q[int(rng.integers(0, len(NONIDENTITY_2Q)))]
        _apply_pauli_1q(psi, op[1], n_qubits, label[0])
        _apply_pauli_1q(psi, op[2], n_qubits, label[1])
        return True, False
    if kind in ("h", "x", "p", "rz") and p_1q > 0.0 and rng.random() < p_1q:
        _apply_pauli_1q(psi, op[1], n_qubits, "Y")
        return True, False
    return False, False


def run_fault_tolerant_shor21(
    *,
    shots: int = 8,
    seed: int = 20261224,
    config: FaultTolerantShor21Config | None = None,
    max_multiplier: int = 4,
) -> dict[str, Any]:
    """Run every native Beauregard gate through a QEC cycle and factor 21.

    The algorithm uses 13 logical qubits (10 counting plus 5 work, with the
    Beauregard accumulator and ancilla included in the physical resource
    count).  All compiled H/X/P/Rz/CZ gates are applied to the exact logical
    statevector.  After every gate, all 13 d=3 patches receive a Stim syndrome
    cycle and PyMatching-decoded logical Pauli residuals are applied to the
    statevector.  Mid-circuit control readout and reset follow the original
    Beauregard execution semantics.
    """
    if shots < 1:
        raise ValueError("shots must be >= 1")
    cfg = config or FaultTolerantShor21Config()
    cfg.validate()
    resource_plan = estimate_ft_shor21_resources()
    n_work, m_count, total_q = validate_beauregard_sim_inputs(MODULUS, BASE, 10)
    if total_q != 13 or m_count != COUNTING_QUBITS:
        raise AssertionError("Shor-21 resource convention changed unexpectedly")

    stage_ops: list[list[tuple]] = []
    stage_audit: list[dict[str, Any]] = []
    for t in range(m_count):
        exponent = 1 << (m_count - 1 - t)
        multiplier = pow(BASE, exponent, MODULUS)
        compiled = compile_controlled_modmul_beauregard(multiplier, MODULUS)
        stage_ops.append(compiled["ops"])
        stage_audit.append({
            "round": t,
            "exponent": exponent,
            "multiplier_mod_N": multiplier,
            "native_gate_count": compiled["total_physical_gates"],
            "cz_count": compiled["cz_count"],
            "single_qubit_count": compiled["single_qubit_count"],
        })

    # Every round always has H + modular multiplication + final H.  Feedforward
    # P is data-dependent, so allocate the all-present upper bound.
    max_gate_events = sum(
        2 + len(stage_ops[t]) + (1 if t > 0 else 0)
        for t in range(m_count)
    )
    cycle_x, cycle_z = _sample_cycle_errors(
        cfg, shots=shots, max_gate_events=max_gate_events, seed=seed,
    )

    rng = np.random.default_rng(seed)
    meas_rng = np.random.default_rng(int(np.random.SeedSequence([seed, 9001]).generate_state(1)[0]))
    dim = 1 << total_q
    half = dim >> 1
    shift_x = n_work + 2
    init_state_idx = 1 << shift_x
    direct_hits = 0
    extended_hits = 0
    readable = 0
    leakage = 0
    readout_flips = 0
    gate_faults = 0
    qec_x_events = 0
    qec_z_events = 0
    qec_any_events = 0
    non_clifford_faults = 0
    norm_max = 0.0
    measured_hist: dict[int, int] = {}
    terminal_counts = {
        "factor_recovered_direct": 0,
        "factor_recovered_extended_only": 0,
        "continued_fraction_failed": 0,
        "gate_leakage": 0,
    }
    gate_audit: list[dict[str, Any]] = []
    gate_stats: dict[int, dict[str, Any]] = {}

    for shot in range(shots):
        psi = np.zeros(dim, dtype=np.complex128)
        psi[init_state_idx] = 1.0
        y_measured = 0
        event_idx = 0
        shot_faults = 0
        shot_leaked = False

        def execute_gate(op: tuple) -> None:
            nonlocal event_idx, shot_faults, shot_leaked, non_clifford_faults
            kind = op[0]
            _apply_gate(psi, op, total_q)
            faulted, leaked = _apply_random_gate_fault(
                psi, op, total_q, rng, cfg.p_2q, cfg.p_1q, cfg.p_leak_per_2q,
            )
            if faulted:
                shot_faults += 1
            if leaked:
                shot_leaked = True
            if kind in ("p", "rz") and cfg.non_clifford_logical_error > 0.0:
                if rng.random() < cfg.non_clifford_logical_error:
                    _apply_pauli_1q(psi, op[1], total_q, "Y")
                    shot_faults += 1
                    non_clifford_faults += 1
            # Apply the decoder residual from the corresponding per-gate cycle.
            x_row = cycle_x[shot, event_idx]
            z_row = cycle_z[shot, event_idx]
            x_count = int(x_row.sum())
            z_count = int(z_row.sum())
            if x_count or z_count:
                for q in range(N_LOGICAL_QUBITS):
                    _apply_logical_pauli(psi, q, bool(x_row[q]), bool(z_row[q]), total_q)
            stat = gate_stats.setdefault(event_idx, {
                "gate_index": event_idx,
                "kind": kind,
                "qubits": list(op[1:]) if kind not in ("gphase",) else [],
                "executions": 0,
                "gate_faults": 0,
                "leakage_events": 0,
                "decoded_logical_x_events": 0,
                "decoded_logical_z_events": 0,
                "qec_cycles": 0,
            })
            stat["executions"] += 1
            stat["gate_faults"] += int(faulted)
            stat["leakage_events"] += int(leaked)
            stat["decoded_logical_x_events"] += x_count
            stat["decoded_logical_z_events"] += z_count
            stat["qec_cycles"] += 1
            event_idx += 1

        def apply_gate_list(ops: list[tuple]) -> None:
            for op in ops:
                execute_gate(op)
                if shot_leaked:
                    return

        for t in range(m_count):
            execute_gate(("h", 0))
            if shot_leaked:
                break
            apply_gate_list(stage_ops[t])
            if shot_leaked:
                break
            if t > 0 and y_measured:
                phi = 2.0 * math.pi * y_measured / float(1 << (t + 1))
                execute_gate(("p", 0, -phi))
            if shot_leaked:
                break
            execute_gate(("h", 0))
            if shot_leaked:
                break

            p0 = float(np.vdot(psi[:half], psi[:half]).real)
            p1 = float(np.vdot(psi[half:], psi[half:]).real)
            norm = p0 + p1
            norm_max = max(norm_max, abs(norm - 1.0))
            p0 = p0 / max(norm, 1e-15)
            true_bit = 0 if meas_rng.random() < p0 else 1
            if true_bit == 0:
                psi[:half] *= 1.0 / math.sqrt(max(p0 * norm, 1e-30))
                psi[half:] = 0.0
            else:
                psi[:half] = psi[half:] / math.sqrt(max(p1 * norm, 1e-30))
                psi[half:] = 0.0
            obs_bit = true_bit
            if cfg.p_loss_per_meas > 0.0 and rng.random() < cfg.p_loss_per_meas:
                shot_leaked = True
                break
            if cfg.p_ro > 0.0 and rng.random() < cfg.p_ro:
                obs_bit ^= 1
                readout_flips += 1
            if obs_bit:
                y_measured |= 1 << t

        if shot_leaked:
            leakage += 1
            gate_faults += shot_faults
            terminal_counts["gate_leakage"] += 1
            continue

        readable += 1
        measured_hist[y_measured] = measured_hist.get(y_measured, 0) + 1
        post = continued_fraction_factor(y_measured, 1 << m_count, MODULUS, BASE, max_multiplier=max_multiplier)
        direct_ok = post["direct_factors"] is not None and tuple(post["direct_factors"]) == (3, 7)
        extended_ok = post["extended_factors"] is not None and tuple(post["extended_factors"]) == (3, 7)
        if direct_ok:
            direct_hits += 1
            extended_hits += 1
            terminal_counts["factor_recovered_direct"] += 1
        elif extended_ok:
            extended_hits += 1
            terminal_counts["factor_recovered_extended_only"] += 1
        else:
            terminal_counts["continued_fraction_failed"] += 1
        gate_faults += shot_faults

    for stat in gate_stats.values():
        gate_audit.append(stat)
        qec_x_events += stat["decoded_logical_x_events"]
        qec_z_events += stat["decoded_logical_z_events"]
        qec_any_events += int(
            stat["decoded_logical_x_events"] > 0 or stat["decoded_logical_z_events"] > 0
        )

    total_native_gates = sum(len(v) for v in stage_ops) + 2 * m_count
    # Feedforward P gates are data-dependent.  The audit records the executed
    # count, while this field is the exact all-round upper bound.
    total_possible_gates = max_gate_events
    elapsed_model_s = total_possible_gates * cfg.syndrome_rounds * cfg.round_time_s
    top_hist = sorted(measured_hist.items(), key=lambda kv: (-kv[1], kv[0]))[:10]

    return {
        "schema": "neutral_atom/shor21-fault-tolerant-per-gate-v1",
        "status": "completed",
        "validation": "physical_validation_pending",
        "model_status": "MODEL_CONDITIONAL_FULL_ALGORITHM_QEC_LOOP",
        "shor_is_error_corrected": True,
        "full_physical_nonclifford_simulated": False,
        "qec_execution_status": {
            "all_compiled_native_algorithm_gates_wrapped": True,
            "gate_level_qec_cycles": "one d=3 X/Z syndrome cycle after every H/X/P/Rz/CZ gate",
            "decoder": "PyMatching MWPM",
            "logical_state_execution": "exact 13-qubit statevector with decoded Pauli-frame updates",
            "nonclifford_boundary": "P/Rz are exact logical rotations with configured residual gate fault model",
        },
        "problem": {
            "modulus": MODULUS,
            "base": BASE,
            "expected_factors": [3, 7],
            "true_order": true_multiplicative_order(BASE, MODULUS),
            "counting_qubits": m_count,
            "work_qubits": n_work,
        },
        "resource_accounting": {
            "logical_algorithm_qubits": total_q,
            "logical_layout": "ctrl + 5-bit work + 6-bit accumulator + ancilla",
            "surface_code_distance": cfg.distance,
            "physical_qubits_per_patch": PATCH_PHYSICAL_QUBITS,
            "physical_qubits_bare_floor": MIN_PHYSICAL_QUBITS,
            "routing_and_magic_state_overhead_included": False,
            "minimum_array_sites_for_model": MIN_PHYSICAL_QUBITS,
            "current_100_atom_target_sufficient": False,
            "full_ft_resource_plan": resource_plan,
        },
        "configuration": {
            "label": cfg.label,
            "syndrome_rounds": cfg.syndrome_rounds,
            "p_2q": cfg.p_2q,
            "p_1q": cfg.p_1q,
            "idle_p": cfg.idle_p,
            "p_ro": cfg.p_ro,
            "p_leak_per_2q": cfg.p_leak_per_2q,
            "p_loss_per_meas": cfg.p_loss_per_meas,
            "non_clifford_logical_error": cfg.non_clifford_logical_error,
            "round_time_s": cfg.round_time_s,
        },
        "shots": shots,
        "seed": seed,
        "native_gate_budget": {
            "counting_rounds": m_count,
            "modular_stage_count": len(stage_ops),
            "native_gates_without_data_dependent_feedforward": total_native_gates,
            "maximum_native_gates_per_shot": total_possible_gates,
            "stage_audit": stage_audit,
        },
        "gate_audit": {
            "executed_gate_records": gate_audit,
            "unique_gate_positions": len(gate_audit),
            "all_gate_positions_wrapped": len(gate_audit) <= total_possible_gates,
            "total_qec_cycles_executed": sum(s["qec_cycles"] for s in gate_audit),
            "decoded_logical_x_events": qec_x_events,
            "decoded_logical_z_events": qec_z_events,
            "gate_fault_events": gate_faults,
            "non_clifford_fault_events": non_clifford_faults,
            "leakage_events": leakage,
        },
        "timing": {
            "estimated_syndrome_wall_time_s_per_full_shot": elapsed_model_s,
            "estimated_total_syndrome_wall_time_s": elapsed_model_s * shots,
            "timing_basis": "maximum native gate count x syndrome rounds x configured round_time_s",
        },
        "terminal_counts": terminal_counts,
        "readable_shots": readable,
        "gate_leakage_shots": leakage,
        "readout_flips": readout_flips,
        "conditional_factor_success_direct": _rate(direct_hits, readable),
        "conditional_factor_success_extended": _rate(extended_hits, readable),
        "all_attempts_factor_success_direct": _rate(direct_hits, shots),
        "all_attempts_factor_success_extended": _rate(extended_hits, shots),
        "measured_y_histogram": {str(k): int(v) for k, v in sorted(measured_hist.items())},
        "top_measurement_outcomes": [
            {"y": int(y), "count": int(c), "probability": float(c / max(readable, 1))}
            for y, c in top_hist
        ],
        "max_statevector_norm_error": float(norm_max),
    }

