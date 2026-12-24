"""True gate-by-gate native 1Q+CZ Beauregard (2n+3 qubit) Shor simulator.

Executes the compiled native 1Q+CZ gate sequences from arithmetic.compile_controlled_modmul_beauregard()
directly on the full 2^(2n+3) statevector (11 qubits for N=15, 13 qubits for N=21, 15 qubits up to N=63)
using Griffiths-Niu semi-classical measurement feedback on the single reused control qubit.

No permutation oracle shortcut and no aggregate gate-budget surrogate are used here:
every single native H, X, P, Rz, and CZ gate in the Beauregard circuit is applied to the statevector.
"""
from __future__ import annotations

import cmath
import math

import numpy as np

from ....qec import interval
from .arithmetic import compile_controlled_modmul_beauregard, compile_shor_gate_budget
from .circuit import (
    continued_fraction_factor,
    true_multiplicative_order,
)
from .semiclassical import _estimate_random_baseline_mc, semiclassical_exact_distribution

INV_SQRT2 = 1.0 / math.sqrt(2.0)
MAX_BEAUREGARD_SIM_MODULUS = 63
MAX_BEAUREGARD_SIM_QUBITS = 15  # 2*6 + 3 = 15 (512 KiB statevector)

NONIDENTITY_2Q = [a + b for a in "IXYZ" for b in "IXYZ" if a + b != "II"]


def validate_beauregard_sim_inputs(N: int, a: int, m: int | None = None) -> tuple[int, int, int]:
    """Validate inputs for true gate-by-gate 2n+3 qubit Beauregard simulation."""
    if type(N) is not int or N < 15 or N % 2 == 0:
        raise ValueError("N must be an odd composite integer >= 15")
    if N > MAX_BEAUREGARD_SIM_MODULUS:
        raise ValueError(
            f"modulus N={N} exceeds gate-by-gate Beauregard cap ({MAX_BEAUREGARD_SIM_MODULUS}); "
            "use semiclassical_qft for larger moduli up to 4095"
        )
    if all(N % d != 0 for d in range(3, math.isqrt(N) + 1, 2)):
        raise ValueError(f"modulus N={N} is prime; Shor factoring requires an odd composite integer")
    if type(a) is not int or not (2 <= a < N) or math.gcd(a, N) != 1:
        raise ValueError(f"base a={a} must satisfy 2 <= a < {N} and gcd(a, N) = 1")
    n_work = N.bit_length()
    total_q = 2 * n_work + 3
    if total_q > MAX_BEAUREGARD_SIM_QUBITS:
        raise ValueError(f"Beauregard total qubits {total_q} exceeds cap {MAX_BEAUREGARD_SIM_QUBITS}")
    m_count = 2 * n_work if m is None else int(m)
    if m_count < 4 or m_count > 16:
        raise ValueError("counting_qubits must be in [4, 16] for gate-by-gate Beauregard simulation")
    return n_work, m_count, total_q


def _apply_pauli_1q(psi: np.ndarray, q: int, n_qubits: int, pauli: str) -> None:
    if pauli == "I":
        return
    stride = 1 << (n_qubits - 1 - q)
    v = psi.reshape(-1, 2, stride)
    if pauli == "X":
        tmp = v[:, 0, :].copy()
        v[:, 0, :] = v[:, 1, :]
        v[:, 1, :] = tmp
    elif pauli == "Y":
        tmp = v[:, 0, :].copy()
        v[:, 0, :] = -1j * v[:, 1, :]
        v[:, 1, :] = 1j * tmp
    elif pauli == "Z":
        v[:, 1, :] *= -1.0


def _apply_gate(psi: np.ndarray, op: tuple, n_qubits: int) -> None:
    """Apply one native 1Q, CZ, or global-phase op in-place on a 1D complex128 statevector."""
    kind = op[0]
    if kind == "gphase":
        psi *= cmath.exp(1j * op[1])
        return
    if kind == "cz":
        q0, q1 = op[1], op[2]
        if q0 > q1:
            q0, q1 = q1, q0
        v = psi.reshape(-1, 2, 1 << (q1 - q0 - 1), 2, 1 << (n_qubits - 1 - q1))
        v[:, 1, :, 1, :] *= -1.0
        return
    q = op[1]
    v = psi.reshape(-1, 2, 1 << (n_qubits - 1 - q))
    if kind == "p":
        v[:, 1, :] *= cmath.exp(1j * op[2])
    elif kind == "rz":
        c = cmath.exp(0.5j * op[2])
        v[:, 0, :] *= c.conjugate()
        v[:, 1, :] *= c
    elif kind == "h":
        a = v[:, 0, :].copy()
        b = v[:, 1, :]
        v[:, 0, :] = (a + b) * INV_SQRT2
        v[:, 1, :] = (a - b) * INV_SQRT2
    elif kind == "x":
        tmp = v[:, 0, :].copy()
        v[:, 0, :] = v[:, 1, :]
        v[:, 1, :] = tmp
    else:
        raise ValueError(f"unsupported native op: {op}")


def apply_native_ops(
    psi: np.ndarray,
    ops: list[tuple],
    n_qubits: int,
    *,
    rng: np.random.Generator | None = None,
    p_cz_leak: float = 0.0,
    cz_pauli_15: np.ndarray | None = None,
    p_1q_y: float = 0.0,
) -> tuple[bool, bool, int, int]:
    """Execute a native 1Q+CZ op list gate-by-gate, with optional exact per-gate noise.

    Returns (leaked, had_gate_fault, cz_executed, one_q_executed).
    Uses geometric-jump Bernoulli sampling for fault indices, which is mathematically
    identical to independent per-gate Bernoulli trials while keeping clean gates fast.
    """
    if rng is None or (p_cz_leak <= 0.0 and (cz_pauli_15 is None or float(np.sum(cz_pauli_15)) <= 0.0) and p_1q_y <= 0.0):
        cz_cnt = 0
        one_q_cnt = 0
        for op in ops:
            _apply_gate(psi, op, n_qubits)
            if op[0] == "cz":
                cz_cnt += 1
            elif op[0] != "gphase":
                one_q_cnt += 1
        return False, False, cz_cnt, one_q_cnt

    p_pauli_tot = float(np.sum(cz_pauli_15)) if cz_pauli_15 is not None else 0.0
    p_cz_any = min(1.0, p_cz_leak + p_pauli_tot)
    pauli_cdf = (np.cumsum(cz_pauli_15) / p_pauli_tot) if p_pauli_tot > 0.0 else None

    next_cz_fault = int(rng.geometric(p_cz_any)) if p_cz_any > 0.0 else -1
    next_1q_fault = int(rng.geometric(p_1q_y)) if p_1q_y > 0.0 else -1

    cz_cnt = 0
    one_q_cnt = 0
    had_fault = False

    for op in ops:
        _apply_gate(psi, op, n_qubits)
        if op[0] == "cz":
            cz_cnt += 1
            if cz_cnt == next_cz_fault:
                u = float(rng.random()) * p_cz_any
                if u < p_cz_leak:
                    return True, True, cz_cnt, one_q_cnt
                had_fault = True
                if pauli_cdf is not None:
                    p_idx = int(np.searchsorted(pauli_cdf, float(rng.random()), side="right"))
                    p_idx = min(p_idx, len(NONIDENTITY_2Q) - 1)
                    label = NONIDENTITY_2Q[p_idx]
                    _apply_pauli_1q(psi, op[1], n_qubits, label[0])
                    _apply_pauli_1q(psi, op[2], n_qubits, label[1])
                next_cz_fault = cz_cnt + int(rng.geometric(p_cz_any))
        elif op[0] != "gphase":
            one_q_cnt += 1
            if one_q_cnt == next_1q_fault:
                had_fault = True
                _apply_pauli_1q(psi, op[1], n_qubits, "Y")
                next_1q_fault = one_q_cnt + int(rng.geometric(p_1q_y))

    return False, had_fault, cz_cnt, one_q_cnt


def verify_beauregard_stage_unitary(
    a_mult: int,
    N: int,
    *,
    test_inputs: list[int] | None = None,
) -> dict:
    """Verify compiled 2n+3 native 1Q+CZ controlled-U_{a_mult} mod N on computational basis states.

    Checks both ctrl=0 (identity) and ctrl=1 (|y>|0>|0> -> |(a_mult*y) mod N>|0>|0>),
    returning maximum amplitude error and ancilla/accumulator residual norm.
    """
    n_work = N.bit_length()
    compiled = compile_controlled_modmul_beauregard(a_mult, N)
    ops = compiled["ops"]
    total_q = compiled["total_qubits"]
    shift_x = n_work + 2  # b has n+1 bits, anc has 1 bit -> n+2 low bits

    if test_inputs is None:
        test_inputs = sorted({0, 1, 2, N - 1, min(N - 1, N // 2)})

    max_err = 0.0
    max_anc_leak = 0.0
    dim = 1 << total_q

    for ctrl_val in (0, 1):
        for y in test_inputs:
            psi = np.zeros(dim, dtype=np.complex128)
            in_idx = (ctrl_val << (total_q - 1)) | (y << shift_x)
            psi[in_idx] = 1.0
            apply_native_ops(psi, ops, total_q)

            expected_y = (a_mult * y) % N if (ctrl_val == 1 and y < N) else y
            exp_idx = (ctrl_val << (total_q - 1)) | (expected_y << shift_x)
            amp = psi[exp_idx]
            err = abs(amp - 1.0)
            # Residual probability outside exact |ctrl, expected_y, b=0, anc=0>
            anc_leak = float(max(0.0, 1.0 - abs(amp) ** 2))
            max_err = max(max_err, float(err))
            max_anc_leak = max(max_anc_leak, anc_leak)

    return dict(
        modulus=N,
        multiplier=a_mult % N,
        total_qubits=total_q,
        cz_count=compiled["cz_count"],
        single_qubit_count=compiled["single_qubit_count"],
        tested_inputs=test_inputs,
        max_amplitude_error=max_err,
        max_ancilla_residual_probability=max_anc_leak,
        passed=(max_err < 1e-10 and max_anc_leak < 1e-10),
    )


def _rate_record(successes: int, total: int) -> dict | None:
    if total == 0:
        return None
    stat = interval(successes, total)
    return dict(successes=successes, total=total, rate=stat["rate"], wilson95=stat["wilson95"])


def run_beauregard_gate_by_gate(
    N: int = 21,
    a: int = 2,
    m: int | None = None,
    *,
    noise_profile: dict | None = None,
    noise_scope: str = "ideal",
    shots: int = 60,
    seed: int = 42,
    max_multiplier: int = 4,
) -> dict:
    """Run true gate-by-gate native 1Q+CZ Beauregard (2n+3 qubit) Shor trajectories.

    Every compiled H, X, P, Rz, and CZ gate is physically applied to the 2^(2n+3) statevector
    with Griffiths-Niu semi-classical measurement feedback on qubit 0.
    """
    n_work, m_count, total_q = validate_beauregard_sim_inputs(N, a, m)
    if shots < 1:
        raise ValueError("shots must be >= 1")
    if noise_scope != "ideal" and noise_profile is None:
        raise ValueError(f"noise_scope={noise_scope} requires noise_profile")

    Q = 1 << m_count
    dim = 1 << total_q
    half = dim >> 1
    shift_x = n_work + 2
    init_state_idx = 1 << shift_x  # |ctrl=0, x=1, b=0, anc=0>

    # Compile every distinct multiplier stage once into native 1Q+CZ ops
    stage_ops_list: list[list[tuple]] = []
    stage_cache: dict[int, list[tuple]] = {}
    stage_audit: list[dict] = []
    for t in range(m_count):
        exponent = 1 << (m_count - 1 - t)
        a_pow = pow(a, exponent, N)
        if a_pow not in stage_cache:
            compiled = compile_controlled_modmul_beauregard(a_pow, N)
            stage_cache[a_pow] = compiled["ops"]
        stage_ops_list.append(stage_cache[a_pow])
        stage_audit.append(dict(control_qubit=t, bit_weight=m_count - 1 - t, exponent=exponent, multiplier_mod_N=a_pow))

    gate_budget = compile_shor_gate_budget(N, a, m_count)
    baseline = _estimate_random_baseline_mc(N, a, m_count, max_multiplier=max_multiplier)
    exact_probs = semiclassical_exact_distribution(N, a, m_count) if m_count <= 12 else None

    # Noise parameters (if noisy)
    is_noisy = noise_scope != "ideal" and noise_profile is not None
    if is_noisy:
        loading = noise_profile["loading"]
        rearr = noise_profile["rearrangement"]
        trans = noise_profile["transport"]
        cz_info = noise_profile["cz_gate"]
        one_q_info = noise_profile["single_qubit_gate"]
        ro = noise_profile["readout"]

        l2_conn = bool(loading.get("connected", False))
        l3_rearr_conn = bool(rearr.get("connected", False))
        l3_trans_conn = bool(trans.get("connected", True))
        l4_1q_conn = bool(one_q_info.get("connected", False))
        l5_ro_conn = bool(ro.get("connected", True))

        p_load = float(loading["p_load"]) if l2_conn else None
        res_sites = int(loading["reservoir_sites"]) if l2_conn else None
        p_rearr_fail = float(rearr["failure_rate"]) if l3_rearr_conn else None
        p_bound = float(trans["per_atom_initially_bound"]) if l3_trans_conn else 1.0
        p_ret = float(trans["per_atom_conditional_retention"]) if l3_trans_conn else 1.0
        p_cz_leak = float(cz_info["leakage_probability"])
        cz_pauli_15 = np.asarray(cz_info["conditional_pauli_15"], dtype=float)
        p_1q_y = float(one_q_info["y_error_probability"]) if l4_1q_conn else 0.0
        r_dark = float(ro["dark_survival_per_atom"]) if l5_ro_conn else 1.0
        r_bright = float(ro["bright_survival_per_atom"]) if l5_ro_conn else 1.0
        p01 = float(ro["flip_0_to_1"]) if l5_ro_conn else 0.0
        p10 = float(ro["flip_1_to_0"]) if l5_ro_conn else 0.0
    else:
        l2_conn = l3_rearr_conn = l3_trans_conn = l4_1q_conn = l5_ro_conn = False
        p_load = res_sites = p_rearr_fail = None
        p_bound = p_ret = r_dark = r_bright = 1.0
        p_cz_leak = p_1q_y = p01 = p10 = 0.0
        cz_pauli_15 = None

    # Pre-check ancilla/accumulator uncomputation on the first non-trivial stage (ideal sanity audit)
    first_mult = next((st["multiplier_mod_N"] for st in stage_audit if st["multiplier_mod_N"] != 1), 1)
    unitary_check = verify_beauregard_stage_unitary(first_mult, N, test_inputs=[1, min(2, N - 1)])

    rng = np.random.default_rng(seed)
    counts = dict(
        loading_insufficient=0,
        rearrangement_failed=0,
        transport_initially_unbound=0,
        transport_loss=0,
        gate_leakage=0,
        readout_loss=0,
        gate_error=0,
        readout_error=0,
        continued_fraction_failed=0,
        factor_recovered=0,
    )
    observed_hist = np.zeros(Q, dtype=int)
    attempts_rows: list[dict] = []
    layout_ready = 0
    readable = 0
    direct_order_hits = 0
    direct_factor_hits = 0
    ext_factor_hits = 0
    shots_with_gate_fault = 0
    shots_with_readout_flip = 0
    max_anc_leak_ideal = 0.0
    total_cz_executed = 0
    total_1q_executed = 0

    for shot_idx in range(shots):
        # 1. L2 Loading
        if l2_conn and p_load is not None and res_sites is not None:
            loaded = int(rng.binomial(res_sites, p_load))
            if loaded < total_q:
                counts["loading_insufficient"] += 1
                attempts_rows.append(dict(
                    attempt=shot_idx, measured_bits="", measured_y="", convergent_r="",
                    direct_factors="", extended_factors="", had_gate_fault=0, had_readout_flip=0,
                    terminal_status="loading_insufficient",
                ))
                continue

        # 2. L3 Geometric Rearrangement
        if l3_rearr_conn and p_rearr_fail is not None and rng.random() < p_rearr_fail:
            counts["rearrangement_failed"] += 1
            attempts_rows.append(dict(
                attempt=shot_idx, measured_bits="", measured_y="", convergent_r="",
                direct_factors="", extended_factors="", had_gate_fault=0, had_readout_flip=0,
                terminal_status="rearrangement_failed",
            ))
            continue

        layout_ready += 1

        # 3. L3 Transport (across 2n+3 physical Beauregard atoms)
        if is_noisy and l3_trans_conn:
            if rng.random() >= (p_bound ** total_q):
                counts["transport_initially_unbound"] += 1
                attempts_rows.append(dict(
                    attempt=shot_idx, measured_bits="", measured_y="", convergent_r="",
                    direct_factors="", extended_factors="", had_gate_fault=0, had_readout_flip=0,
                    terminal_status="transport_initially_unbound",
                ))
                continue
            if rng.random() >= (p_ret ** total_q):
                counts["transport_loss"] += 1
                attempts_rows.append(dict(
                    attempt=shot_idx, measured_bits="", measured_y="", convergent_r="",
                    direct_factors="", extended_factors="", had_gate_fault=0, had_readout_flip=0,
                    terminal_status="transport_loss",
                ))
                continue

        # 4. Gate-by-gate 2^(2n+3) Beauregard execution across m semi-classical rounds
        psi = np.zeros(dim, dtype=np.complex128)
        psi[init_state_idx] = 1.0
        y_measured = 0
        had_gate_fault = False
        had_ro_flip = False
        leaked = False
        ro_lost = False

        for t in range(m_count):
            # H on reused control qubit 0
            lk, gf, cz_e, q1_e = apply_native_ops(
                psi, [("h", 0)], total_q,
                rng=rng if is_noisy else None,
                p_cz_leak=0.0, cz_pauli_15=None, p_1q_y=p_1q_y if is_noisy else 0.0,
            )
            total_1q_executed += q1_e
            if gf:
                had_gate_fault = True

            # Controlled-U_{a^(2^(m-1-t)) mod N} gate-by-gate!
            lk, gf, cz_e, q1_e = apply_native_ops(
                psi, stage_ops_list[t], total_q,
                rng=rng if is_noisy else None,
                p_cz_leak=p_cz_leak if is_noisy else 0.0,
                cz_pauli_15=cz_pauli_15 if is_noisy else None,
                p_1q_y=p_1q_y if is_noisy else 0.0,
            )
            total_cz_executed += cz_e
            total_1q_executed += q1_e
            if gf:
                had_gate_fault = True
            if lk:
                leaked = True
                break

            # Classical feed-forward phase P(-phi) + final H on ctrl=0
            round_end_ops: list[tuple] = []
            if t > 0 and y_measured != 0:
                phi = 2.0 * math.pi * (y_measured / float(1 << (t + 1)))
                round_end_ops.append(("p", 0, -phi))
            round_end_ops.append(("h", 0))
            lk, gf, cz_e, q1_e = apply_native_ops(
                psi, round_end_ops, total_q,
                rng=rng if is_noisy else None,
                p_cz_leak=0.0, cz_pauli_15=None, p_1q_y=p_1q_y if is_noisy else 0.0,
            )
            total_1q_executed += q1_e
            if gf:
                had_gate_fault = True

            # Projective measurement on ctrl=0
            p0 = float(np.vdot(psi[:half], psi[:half]).real)
            p1 = float(np.vdot(psi[half:], psi[half:]).real)
            norm = p0 + p1
            p0 = p0 / norm if norm > 0 else 0.5
            true_bit = 0 if rng.random() < p0 else 1

            # Collapse + reset ctrl=0 back to |0>
            if true_bit == 0:
                scale = 1.0 / math.sqrt(max(p0 * norm, 1e-30))
                psi[:half] *= scale
                psi[half:] = 0.0
            else:
                scale = 1.0 / math.sqrt(max(p1 * norm, 1e-30))
                psi[:half] = psi[half:] * scale
                psi[half:] = 0.0

            # Mid-circuit L5 readout survival & flip on ctrl=0
            obs_bit = true_bit
            if is_noisy and l5_ro_conn:
                surv = r_bright if true_bit == 1 else r_dark
                if rng.random() >= surv:
                    ro_lost = True
                    break
                p_flip = p10 if true_bit == 1 else p01
                if rng.random() < p_flip:
                    obs_bit = 1 - true_bit
                    had_ro_flip = True

            if obs_bit == 1:
                y_measured |= (1 << t)

        if leaked:
            counts["gate_leakage"] += 1
            if had_gate_fault:
                shots_with_gate_fault += 1
            attempts_rows.append(dict(
                attempt=shot_idx, measured_bits="", measured_y="", convergent_r="",
                direct_factors="", extended_factors="", had_gate_fault=1, had_readout_flip=0,
                terminal_status="gate_leakage",
            ))
            continue

        if ro_lost:
            counts["readout_loss"] += 1
            if had_gate_fault:
                shots_with_gate_fault += 1
            if had_ro_flip:
                shots_with_readout_flip += 1
            attempts_rows.append(dict(
                attempt=shot_idx, measured_bits="", measured_y="", convergent_r="",
                direct_factors="", extended_factors="", had_gate_fault=int(had_gate_fault),
                had_readout_flip=int(had_ro_flip), terminal_status="readout_loss",
            ))
            continue

        # Check ancilla/accumulator residual norm on clean shots
        if not is_noisy:
            # All nonzero amplitudes should have low (n+2) bits == 0 (b=0, anc=0)
            reshaped = psi[:half].reshape(1 << n_work, 1 << shift_x)
            clean_prob = float(np.sum(np.abs(reshaped[:, 0]) ** 2))
            max_anc_leak_ideal = max(max_anc_leak_ideal, max(0.0, 1.0 - clean_prob))

        readable += 1
        if had_gate_fault:
            shots_with_gate_fault += 1
        if had_ro_flip:
            shots_with_readout_flip += 1

        observed_hist[y_measured] += 1
        post = continued_fraction_factor(y_measured, Q, N, a, max_multiplier=max_multiplier)
        if post["direct_order_valid"]:
            direct_order_hits += 1
        if post["direct_factors"] is not None:
            direct_factor_hits += 1
        if post["extended_factors"] is not None:
            ext_factor_hits += 1
            status = "factor_recovered"
        elif had_ro_flip:
            status = "readout_error"
        elif had_gate_fault:
            status = "gate_error"
        else:
            status = "continued_fraction_failed"
        counts[status] += 1

        attempts_rows.append(dict(
            attempt=shot_idx,
            measured_bits=format(y_measured, f"0{m_count}b"),
            measured_y=y_measured,
            convergent_r=post["direct_order"] if post["direct_order"] is not None else "",
            direct_factors=",".join(map(str, post["direct_factors"])) if post["direct_factors"] else "",
            extended_factors=",".join(map(str, post["extended_factors"])) if post["extended_factors"] else "",
            had_gate_fault=int(had_gate_fault),
            had_readout_flip=int(had_ro_flip),
            terminal_status=status,
        ))

    assert sum(counts.values()) == shots

    full_connected = l2_conn and l3_rearr_conn and l3_trans_conn and l5_ro_conn
    full_direct = _rate_record(direct_factor_hits, shots) if full_connected else None
    full_ext = _rate_record(ext_factor_hits, shots) if full_connected else None
    full_na_reason = None if full_connected else (
        "Full end-to-end process success is null because upstream L2 loading and/or L3 geometric "
        "rearrangement are not connected (never masked with 1.0)."
    )

    top_idx = np.argsort(observed_hist)[::-1][:10]
    top_peaks = []
    for y_val in top_idx:
        cnt = int(observed_hist[y_val])
        if cnt <= 0:
            continue
        post = continued_fraction_factor(int(y_val), Q, N, a, max_multiplier=max_multiplier)
        top_peaks.append(dict(
            y=int(y_val),
            observed_count=cnt,
            observed_probability=cnt / readable if readable else 0.0,
            convergent_r=post["direct_order"],
            direct_factors=post["direct_factors"],
            extended_factors=post["extended_factors"],
        ))

    resource_accounting = dict(
        algorithm_circuit_qubits=m_count + n_work,
        algorithm_work_qubits=n_work,
        algorithm_control_qubits=m_count,
        compiler_architecture="beauregard_2003_2n_plus_3_sequential_control",
        compiler_resource_qubits=total_q,
        actually_simulated_statevector_qubits=total_q,
        simulation_execution_kind=(
            "beauregard_2n_plus_3_true_gate_by_gate_native_1q_cz_noisy"
            if is_noisy
            else "beauregard_2n_plus_3_true_gate_by_gate_native_1q_cz_ideal"
        ),
        is_gate_by_gate_algorithm_execution=True,
        non_equivalence_note=(
            f"Executed EVERY compiled native 1Q+CZ gate on the {total_q}-qubit Beauregard (2003) "
            f"statevector ({total_cz_executed:,} CZ + {total_1q_executed:,} 1Q executed across {shots} shots; "
            f"1 reused control + {n_work} work + {n_work + 1} accumulator + 1 ancilla), "
            f"without any permutation oracle or gate-budget surrogate."
        ),
    )

    result = dict(
        schema="neutral_atom/shor-beauregard-gate-by-gate-v1",
        validation="physical_validation_pending",
        scope=f"beauregard_gate_by_gate:{noise_scope}",
        qft_architecture="beauregard_gate_by_gate",
        modulus=N,
        base=a,
        work_qubits=n_work,
        counting_qubits=m_count,
        Q=Q,
        total_qubits=total_q,
        active_atoms_for_transport=total_q,
        resource_accounting=resource_accounting,
        qec_execution_status=dict(
            shor_is_error_corrected=False,
            status="physical_level_gate_by_gate_simulation_only_no_logical_shor_gates",
            five_logical_memory_coupled=False,
        ),
        gate_by_gate_verification=dict(
            total_cz_executed=total_cz_executed,
            total_1q_executed=total_1q_executed,
            stage_unitary_check=unitary_check,
            max_ancilla_residual_probability_ideal=max_anc_leak_ideal if not is_noisy else None,
        ),
        order_and_bit_order_audit=dict(
            base_order_r=true_multiplicative_order(a, N),
            stage_multipliers=stage_audit,
            bit_order_audit=dict(
                iqft_bit_order="griffiths_niu_semiclassical_feedforward_on_beauregard_2n_plus_3",
                register_order=f"ctrl=0, work=[1..{n_work}], b=[{n_work + 1}..{2 * n_work + 1}], anc={2 * n_work + 2}",
                measurement_bit_order="round t=0 measures LSB of y; assembled MSB-first bitstring matches standard QPE",
            ),
        ),
        attempts=shots,
        layout_ready_shots=layout_ready,
        readable_shots=readable,
        seed=seed,
        max_multiplier=max_multiplier,
        gate_budget_summary=gate_budget["full_circuit_totals"],
        random_baseline=baseline,
        terminal_counts=counts,
        diagnostic_counts=dict(
            shots_with_gate_fault=shots_with_gate_fault,
            shots_with_readout_flip=shots_with_readout_flip,
            direct_order_hits=direct_order_hits,
            direct_factor_hits=direct_factor_hits,
            extended_factor_hits=ext_factor_hits,
        ),
        conditional_period_extraction=_rate_record(direct_order_hits, readable),
        conditional_factor_success_direct=_rate_record(direct_factor_hits, readable),
        conditional_factor_success_extended=_rate_record(ext_factor_hits, readable),
        given_layout_factor_success_direct=_rate_record(direct_factor_hits, layout_ready),
        given_layout_factor_success_extended=_rate_record(ext_factor_hits, layout_ready),
        all_attempts_factor_success_direct=_rate_record(direct_factor_hits, shots),
        all_attempts_factor_success_extended=_rate_record(ext_factor_hits, shots),
        full_process_factor_success_direct=full_direct,
        full_process_factor_success_extended=full_ext,
        full_process_not_available_reason=full_na_reason,
        top_observed_peaks=top_peaks,
    )

    distribution = dict(
        schema="neutral_atom/shor-beauregard-distribution-v1",
        modulus=N,
        base=a,
        counting_qubits=m_count,
        Q=Q,
        ideal_probabilities=[float(p) for p in exact_probs] if exact_probs is not None else None,
        observed_counts=observed_hist.tolist(),
        readable_shots=readable,
        top_peaks=top_peaks,
    )

    return dict(
        result=result,
        distribution=distribution,
        attempts=attempts_rows,
        noise_profile=noise_profile,
        gate_budget=gate_budget,
    )
