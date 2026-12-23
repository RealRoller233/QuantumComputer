"""Pure-NumPy non-cheating Shor period-finding & factoring engine (MSB-first).

Strictly constructs modular multiplication U_a |y> = |a*y mod N> from (N, a)
only, without hardcoding prime factors or order r. Inverse QFT is decomposed
into native single-qubit (H, P, Rz) and two-qubit CZ gates.
"""
from __future__ import annotations

import math
import tempfile
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

from ....io import check, read, table, write
from ....qec import interval

SQRT2_INV = 1.0 / math.sqrt(2.0)
H_MAT = np.array([[1.0, 1.0], [1.0, -1.0]], dtype=np.complex128) * SQRT2_INV


def phase_gate(phi: float) -> np.ndarray:
    return np.array([[1.0, 0.0], [0.0, np.exp(1j * phi)]], dtype=np.complex128)


def rz_gate(phi: float) -> np.ndarray:
    return np.array(
        [[np.exp(-0.5j * phi), 0.0], [0.0, np.exp(0.5j * phi)]],
        dtype=np.complex128,
    )


def validate_shor_inputs(N: int, a: int, m: int | None = None) -> tuple[int, int]:
    """Validate modulus N, coprime base a, and return (n_work, m_count)."""
    if type(N) is not int or N < 15 or N % 2 == 0:
        raise ValueError("N must be an odd composite integer >= 15")
    if type(a) is not int or not (2 <= a < N):
        raise ValueError(f"base a must satisfy 2 <= a < {N}")
    if math.gcd(a, N) != 1:
        raise ValueError(f"base a={a} is not coprime to N={N} (gcd={math.gcd(a, N)})")
    n_work = N.bit_length()
    m_count = 2 * n_work if m is None else int(m)
    if m_count < 4:
        raise ValueError("counting_qubits must be >= 4")
    if m_count + n_work > 20:
        raise ValueError(
            f"total qubits {m_count + n_work} exceeds statevector safety cap (20); "
            "use resource estimation for larger moduli"
        )
    return n_work, m_count


def apply_1q(state: np.ndarray, n_qubits: int, qubit: int, mat: np.ndarray) -> np.ndarray:
    """Apply a 2x2 unitary to MSB-first qubit index `qubit` in-place friendly manner."""
    tensor = state.reshape((2,) * n_qubits)
    tensor = np.moveaxis(tensor, qubit, 0)
    a0 = tensor[0].copy()
    a1 = tensor[1].copy()
    tensor[0] = mat[0, 0] * a0 + mat[0, 1] * a1
    tensor[1] = mat[1, 0] * a0 + mat[1, 1] * a1
    return np.moveaxis(tensor, 0, qubit).reshape(-1)


def apply_cz(state: np.ndarray, n_qubits: int, q0: int, q1: int) -> np.ndarray:
    """Apply native CZ between distinct MSB-first qubits q0 and q1."""
    if q0 == q1:
        raise ValueError("CZ requires two distinct qubits")
    tensor = state.reshape((2,) * n_qubits)
    sl = [slice(None)] * n_qubits
    sl[q0] = 1
    sl[q1] = 1
    tensor[tuple(sl)] *= -1.0
    return tensor.reshape(-1)


def apply_native_op(state: np.ndarray, n_qubits: int, op: tuple) -> np.ndarray:
    """Execute one native op tuple: ('h', q), ('p', q, phi), ('rz', q, phi), ('cz', q0, q1), ('gphase', phi)."""
    kind = op[0]
    if kind == "h":
        return apply_1q(state, n_qubits, op[1], H_MAT)
    if kind == "p":
        return apply_1q(state, n_qubits, op[1], phase_gate(op[2]))
    if kind == "rz":
        return apply_1q(state, n_qubits, op[1], rz_gate(op[2]))
    if kind == "cz":
        return apply_cz(state, n_qubits, op[1], op[2])
    if kind == "gphase":
        state *= np.exp(1j * op[1])
        return state
    raise ValueError(f"unknown native gate op: {op}")


def cnot_native_ops(ctrl: int, tgt: int) -> list[tuple]:
    return [("h", tgt), ("cz", ctrl, tgt), ("h", tgt)]


def swap_native_ops(q0: int, q1: int) -> list[tuple]:
    """Exact SWAP = 3 CNOT = 3 CZ + 6 H."""
    return cnot_native_ops(q0, q1) + cnot_native_ops(q1, q0) + cnot_native_ops(q0, q1)


def cphase_native_ops(ctrl: int, tgt: int, theta: float) -> list[tuple]:
    """Exact CP(theta) = diag(1, 1, 1, exp(i*theta)) decomposed into 2 CZ + 1Q gates."""
    return [
        ("h", tgt),
        ("cz", ctrl, tgt),
        ("h", tgt),
        ("rz", tgt, -0.5 * theta),
        ("h", tgt),
        ("cz", ctrl, tgt),
        ("h", tgt),
        ("p", ctrl, 0.5 * theta),
        ("p", tgt, 0.5 * theta),
        ("gphase", -0.25 * theta),
    ]


def inverse_qft_native_ops(m_count: int, start_qubit: int = 0) -> list[tuple]:
    """Exact inverse QFT on [start_qubit .. start_qubit + m_count - 1] in native 1Q + CZ."""
    ops: list[tuple] = []
    for i in range(m_count // 2):
        ops.extend(swap_native_ops(start_qubit + i, start_qubit + m_count - 1 - i))
    for j in range(m_count - 1, -1, -1):
        for k in range(m_count - 1, j, -1):
            theta = -math.pi / (1 << (k - j))
            ops.extend(cphase_native_ops(start_qubit + k, start_qubit + j, theta))
        ops.append(("h", start_qubit + j))
    return ops


def controlled_modmul_permutation(a_pow: int, N: int, n_work: int) -> np.ndarray:
    """Return the bijective permutation table y -> (a_pow * y) mod N for y < N, identity for y >= N."""
    dim = 1 << n_work
    if N >= dim:
        raise ValueError(f"work register {n_work} bits cannot hold modulus {N}")
    if math.gcd(a_pow, N) != 1:
        raise ValueError("modular multiplier must be coprime to N")
    perm = np.arange(dim, dtype=np.int64)
    y = np.arange(N, dtype=np.int64)
    perm[:N] = (y * a_pow) % N
    return perm


def apply_controlled_modmul(
    state: np.ndarray,
    m_count: int,
    n_work: int,
    ctrl_qubit: int,
    a_pow: int,
    N: int,
) -> np.ndarray:
    """Apply controlled-U_{a_pow} on MSB-first register [0..m-1] (count) x [m..m+n-1] (work)."""
    perm = controlled_modmul_permutation(a_pow, N, n_work)
    inv_perm = np.argsort(perm)
    q_dim = 1 << m_count
    w_dim = 1 << n_work
    mat = state.reshape(q_dim, w_dim)
    bit_pos = m_count - 1 - ctrl_qubit
    ctrl_mask = ((np.arange(q_dim) >> bit_pos) & 1) == 1
    # |x>|y> -> |x>|perm[y]> means new_amp[x, dst] = old_amp[x, inv_perm[dst]]
    mat[ctrl_mask] = mat[ctrl_mask][:, inv_perm]
    return mat.reshape(-1)


def count_native_gates(ops: list[tuple]) -> dict[str, int]:
    cz = sum(1 for op in ops if op[0] == "cz")
    one_q = sum(1 for op in ops if op[0] in ("h", "p", "rz"))
    return {"cz": cz, "single_qubit": one_q, "total_physical": cz + one_q}


def verify_iqft_bit_order(m_count: int) -> dict:
    """Cross-check native 1Q+CZ inverse QFT against exact DFT on a deterministic MSB-first vector."""
    Q = 1 << m_count
    rng = np.random.default_rng(20261223 + m_count)
    vec = rng.normal(size=Q) + 1j * rng.normal(size=Q)
    vec /= np.linalg.norm(vec)
    got = vec.copy()
    for op in inverse_qft_native_ops(m_count, start_qubit=0):
        got = apply_native_op(got, m_count, op)
    expected = np.fft.fft(vec) / math.sqrt(Q)
    max_abs_err = float(np.max(np.abs(got - expected)))
    return dict(
        counting_qubits=m_count,
        Q=Q,
        register_order="control[0..m-1] || work[m..m+n-1]",
        control_bit_order="MSB-first: qubit k controls U_{a^(2^(m-1-k)) mod N}",
        iqft_bit_order="bit-reversal SWAPs first, then j=m-1..0 controlled-phase(-pi/2^(k-j)) + H(j)",
        measurement_bit_order="MSB-first integer y = sum_{k=0}^{m-1} b_k * 2^(m-1-k)",
        fft_cross_check_max_abs_error=max_abs_err,
        passed=bool(max_abs_err < 1e-11),
    )


def ideal_statevector(N: int = 21, a: int = 2, m: int | None = None) -> tuple[np.ndarray, dict]:
    """Evolve the full (m + n)-qubit ideal Shor statevector using native 1Q+CZ inverse QFT."""
    n_work, m_count = validate_shor_inputs(N, a, m)
    n_total = m_count + n_work
    state = np.zeros(1 << n_total, dtype=np.complex128)
    # Initialize |0...0>_count |0...01>_work
    state[1] = 1.0

    # 1. Hadamard layer on counting register
    for q in range(m_count):
        state = apply_1q(state, n_total, q, H_MAT)

    # 2. Controlled modular exponentiation: q_k controls U_{a^(2^(m-1-k)) mod N}
    stage_multipliers = []
    for k in range(m_count):
        bit_weight = m_count - 1 - k
        exponent = 1 << bit_weight
        a_pow = pow(a, exponent, N)
        stage_multipliers.append(
            dict(control_qubit=k, bit_weight=bit_weight, exponent=exponent, multiplier_mod_N=a_pow)
        )
        if a_pow != 1:
            state = apply_controlled_modmul(state, m_count, n_work, k, a_pow, N)

    # 3. Exact native 1Q+CZ inverse QFT on counting register
    iqft_ops = inverse_qft_native_ops(m_count, start_qubit=0)
    for op in iqft_ops:
        state = apply_native_op(state, n_total, op)

    norm_err = float(abs(np.vdot(state, state).real - 1.0))
    if norm_err > 1e-11:
        raise RuntimeError(f"statevector norm drift: {norm_err}")

    probs = np.sum(np.abs(state.reshape(1 << m_count, 1 << n_work)) ** 2, axis=1)
    bit_order_audit = verify_iqft_bit_order(m_count)
    meta = dict(
        modulus=N,
        base=a,
        work_qubits=n_work,
        counting_qubits=m_count,
        total_qubits=n_total,
        norm_error=norm_err,
        stage_multipliers=stage_multipliers,
        iqft_gate_counts=count_native_gates(iqft_ops),
        bit_order_audit=bit_order_audit,
        counting_probabilities=probs,
    )
    return state, meta


def _extract_factors_from_order(N: int, a: int, candidate_r: int) -> tuple[int, int] | None:
    if candidate_r <= 0 or candidate_r % 2 != 0:
        return None
    half_pow = pow(a, candidate_r // 2, N)
    if half_pow == 1 or half_pow == N - 1:
        return None
    f1 = math.gcd(half_pow - 1, N)
    f2 = math.gcd(half_pow + 1, N)
    for candidate in (f1, f2):
        if 1 < candidate < N:
            other = N // candidate
            if candidate * other == N:
                return tuple(sorted((candidate, other)))
    return None


def _gcd_detail_for_order(N: int, a: int, candidate_r: int) -> dict:
    """Explicit gcd(a^(r/2) +/- 1, N) audit record for a candidate order r."""
    if candidate_r <= 0 or candidate_r % 2 != 0:
        return dict(
            candidate_r=candidate_r,
            even=False,
            half_power_mod_N=None,
            trivial_half_power=True,
            gcd_minus=None,
            gcd_plus=None,
            factors=None,
        )
    half_pow = pow(a, candidate_r // 2, N)
    trivial = half_pow in (1, N - 1)
    g_minus = math.gcd(half_pow - 1, N)
    g_plus = math.gcd(half_pow + 1, N)
    factors = None if trivial else _extract_factors_from_order(N, a, candidate_r)
    return dict(
        candidate_r=candidate_r,
        even=True,
        half_power_mod_N=half_pow,
        trivial_half_power=trivial,
        gcd_minus=g_minus,
        gcd_plus=g_plus,
        factors=list(factors) if factors else None,
    )


def continued_fraction_convergents(
    numerator: int,
    denominator: int,
    max_denominator: int,
) -> list[tuple[int, int]]:
    """Return all Euclidean continued-fraction convergents (p_k, q_k) with 1 <= q_k <= max_denominator."""
    if denominator <= 0 or max_denominator < 1:
        raise ValueError("denominator and max_denominator must be positive")
    if numerator <= 0:
        return [(0, 1)]
    p_m2, p_m1 = 0, 1
    q_m2, q_m1 = 1, 0
    num, den = int(numerator), int(denominator)
    out: list[tuple[int, int]] = []
    while den:
        a_k, rem = divmod(num, den)
        p_k = a_k * p_m1 + p_m2
        q_k = a_k * q_m1 + q_m2
        if q_k > max_denominator:
            break
        if q_k >= 1 and (p_k > 0 or q_k == 1):
            out.append((p_k, q_k))
        p_m2, p_m1 = p_m1, p_k
        q_m2, q_m1 = q_m1, q_k
        num, den = den, rem
    return out


def continued_fraction_factor(
    y: int,
    Q: int,
    N: int,
    a: int,
    *,
    max_multiplier: int = 4,
) -> dict:
    """Classical Shor post-processing with primary limit_denominator, full CF convergents, and gcd audit."""
    if y == 0:
        return dict(
            measured_y=0,
            convergent_numerator=0,
            convergent_denominator=1,
            convergents_checked=[[0, 1]],
            direct_order_valid=False,
            direct_order=None,
            direct_factors=None,
            convergent_order=None,
            convergent_factors=None,
            extended_order=None,
            extended_factors=None,
            multiplier_used=None,
            gcd_candidates=[],
        )
    frac = Fraction(y, Q).limit_denominator(N - 1)
    r0 = int(frac.denominator)
    direct_valid = r0 > 1 and pow(a, r0, N) == 1
    direct_factors = _extract_factors_from_order(N, a, r0) if direct_valid else None

    convs = continued_fraction_convergents(y, Q, N - 1)
    conv_denoms = [q for _, q in convs if q > 1]
    if r0 > 1 and r0 not in conv_denoms:
        conv_denoms.append(r0)

    conv_order = None
    conv_factors = None
    gcd_candidates = []
    for q_k in conv_denoms:
        if pow(a, q_k, N) == 1:
            detail = _gcd_detail_for_order(N, a, q_k)
            gcd_candidates.append(detail)
            if conv_order is None:
                conv_order = q_k
            if conv_factors is None and detail["factors"] is not None:
                conv_order = q_k
                conv_factors = tuple(detail["factors"])

    ext_order = r0 if direct_valid else conv_order
    ext_factors = direct_factors if direct_factors is not None else conv_factors
    mult_used = 1 if ext_factors is not None else None
    if ext_factors is None:
        base_candidates = [r0] + [q for q in conv_denoms if q != r0]
        for base_r in base_candidates:
            if base_r <= 1:
                continue
            for mult in range(1, max_multiplier + 1):
                r_try = base_r * mult
                if r_try >= N:
                    break
                if pow(a, r_try, N) == 1:
                    detail = _gcd_detail_for_order(N, a, r_try)
                    if all(c["candidate_r"] != r_try for c in gcd_candidates):
                        gcd_candidates.append(detail)
                    if ext_order is None:
                        ext_order = r_try
                    if detail["factors"] is not None:
                        ext_order = r_try
                        ext_factors = tuple(detail["factors"])
                        mult_used = mult
                        break
            if ext_factors is not None:
                break

    return dict(
        measured_y=int(y),
        convergent_numerator=int(frac.numerator),
        convergent_denominator=r0,
        convergents_checked=[[p, q] for p, q in convs],
        direct_order_valid=direct_valid,
        direct_order=r0 if direct_valid else None,
        direct_factors=list(direct_factors) if direct_factors else None,
        convergent_order=conv_order,
        convergent_factors=list(conv_factors) if conv_factors else None,
        extended_order=ext_order,
        extended_factors=list(ext_factors) if ext_factors else None,
        multiplier_used=mult_used,
        gcd_candidates=gcd_candidates,
    )


def true_multiplicative_order(a: int, N: int) -> int:
    """Diagnostic-only multiplicative order r of a mod N (never fed into circuit construction)."""
    r, val = 1, a % N
    while val != 1:
        val = (val * a) % N
        r += 1
    return r


def distribution_metrics(probs: np.ndarray, N: int, a: int, *, max_multiplier: int = 4) -> dict:
    """Exact theoretical probabilities over a counting distribution of length Q = 2^m."""
    Q = len(probs)
    r_true = true_multiplicative_order(a, N)
    p_direct_order = 0.0
    p_direct_exact_r = 0.0
    p_direct_factor = 0.0
    p_conv_factor = 0.0
    p_ext_factor = 0.0
    peaks = []
    for y, p in enumerate(probs):
        p_val = float(p)
        if p_val <= 0.0:
            continue
        post = continued_fraction_factor(y, Q, N, a, max_multiplier=max_multiplier)
        if post["direct_order_valid"]:
            p_direct_order += p_val
            if post["direct_order"] == r_true:
                p_direct_exact_r += p_val
        if post["direct_factors"] is not None:
            p_direct_factor += p_val
        if post["convergent_factors"] is not None:
            p_conv_factor += p_val
        if post["extended_factors"] is not None:
            p_ext_factor += p_val
        if p_val >= 0.02:
            peaks.append(dict(y=y, probability=p_val, convergent_r=post["convergent_denominator"],
                              convergents_checked=post["convergents_checked"],
                              direct_factors=post["direct_factors"],
                              extended_factors=post["extended_factors"]))
    peaks.sort(key=lambda item: item["probability"], reverse=True)
    return dict(
        true_order_diagnostic=r_true,
        direct_order_valid_probability=p_direct_order,
        direct_exact_order_probability=p_direct_exact_r,
        direct_factor_probability=p_direct_factor,
        all_convergents_factor_probability=p_conv_factor,
        extended_factor_probability=p_ext_factor,
        top_peaks=peaks[:12],
    )


def random_baseline_stats(N: int, a: int, m_count: int, *, max_multiplier: int = 4) -> dict:
    """Baseline success rates for a uniformly random measurement y in [0, 2^m - 1]."""
    Q = 1 << m_count
    uniform = np.full(Q, 1.0 / Q, dtype=float)
    stats = distribution_metrics(uniform, N, a, max_multiplier=max_multiplier)
    stats.pop("top_peaks", None)
    return stats


def _rate_record(successes: int, total: int) -> dict | None:
    if total == 0:
        return None
    stat = interval(successes, total)
    return dict(successes=successes, total=total, rate=stat["rate"], wilson95=stat["wilson95"])


def run_ideal_shor(
    N: int = 21,
    a: int = 2,
    m: int | None = None,
    *,
    shots: int = 2000,
    seed: int = 42,
    max_multiplier: int = 4,
) -> dict:
    """Run exact ideal 15-qubit Shor + fixed-seed shot sampling and return structured records."""
    _, meta = ideal_statevector(N, a, m)
    probs = meta.pop("counting_probabilities")
    Q = len(probs)
    m_count = meta["counting_qubits"]

    exact_metrics = distribution_metrics(probs, N, a, max_multiplier=max_multiplier)
    baseline = random_baseline_stats(N, a, m_count, max_multiplier=max_multiplier)

    rng = np.random.default_rng(seed)
    cdf = np.cumsum(probs)
    cdf[-1] = 1.0
    u = rng.random(shots)
    measured = np.searchsorted(cdf, u, side="right")

    cache = {}
    attempts_rows = []
    direct_order_hits = 0
    direct_factor_hits = 0
    ext_factor_hits = 0
    counts = dict(
        loading_insufficient=0,
        rearrangement_failed=0,
        transport_initially_unbound=0,
        transport_loss=0,
        gate_leakage=0,
        readout_loss=0,
        readout_error=0,
        gate_error=0,
        continued_fraction_failed=0,
        factor_recovered=0,
    )
    for idx, y in enumerate(measured, start=1):
        y_int = int(y)
        if y_int not in cache:
            cache[y_int] = continued_fraction_factor(y_int, Q, N, a, max_multiplier=max_multiplier)
        post = cache[y_int]
        if post["direct_order_valid"]:
            direct_order_hits += 1
        if post["direct_factors"] is not None:
            direct_factor_hits += 1
        found = post["extended_factors"] is not None
        if found:
            ext_factor_hits += 1
            status = "factor_recovered"
        else:
            status = "continued_fraction_failed"
        counts[status] += 1
        attempts_rows.append(dict(
            attempt=idx,
            measured_bits=format(y_int, f"0{m_count}b"),
            measured_y=y_int,
            convergent_r=post["convergent_denominator"],
            direct_order_valid=int(post["direct_order_valid"]),
            direct_factors="x".join(map(str, post["direct_factors"])) if post["direct_factors"] else "",
            extended_factors="x".join(map(str, post["extended_factors"])) if post["extended_factors"] else "",
            terminal_status=status,
        ))

    e2e_direct = _rate_record(direct_factor_hits, shots)
    e2e_ext = _rate_record(ext_factor_hits, shots)
    n_work = meta["work_qubits"]
    result = dict(
        schema="neutral_atom/shor-result-v1",
        validation="physical_validation_pending",
        scope="ideal_statevector_oracle_native_iqft",
        modulus=N,
        base=a,
        counting_qubits=m_count,
        work_qubits=n_work,
        total_qubits=meta["total_qubits"],
        resource_accounting=dict(
            algorithm_circuit_qubits=m_count + n_work,
            algorithm_work_qubits=n_work,
            algorithm_control_qubits=m_count,
            compiler_architecture="beauregard_2003_2n_plus_3_sequential_control",
            compiler_resource_qubits=2 * n_work + 3,
            actually_simulated_statevector_qubits=m_count + n_work,
            simulation_execution_kind="exact_full_statevector_oracle_modexp_plus_native_1q_cz_iqft",
            is_gate_by_gate_algorithm_execution=False,
            iqft_is_gate_by_gate=True,
            modexp_is_oracle_permutation=True,
            non_equivalence_note=(
                f"Ideal mode evolves the full {m_count + n_work}-qubit ({n_work}+{m_count}) statevector "
                f"using exact bijective permutation oracles for controlled-U_{{a^(2^k)}} and gate-by-gate "
                f"native 1Q+CZ inverse QFT; the {2 * n_work + 3}-qubit Beauregard compiler is reported "
                "separately as a resource estimate only."
            ),
        ),
        qec_execution_status=dict(
            shor_is_error_corrected=False,
            status="ideal_noiseless_physical_algorithm_benchmark_no_qec",
            five_logical_memory_coupled=False,
        ),
        stage_connection_status=dict(
            L1_optics_and_fields="not_connected",
            L2_preparation_and_loading="not_connected",
            L3_rearrangement="not_connected",
            L3_transport="not_connected",
            L4_single_qubit_gate="not_connected",
            L4_two_qubit_gate="not_connected",
            L5_readout="not_connected",
            L5_qec_memory="not_connected",
        ),
        order_and_bit_order_audit=dict(
            base_order_r=exact_metrics["true_order_diagnostic"],
            stage_multipliers=meta["stage_multipliers"],
            bit_order_audit=meta["bit_order_audit"],
        ),
        attempts=shots,
        readable_shots=shots,
        seed=seed,
        max_multiplier=max_multiplier,
        iqft_gate_counts=meta["iqft_gate_counts"],
        norm_error=meta["norm_error"],
        exact_theory=exact_metrics,
        random_baseline=baseline,
        terminal_counts=counts,
        conditional_period_extraction=_rate_record(direct_order_hits, shots),
        conditional_factor_success_direct=e2e_direct,
        conditional_factor_success_extended=e2e_ext,
        given_layout_factor_success_direct=e2e_direct,
        given_layout_factor_success_extended=e2e_ext,
        full_process_factor_success_direct=None,
        full_process_factor_success_extended=None,
        full_process_not_available_reason="ideal_benchmark_excludes_L1_to_L5_physical_loss_and_noise",
        expected_attempts_to_factor_direct=(1.0 / e2e_direct["rate"] if e2e_direct["rate"] > 0 else None),
        expected_attempts_to_factor_extended=(1.0 / e2e_ext["rate"] if e2e_ext["rate"] > 0 else None),
        assumptions=[
            "Controlled modular multiplication is applied as an exact bijective permutation oracle (no hardcoded factors or period).",
            "Inverse QFT is executed via exact native 1Q (H, P, Rz) + CZ gates on the counting register.",
            "Ideal mode does NOT connect L1-L5 physical models (loading, rearrangement, transport, gate noise, readout loss/error).",
        ],
    )
    distribution = dict(
        schema="neutral_atom/shor-ideal-distribution-v1",
        modulus=N,
        base=a,
        counting_qubits=m_count,
        Q=Q,
        stage_multipliers=meta["stage_multipliers"],
        probabilities=[float(p) for p in probs],
        exact_theory=exact_metrics,
    )
    return dict(result=result, distribution=distribution, attempts=attempts_rows)


def execute_shor_ideal(
    config_path: Path | None,
    out_dir: Path,
    *,
    base_override: int | None = None,
    shots_override: int | None = None,
    seed_override: int | None = None,
) -> dict:
    """Execute ideal RSA5 Shor from a shor_config JSON into a fresh run directory."""
    from ....runner import atomic_publish, write_run_metadata

    cfg = (
        read(Path(config_path))
        if config_path is not None
        else dict(
            schema="neutral_atom/shor-config-v1",
            modulus=21,
            base=2,
            counting_qubits=10,
            shots=2000,
            seed=42,
            max_multiplier=4,
            noise_scope="ideal",
            physics_run=None,
        )
    )
    if base_override is not None:
        cfg["base"] = int(base_override)
    if shots_override is not None:
        cfg["shots"] = int(shots_override)
    if seed_override is not None:
        cfg["seed"] = int(seed_override)
    cfg["noise_scope"] = "ideal"
    check("shor_config", cfg)

    out_dir = Path(out_dir)
    if out_dir.exists():
        raise FileExistsError(f"choose a fresh run directory: {out_dir}")
    out_dir.parent.mkdir(parents=True, exist_ok=True)
    start = time.monotonic()

    with tempfile.TemporaryDirectory(dir=out_dir.parent) as tmp:
        root = Path(tmp) / "run"
        write(root / "inputs/shor_config.json", cfg)
        payload = run_ideal_shor(
            N=cfg["modulus"],
            a=cfg["base"],
            m=cfg.get("counting_qubits"),
            shots=cfg["shots"],
            seed=cfg["seed"],
            max_multiplier=cfg.get("max_multiplier", 4),
        )
        shor_dir = root / "L5/shor"
        write(shor_dir / "ideal_distribution.json", payload["distribution"])
        write(shor_dir / "result.json", payload["result"])
        table(shor_dir / "attempts.csv", list(payload["attempts"][0]), payload["attempts"])
        report = dict(
            status="completed",
            validation="physical_validation_pending",
            scope=payload["result"]["scope"],
            shor=payload["result"],
        )
        write(root / "report.json", report)
        write_run_metadata(root, start, cfg["seed"])
        atomic_publish(root, out_dir)
    return report
