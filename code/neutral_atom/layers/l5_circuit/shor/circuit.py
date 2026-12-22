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
        exponent = 1 << (m_count - 1 - k)
        a_pow = pow(a, exponent, N)
        stage_multipliers.append(dict(control_qubit=k, exponent=exponent, multiplier_mod_N=a_pow))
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
    meta = dict(
        modulus=N,
        base=a,
        work_qubits=n_work,
        counting_qubits=m_count,
        total_qubits=n_total,
        norm_error=norm_err,
        stage_multipliers=stage_multipliers,
        iqft_gate_counts=count_native_gates(iqft_ops),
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


def continued_fraction_factor(
    y: int,
    Q: int,
    N: int,
    a: int,
    *,
    max_multiplier: int = 4,
) -> dict:
    """Classical Shor post-processing using Fraction(y, Q).limit_denominator(N - 1)."""
    if y == 0:
        return dict(
            measured_y=0,
            convergent_numerator=0,
            convergent_denominator=1,
            direct_order_valid=False,
            direct_order=None,
            direct_factors=None,
            extended_order=None,
            extended_factors=None,
            multiplier_used=None,
        )
    frac = Fraction(y, Q).limit_denominator(N - 1)
    r0 = int(frac.denominator)
    direct_valid = r0 > 1 and pow(a, r0, N) == 1
    direct_factors = _extract_factors_from_order(N, a, r0) if direct_valid else None

    ext_order = r0 if direct_valid else None
    ext_factors = direct_factors
    mult_used = 1 if direct_factors is not None else None
    if ext_factors is None:
        for mult in range(1, max_multiplier + 1):
            r_try = r0 * mult
            if r_try >= N:
                break
            if pow(a, r_try, N) == 1:
                if ext_order is None:
                    ext_order = r_try
                factors = _extract_factors_from_order(N, a, r_try)
                if factors is not None:
                    ext_order = r_try
                    ext_factors = factors
                    mult_used = mult
                    break

    return dict(
        measured_y=int(y),
        convergent_numerator=int(frac.numerator),
        convergent_denominator=r0,
        direct_order_valid=direct_valid,
        direct_order=r0 if direct_valid else None,
        direct_factors=list(direct_factors) if direct_factors else None,
        extended_order=ext_order,
        extended_factors=list(ext_factors) if ext_factors else None,
        multiplier_used=mult_used,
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
        if post["extended_factors"] is not None:
            p_ext_factor += p_val
        if p_val >= 0.02:
            peaks.append(dict(y=y, probability=p_val, convergent_r=post["convergent_denominator"],
                              direct_factors=post["direct_factors"]))
    peaks.sort(key=lambda item: item["probability"], reverse=True)
    return dict(
        true_order_diagnostic=r_true,
        direct_order_valid_probability=p_direct_order,
        direct_exact_order_probability=p_direct_exact_r,
        direct_factor_probability=p_direct_factor,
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
        transport_initially_unbound=0,
        transport_loss=0,
        gate_leakage=0,
        readout_loss=0,
        factor_found=0,
        factor_failed=0,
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
            status = "factor_found"
        else:
            status = "factor_failed"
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
    result = dict(
        schema="neutral_atom/shor-result-v1",
        validation="physical_validation_pending",
        scope="ideal_statevector_oracle_native_iqft",
        modulus=N,
        base=a,
        counting_qubits=m_count,
        work_qubits=meta["work_qubits"],
        total_qubits=meta["total_qubits"],
        attempts=shots,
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
        expected_attempts_to_factor_direct=(1.0 / e2e_direct["rate"] if e2e_direct["rate"] > 0 else None),
        expected_attempts_to_factor_extended=(1.0 / e2e_ext["rate"] if e2e_ext["rate"] > 0 else None),
        assumptions=[
            "Controlled modular multiplication is applied as an exact bijective permutation oracle (no hardcoded factors or period).",
            "Inverse QFT is executed via exact native 1Q (H, P, Rz) + CZ gates on the counting register.",
            "Ideal mode excludes transport loss, gate error/leakage, and readout loss/misclassification.",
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
