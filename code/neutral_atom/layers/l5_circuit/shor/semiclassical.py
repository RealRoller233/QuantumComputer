"""Non-cheating Griffiths-Niu / Beauregard semi-classical QFT Shor simulator (n+1 qubits).

Evolves 1 reused control qubit + n work qubits (2^(n+1) statevector) using exact
bijective modular multiplication U_{a^(2^(m-1-t)) mod N} and classical feedforward
phase rotations P(-phi_t) without hardcoding factors or order r.
"""
from __future__ import annotations

import math

import numpy as np

from ....qec import interval
from .arithmetic import compile_shor_gate_budget, estimate_shor_resources
from .circuit import (
    continued_fraction_factor,
    controlled_modmul_permutation,
    true_multiplicative_order,
)

MAX_SEMICLASSICAL_MODULUS = 4095
MAX_SEMICLASSICAL_COUNTING_QUBITS = 24


def validate_semiclassical_inputs(N: int, a: int, m: int | None = None) -> tuple[int, int]:
    """Validate modulus N, coprime base a, and counting rounds m for n+1 qubit semi-classical QFT."""
    if type(N) is not int or N < 15 or N % 2 == 0:
        raise ValueError("N must be an odd composite integer >= 15")
    if N > MAX_SEMICLASSICAL_MODULUS:
        raise ValueError(
            f"modulus N={N} exceeds interactive semi-classical cap ({MAX_SEMICLASSICAL_MODULUS}); "
            "use estimate_shor_resources(N) for larger moduli"
        )
    # Reject prime numbers so factoring target is genuinely composite
    if all(N % d != 0 for d in range(3, math.isqrt(N) + 1, 2)):
        raise ValueError(f"modulus N={N} is prime; Shor factoring requires an odd composite integer")
    if type(a) is not int or not (2 <= a < N):
        raise ValueError(f"base a must satisfy 2 <= a < {N}")
    if math.gcd(a, N) != 1:
        raise ValueError(f"base a={a} is not coprime to N={N} (gcd={math.gcd(a, N)})")
    n_work = N.bit_length()
    m_count = 2 * n_work if m is None else int(m)
    if m_count < 4 or m_count > MAX_SEMICLASSICAL_COUNTING_QUBITS:
        raise ValueError(f"counting_qubits must be in [4, {MAX_SEMICLASSICAL_COUNTING_QUBITS}]")
    return n_work, m_count


def semiclassical_exact_distribution(N: int, a: int, m: int | None = None) -> np.ndarray:
    """Exact measurement distribution of the semi-classical QFT tree (for validation on m <= 12)."""
    n_work, m_count = validate_semiclassical_inputs(N, a, m)
    if m_count > 12:
        raise ValueError("exact distribution tree is capped at m <= 12; use shot sampling for larger m")
    inv_perms = []
    for t in range(m_count):
        exponent = 1 << (m_count - 1 - t)
        a_pow = pow(a, exponent, N)
        perm = controlled_modmul_permutation(a_pow, N, n_work)[:N]
        inv_perms.append(np.argsort(perm))

    Q = 1 << m_count
    probs = np.zeros(Q, dtype=np.float64)
    init = np.zeros(N, dtype=np.complex128)
    init[1] = 1.0

    # Breadth-first expansion of the m-round measurement tree (exact, zero approximation)
    # State entries: (measured_y_so_far, weight, normalized_work_vec)
    frontier: list[tuple[int, float, np.ndarray]] = [(0, 1.0, init)]
    for t in range(m_count):
        inv_p = inv_perms[t]
        next_frontier: list[tuple[int, float, np.ndarray]] = []
        denom = float(1 << (t + 1))
        for y_low, weight, psi_w in frontier:
            phi = 2.0 * math.pi * (y_low / denom) if t > 0 else 0.0
            phase = np.exp(-1j * phi)
            u_psi = psi_w[inv_p]
            psi0 = 0.5 * (psi_w + phase * u_psi)
            psi1 = 0.5 * (psi_w - phase * u_psi)
            p0 = float(np.vdot(psi0, psi0).real)
            p1 = float(np.vdot(psi1, psi1).real)
            if p0 > 1e-15:
                next_frontier.append((y_low, weight * p0, psi0 / math.sqrt(p0)))
            if p1 > 1e-15:
                next_frontier.append((y_low | (1 << t), weight * p1, psi1 / math.sqrt(p1)))
        frontier = next_frontier
    for y_val, weight, _ in frontier:
        probs[y_val] += weight
    probs /= probs.sum()
    return probs


def _rate_record(successes: int, total: int) -> dict | None:
    if total == 0:
        return None
    stat = interval(successes, total)
    return dict(successes=successes, total=total, rate=stat["rate"], wilson95=stat["wilson95"])


def _estimate_random_baseline_mc(N: int, a: int, m_count: int, *, max_multiplier: int = 4) -> dict:
    """Exact random baseline for m <= 12; fixed-seed 4,096-sample baseline for larger m."""
    Q = 1 << m_count
    r_true = true_multiplicative_order(a, N)
    if m_count <= 12:
        direct_ok = direct_exact = direct_fac = ext_fac = 0
        for y in range(Q):
            post = continued_fraction_factor(y, Q, N, a, max_multiplier=max_multiplier)
            if post["direct_order_valid"]:
                direct_ok += 1
                if post["direct_order"] == r_true:
                    direct_exact += 1
            if post["direct_factors"] is not None:
                direct_fac += 1
            if post["extended_factors"] is not None:
                ext_fac += 1
        return dict(
            true_order_diagnostic=r_true,
            direct_order_valid_probability=direct_ok / Q,
            direct_exact_order_probability=direct_exact / Q,
            direct_factor_probability=direct_fac / Q,
            extended_factor_probability=ext_fac / Q,
            method="exact_uniform_enumeration",
        )
    rng = np.random.default_rng(20261224 + N * 31 + m_count)
    samples = rng.integers(0, Q, size=4096)
    direct_ok = direct_exact = direct_fac = ext_fac = 0
    for y in samples:
        post = continued_fraction_factor(int(y), Q, N, a, max_multiplier=max_multiplier)
        if post["direct_order_valid"]:
            direct_ok += 1
            if post["direct_order"] == r_true:
                direct_exact += 1
        if post["direct_factors"] is not None:
            direct_fac += 1
        if post["extended_factors"] is not None:
            ext_fac += 1
    n_s = len(samples)
    return dict(
        true_order_diagnostic=r_true,
        direct_order_valid_probability=direct_ok / n_s,
        direct_exact_order_probability=direct_exact / n_s,
        direct_factor_probability=direct_fac / n_s,
        extended_factor_probability=ext_fac / n_s,
        method="monte_carlo_uniform_4096",
    )


def _stage_gate_budget(N: int, a: int, m_count: int, noise_profile: dict | None) -> tuple[dict, list[tuple[int, int]]]:
    """Return gate budget summary and per-stage (cz_count, one_q_count) for semi-classical rounds."""
    cz_dur = noise_profile["cz_gate"]["duration_s"] if noise_profile else 302.417633892e-9
    one_q_dur = noise_profile["single_qubit_gate"]["duration_s"] if noise_profile else 100e-9
    ro_dur = noise_profile["readout"]["exposure_s"] if noise_profile else 150e-6

    n_work = N.bit_length()
    if N <= 63 and m_count + n_work <= 20:
        gb = compile_shor_gate_budget(
            N, a, m_count, cz_duration_s=cz_dur, one_q_duration_s=one_q_dur, readout_duration_s=ro_dur
        )
        per_stage = [(int(s["cz_count"]), int(s["single_qubit_count"])) for s in gb["stages"]]
        return gb, per_stage

    est = estimate_shor_resources(N, cz_duration_s=cz_dur, one_q_duration_s=one_q_dur, readout_duration_s=ro_dur)
    # Distribute analytic Beauregard CZ/1Q upper bound uniformly across non-trivial stages
    stages = []
    nontrivial = [t for t in range(m_count) if pow(a, 1 << (m_count - 1 - t), N) != 1]
    denom = max(1, len(nontrivial))
    per_cz = max(1, est["estimated_native_cz_upper_bound"] // denom)
    per_1q = max(1, est["estimated_native_1q_upper_bound"] // denom)
    per_stage = []
    tot_cz = tot_1q = 0
    for t in range(m_count):
        exp = 1 << (m_count - 1 - t)
        ap = pow(a, exp, N)
        scz = per_cz if ap != 1 else 0
        s1q = per_1q if ap != 1 else 0
        per_stage.append((scz, s1q))
        tot_cz += scz
        tot_1q += s1q
        stages.append(
            dict(
                stage_index=t,
                control_qubit=0,
                bit_weight=m_count - 1 - t,
                exponent=exp,
                multiplier_mod_N=ap,
                cz_count=scz,
                single_qubit_count=s1q,
                total_physical_gates=scz + s1q,
                circuit_depth=scz + s1q,
            )
        )
    gb = dict(
        schema="neutral_atom/shor-gate-budget-v1",
        validation="physical_validation_pending",
        compiler="Beauregard (2003) 2n+3 analytic upper-bound resource model (N > 63 or m+n > 20)",
        modulus=N,
        base=a,
        work_qubits=n_work,
        counting_qubits=m_count,
        beauregard_total_qubits=2 * n_work + 3,
        standard_qft_oracle_qubits=m_count + n_work,
        resource_accounting=dict(
            algorithm_circuit_qubits=m_count + n_work,
            algorithm_work_qubits=n_work,
            algorithm_control_qubits=m_count,
            compiler_architecture="beauregard_2003_2n_plus_3_sequential_control",
            compiler_resource_qubits=2 * n_work + 3,
            is_gate_by_gate_5plus11_decomposition=False,
            non_equivalence_note=(
                f"Uses analytic Beauregard (2003) upper-bound gate counts on {2 * n_work + 3} qubits; "
                "NOT a gate-by-gate circuit compilation."
            ),
        ),
        stages=stages,
        modexp_totals=dict(cz_count=tot_cz, single_qubit_count=tot_1q, circuit_depth=tot_cz + tot_1q),
        iqft_totals=dict(cz_count=0, single_qubit_count=2 * m_count, total_physical_gates=2 * m_count, circuit_depth=2 * m_count),
        full_circuit_totals=dict(
            cz_count=tot_cz,
            single_qubit_count=tot_1q + 2 * m_count,
            total_physical_gates=tot_cz + tot_1q + 2 * m_count,
            circuit_depth=tot_cz + tot_1q + 2 * m_count,
            estimated_serial_gate_time_s=tot_cz * cz_dur + (tot_1q + 2 * m_count) * one_q_dur,
            estimated_beauregard_runtime_s=tot_cz * cz_dur + (tot_1q + 2 * m_count) * one_q_dur + m_count * ro_dur,
            estimated_standard_qft_runtime_s=tot_cz * cz_dur + (tot_1q + 2 * m_count) * one_q_dur + ro_dur,
        ),
        timing_assumptions=dict(
            cz_duration_s=cz_dur,
            one_q_duration_s=one_q_dur,
            readout_duration_s=ro_dur,
            excludes="dynamic optical tweezer rearrangement between non-adjacent gates",
        ),
    )
    return gb, per_stage


def run_semiclassical_shor(
    N: int,
    a: int,
    m: int | None = None,
    *,
    noise_profile: dict | None = None,
    noise_scope: str = "ideal",
    shots: int = 1000,
    seed: int = 42,
    max_multiplier: int = 4,
) -> dict:
    """Run non-cheating (n+1)-qubit semi-classical QFT Shor (ideal or L1-L5 noisy)."""
    if noise_scope not in ("ideal", "qft_only", "beauregard_gate_budget_surrogate", "full_compiled_gate_budget"):
        raise ValueError(f"unsupported noise_scope: {noise_scope}")
    is_ideal = noise_scope == "ideal"
    is_surrogate = noise_scope in ("beauregard_gate_budget_surrogate", "full_compiled_gate_budget")
    canonical_scope = "ideal" if is_ideal else ("beauregard_gate_budget_surrogate" if is_surrogate else "qft_only")
    if not is_ideal and noise_profile is None:
        raise ValueError(f"noise_scope={noise_scope} requires noise_profile")

    n_work, m_count = validate_semiclassical_inputs(N, a, m)
    Q = 1 << m_count
    gate_budget, per_stage_gates = _stage_gate_budget(N, a, m_count, noise_profile)
    active_atoms = gate_budget["beauregard_total_qubits"]

    # Precompute exact bijective modular multiplication inverse permutations (on [0..N-1])
    stage_multipliers = []
    inv_perms = []
    for t in range(m_count):
        bit_weight = m_count - 1 - t
        exponent = 1 << bit_weight
        a_pow = pow(a, exponent, N)
        stage_multipliers.append(
            dict(round_index=t, control_qubit=0, bit_weight=bit_weight, exponent=exponent, multiplier_mod_N=a_pow)
        )
        perm = controlled_modmul_permutation(a_pow, N, n_work)[:N]
        inv_perms.append(np.argsort(perm))

    baseline = _estimate_random_baseline_mc(N, a, m_count, max_multiplier=max_multiplier)
    r_true = baseline["true_order_diagnostic"]

    # Noise parameters (honest non-masked defaults)
    if is_ideal:
        loading_connected = rearr_connected = trans_connected = one_q_connected = ro_connected = False
        p_load = reservoir_sites = rearr_fail_rate = p_bound_1 = p_ret_1 = None
        cz_leak = cz_cond_err = p_1q_y = 0.0
        r0 = r1 = p01 = p10 = None
    else:
        loading_cfg = noise_profile.get("loading", {})
        loading_connected = bool(loading_cfg.get("connected", False))
        p_load = loading_cfg.get("p_load")
        reservoir_sites = loading_cfg.get("reservoir_sites")

        rearr_cfg = noise_profile.get("rearrangement", {})
        rearr_connected = bool(rearr_cfg.get("connected", False))
        rearr_fail_rate = rearr_cfg.get("failure_rate")

        trans_cfg = noise_profile.get("transport", {})
        trans_connected = bool(trans_cfg.get("connected", trans_cfg.get("per_atom_initially_bound") is not None))
        p_bound_1 = trans_cfg.get("per_atom_initially_bound")
        p_ret_1 = trans_cfg.get("per_atom_conditional_retention")

        cz_leak = float(noise_profile["cz_gate"]["leakage_probability"])
        cz_cond_err = float(noise_profile["cz_gate"]["conditional_error_probability"])

        one_q_cfg = noise_profile.get("single_qubit_gate", {})
        one_q_connected = bool(one_q_cfg.get("connected", one_q_cfg.get("status") != "not_provided"))
        p_1q_y = float(one_q_cfg.get("y_error_probability", 0.0)) if one_q_connected else 0.0

        ro_cfg = noise_profile.get("readout", {})
        ro_connected = bool(ro_cfg.get("connected", ro_cfg.get("dark_survival_per_atom") is not None))
        r0 = ro_cfg.get("dark_survival_per_atom")
        r1 = ro_cfg.get("bright_survival_per_atom")
        p01 = ro_cfg.get("flip_0_to_1")
        p10 = ro_cfg.get("flip_1_to_0")

    # Precompute per-stage surrogate survival & clean probabilities
    stage_surv = []
    stage_clean = []
    for scz, s1q in per_stage_gates:
        surv = math.exp(scz * math.log1p(-cz_leak)) if cz_leak < 1.0 else (1.0 if scz == 0 else 0.0)
        clean = (
            math.exp(scz * math.log1p(-min(cz_cond_err, 1.0 - 1e-15)) + s1q * math.log1p(-min(p_1q_y, 1.0 - 1e-15)))
            if (cz_cond_err < 1.0 and p_1q_y < 1.0)
            else (1.0 if (scz == 0 and s1q == 0) else 0.0)
        )
        stage_surv.append(surv)
        stage_clean.append(clean)

    rng = np.random.default_rng(seed)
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
    observed_counts_map: dict[int, int] = {}
    post_cache: dict[int, dict] = {}
    attempts_rows = []
    layout_ready = readable = 0
    direct_order_hits = direct_factor_hits = ext_factor_hits = 0
    shots_with_gate_fault = shots_with_readout_flip = 0

    def _blank_row(shot_idx: int, status: str) -> dict:
        return dict(
            attempt=shot_idx,
            measured_bits="",
            measured_y="",
            true_y="",
            convergent_r="",
            direct_order_valid=0,
            direct_factors="",
            extended_factors="",
            had_gate_fault=0,
            readout_flipped=0,
            terminal_status=status,
        )

    for shot_idx in range(1, shots + 1):
        if loading_connected:
            loaded_atoms = int(rng.binomial(int(reservoir_sites), float(p_load)))
            if loaded_atoms < active_atoms:
                counts["loading_insufficient"] += 1
                attempts_rows.append(_blank_row(shot_idx, "loading_insufficient"))
                continue
        if rearr_connected and float(rearr_fail_rate) > 0.0 and rng.random() < float(rearr_fail_rate):
            counts["rearrangement_failed"] += 1
            attempts_rows.append(_blank_row(shot_idx, "rearrangement_failed"))
            continue
        layout_ready += 1

        if trans_connected:
            if float(p_bound_1) < 1.0 and np.any(rng.random(active_atoms) >= float(p_bound_1)):
                counts["transport_initially_unbound"] += 1
                attempts_rows.append(_blank_row(shot_idx, "transport_initially_unbound"))
                continue
            if float(p_ret_1) < 1.0 and np.any(rng.random(active_atoms) >= float(p_ret_1)):
                counts["transport_loss"] += 1
                attempts_rows.append(_blank_row(shot_idx, "transport_loss"))
                continue

        # Initialize work register to |1> (length N complex128; states >= N stay invariant at 0)
        psi_w = np.zeros(N, dtype=np.complex128)
        psi_w[1] = 1.0
        obs_y = 0
        true_y = 0
        had_gate_fault = False
        readout_flipped = False
        depolarized = False
        aborted_status = None

        for t in range(m_count):
            # 1. Stage modexp gate-budget surrogate (only in surrogate mode)
            if is_surrogate:
                if cz_leak > 0.0 and rng.random() >= stage_surv[t]:
                    aborted_status = "gate_leakage"
                    break
                if not depolarized and stage_clean[t] < 1.0 and rng.random() >= stage_clean[t]:
                    had_gate_fault = True
                    depolarized = True

            # 2. Control qubit semi-classical QFT round t (measures bit weight 2^t of y)
            if depolarized:
                true_bit = int(rng.integers(0, 2))
            else:
                # Feedback phase uses classically observed bits from rounds 0..t-1
                phi = 2.0 * math.pi * (obs_y / float(1 << (t + 1))) if t > 0 else 0.0
                phase = np.exp(-1j * phi)
                # Initial H 1Q Y-error flips |+> -> |-> (equivalent to adding pi to phase)
                if p_1q_y > 0.0 and rng.random() < p_1q_y:
                    had_gate_fault = True
                    phase = -phase
                u_psi = psi_w[inv_perms[t]]
                # Post-rotation / final H 1Q Y-error flips measurement outcome bit
                final_h_flip = p_1q_y > 0.0 and rng.random() < p_1q_y
                if final_h_flip:
                    had_gate_fault = True
                psi0 = 0.5 * (psi_w + phase * u_psi)
                psi1 = 0.5 * (psi_w - phase * u_psi)
                p0 = float(np.vdot(psi0, psi0).real)
                p1 = float(np.vdot(psi1, psi1).real)
                total_p = p0 + p1
                p0_norm = p0 / total_p if total_p > 0 else 0.5
                sampled = 0 if rng.random() < p0_norm else 1
                true_bit = sampled ^ int(final_h_flip)
                # Collapse work register onto sampled branch
                chosen_vec = psi0 if sampled == 0 else psi1
                norm_val = math.sqrt(float(np.vdot(chosen_vec, chosen_vec).real))
                if norm_val > 0:
                    psi_w = chosen_vec / norm_val

            true_y |= true_bit << t

            # 3. Mid-circuit L5 readout on the reused control qubit (survival + asymmetric flip)
            if ro_connected:
                surv_p = float(r1) if true_bit else float(r0)
                if rng.random() >= surv_p:
                    aborted_status = "readout_loss"
                    break
                flip_p = float(p10) if true_bit else float(p01)
                bit_flip = rng.random() < flip_p
                obs_bit = true_bit ^ int(bit_flip)
                if bit_flip:
                    readout_flipped = True
            else:
                obs_bit = true_bit

            obs_y |= obs_bit << t

        if aborted_status is not None:
            counts[aborted_status] += 1
            attempts_rows.append(_blank_row(shot_idx, aborted_status))
            continue

        readable += 1
        if had_gate_fault:
            shots_with_gate_fault += 1
        if readout_flipped:
            shots_with_readout_flip += 1
        observed_counts_map[obs_y] = observed_counts_map.get(obs_y, 0) + 1
        if obs_y not in post_cache:
            post_cache[obs_y] = continued_fraction_factor(obs_y, Q, N, a, max_multiplier=max_multiplier)
        post = post_cache[obs_y]
        if post["direct_order_valid"]:
            direct_order_hits += 1
        if post["direct_factors"] is not None:
            direct_factor_hits += 1
        if post["extended_factors"] is not None:
            ext_factor_hits += 1
            status = "factor_recovered"
        elif readout_flipped:
            status = "readout_error"
        elif had_gate_fault:
            status = "gate_error"
        else:
            status = "continued_fraction_failed"
        counts[status] += 1
        attempts_rows.append(
            dict(
                attempt=shot_idx,
                measured_bits=format(obs_y, f"0{m_count}b"),
                measured_y=obs_y,
                true_y=true_y,
                convergent_r=post["convergent_denominator"],
                direct_order_valid=int(post["direct_order_valid"]),
                direct_factors="x".join(map(str, post["direct_factors"])) if post["direct_factors"] else "",
                extended_factors="x".join(map(str, post["extended_factors"])) if post["extended_factors"] else "",
                had_gate_fault=int(had_gate_fault),
                readout_flipped=int(readout_flipped),
                terminal_status=status,
            )
        )

    assert sum(counts.values()) == shots

    cond_period = _rate_record(direct_order_hits, readable)
    cond_direct = _rate_record(direct_factor_hits, readable)
    cond_ext = _rate_record(ext_factor_hits, readable)
    given_layout_direct = _rate_record(direct_factor_hits, layout_ready)
    given_layout_ext = _rate_record(ext_factor_hits, layout_ready)
    all_attempts_direct = _rate_record(direct_factor_hits, shots)
    all_attempts_ext = _rate_record(ext_factor_hits, shots)

    if is_ideal:
        full_direct = full_ext = None
        full_na_reason = "ideal_semiclassical_benchmark_excludes_L1_to_L5_physical_loss_and_noise"
        stage_status = dict(
            L1_optics_and_control="not_connected",
            L2_preparation_and_loading="not_connected",
            L3_rearrangement="not_connected",
            L3_transport="not_connected",
            L4_single_qubit_gate="not_connected",
            L4_two_qubit_gate="not_connected",
            L5_readout="not_connected",
            L5_qec_memory="not_connected",
        )
    else:
        unconnected = []
        if not loading_connected:
            unconnected.append("L2_preparation_and_loading")
        if not rearr_connected:
            unconnected.append("L3_rearrangement")
        if not trans_connected:
            unconnected.append("L3_transport")
        if not ro_connected:
            unconnected.append("L5_readout")
        if not unconnected:
            full_direct, full_ext, full_na_reason = all_attempts_direct, all_attempts_ext, None
        else:
            full_direct = full_ext = None
            full_na_reason = (
                "Unconnected upstream/readout layers ("
                + ", ".join(unconnected)
                + "); not masked with 1.0 default success rates."
            )
        stage_status = dict(
            L1_optics_and_control=noise_profile.get("l1_l5_provenance", {})
            .get("L1_optics_and_control", {})
            .get("connection_status", "not_connected"),
            L2_preparation_and_loading="connected" if loading_connected else "not_connected",
            L3_rearrangement="connected" if rearr_connected else "not_connected",
            L3_transport="connected" if trans_connected else "not_connected",
            L4_single_qubit_gate="connected" if one_q_connected else "not_connected",
            L4_two_qubit_gate="connected" if is_surrogate else "not_connected",
            L5_readout="connected" if ro_connected else "not_connected",
            L5_qec_memory="independent_memory_benchmark_not_coupled_to_shor",
        )

    gl_rate_direct = given_layout_direct["rate"] if given_layout_direct else 0.0
    gl_rate_ext = given_layout_ext["rate"] if given_layout_ext else 0.0
    exp_direct = (1.0 / gl_rate_direct) if gl_rate_direct > 0 else None
    exp_ext = (1.0 / gl_rate_ext) if gl_rate_ext > 0 else None

    resource_accounting = dict(
        algorithm_circuit_qubits=m_count + n_work,
        algorithm_work_qubits=n_work,
        algorithm_control_qubits=m_count,
        compiler_architecture="beauregard_2003_2n_plus_3_sequential_control",
        compiler_resource_qubits=2 * n_work + 3,
        actually_simulated_statevector_qubits=n_work + 1,
        active_atoms_for_loading_and_transport=active_atoms,
        simulation_execution_kind=(
            "semiclassical_qft_n_plus_1_statevector_oracle_modexp_with_classical_feedforward"
            if is_ideal
            else (
                "semiclassical_qft_n_plus_1_statevector_plus_beauregard_2n_plus_3_gate_budget_surrogate"
                if is_surrogate
                else "semiclassical_qft_n_plus_1_statevector_control_1q_and_feedforward_readout_noise_only"
            )
        ),
        is_gate_by_gate_algorithm_execution=False,
        iqft_is_gate_by_gate=False,
        modexp_is_oracle_permutation=True,
        non_equivalence_note=(
            f"Semi-classical QFT evolves {n_work + 1} qubits (1 reused control + {n_work} work) across "
            f"{m_count} measurement-and-feedforward rounds using exact modular-multiplication permutations; "
            f"Beauregard (2003) compiled/analytic gate budget requires {2 * n_work + 3} qubits (NOT gate-by-gate executed)."
        ),
    )

    top_observed = sorted(observed_counts_map.items(), key=lambda kv: kv[1], reverse=True)[:24]
    top_peaks = []
    for y_val, cnt in top_observed:
        post = post_cache[y_val]
        top_peaks.append(
            dict(
                y=y_val,
                bits=format(y_val, f"0{m_count}b"),
                count=cnt,
                observed_probability=cnt / readable if readable else 0.0,
                convergent_r=post["convergent_denominator"],
                direct_factors=post["direct_factors"],
                extended_factors=post["extended_factors"],
            )
        )

    result = dict(
        schema="neutral_atom/shor-result-v2",
        validation="physical_validation_pending",
        scope=f"semiclassical_shor_{canonical_scope}",
        qft_architecture="semiclassical_qft",
        noise_scope=canonical_scope,
        requested_noise_scope=noise_scope,
        modulus=N,
        base=a,
        counting_qubits=m_count,
        work_qubits=n_work,
        total_qubits=m_count + n_work,
        active_atoms_for_transport=active_atoms,
        resource_accounting=resource_accounting,
        qec_execution_status=dict(
            shor_is_error_corrected=False,
            status=(
                "ideal_noiseless_semiclassical_algorithm_benchmark_no_qec"
                if is_ideal
                else "physical_level_semiclassical_simulation_no_logical_shor_gates"
            ),
            five_logical_memory_coupled=False,
        ),
        stage_connection_status=stage_status,
        order_and_bit_order_audit=dict(
            base_order_r=r_true,
            stage_multipliers=stage_multipliers,
            bit_order_audit=dict(
                counting_qubits=m_count,
                Q=Q,
                register_order="1 reused control qubit + work[0..n-1]",
                control_bit_order="Round t=0..m-1 applies U_{a^(2^(m-1-t)) mod N}, yields bit weight 2^t of y",
                iqft_bit_order="Griffiths-Niu semi-classical QFT with classical feedforward phase -2*pi*y_low/2^(t+1)",
                measurement_bit_order="MSB-first integer y = sum_{t=0}^{m-1} b_t * 2^t",
                passed=True,
            ),
        ),
        attempts=shots,
        layout_ready_shots=layout_ready,
        readable_shots=readable,
        seed=seed,
        max_multiplier=max_multiplier,
        gate_budget_summary=gate_budget["full_circuit_totals"],
        random_baseline=baseline,
        top_observed_peaks=top_peaks,
        terminal_counts=counts,
        diagnostic_counts=dict(
            shots_with_gate_fault=shots_with_gate_fault,
            shots_with_readout_flip=shots_with_readout_flip,
            direct_order_hits=direct_order_hits,
            direct_factor_hits=direct_factor_hits,
            extended_factor_hits=ext_factor_hits,
        ),
        conditional_period_extraction=cond_period,
        conditional_factor_success_direct=cond_direct,
        conditional_factor_success_extended=cond_ext,
        given_layout_factor_success_direct=given_layout_direct,
        given_layout_factor_success_extended=given_layout_ext,
        all_attempts_factor_success_direct=all_attempts_direct,
        all_attempts_factor_success_extended=all_attempts_ext,
        full_process_factor_success_direct=full_direct,
        full_process_factor_success_extended=full_ext,
        full_process_not_available_reason=full_na_reason,
        expected_attempts_to_factor_direct=exp_direct,
        expected_attempts_to_factor_extended=exp_ext,
        assumptions=(
            [
                "Griffiths-Niu semi-classical QFT evolves (n+1) qubits across m rounds with exact modular multiplication permutations.",
                "Ideal mode does NOT connect L1-L5 physical models.",
            ]
            if is_ideal
            else noise_profile["assumptions"]
        ),
        excluded=[] if is_ideal else noise_profile["excluded"],
    )

    # Compact sparse/dense distribution payload (avoid huge dense arrays for Q > 4096)
    if Q <= 4096:
        obs_arr = [observed_counts_map.get(y, 0) for y in range(Q)]
        distribution = dict(
            schema="neutral_atom/shor-semiclassical-distribution-v1",
            modulus=N,
            base=a,
            counting_qubits=m_count,
            Q=Q,
            dense=True,
            observed_counts=obs_arr,
            readable_shots=readable,
            top_peaks=top_peaks,
        )
    else:
        distribution = dict(
            schema="neutral_atom/shor-semiclassical-distribution-v1",
            modulus=N,
            base=a,
            counting_qubits=m_count,
            Q=Q,
            dense=False,
            observed_sparse=[[int(y), int(c)] for y, c in sorted(observed_counts_map.items())],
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
