"""Deep fault-tolerant Shor-21 architecture study:
  1. Real Stim + PyMatching surface-code sampling across d = 3, 5, 7, (9) with fitted Lambda_Stim
  2. Exact non-Clifford gate audit on compiled Beauregard Shor-21 -> Clifford+T count (Ross-Selinger)
  3. Lattice-surgery routing ancillas + Bravyi-Haah / Litinski 15-to-1 magic-state factory overhead
  4. Total physical atom count, FT wall-clock runtime, and 1055 nm laser power linkage

Strictly maintains scientific red lines:
  - validation = 'physical_validation_pending'
  - shor_is_error_corrected = False (architecture projection + logical-level extrapolation, NOT
    physical-level Stim simulation of fault-tolerant Shor-21)
"""
from __future__ import annotations

import math

import numpy as np

from ....qec import memory_surface_code
from .arithmetic import compile_controlled_modmul_beauregard, compile_shor_gate_budget
from .nir_array import evaluate_large_array_architecture
from .qec_bridge import simulate_logical_extrapolated_shor


def sample_stim_surface_code_scaling(
    *,
    distances: tuple[int, ...] = (3, 5, 7),
    p_2q: float = 0.001,
    p_1q: float = 0.0002,
    p_ro: float = 0.001,
    p_leak_per_2q: float = 0.0001,
    round_time_s: float = 200e-6,
    idle_flip_rate_hz: float = 25.0,
    shots: int = 4000,
    seed: int = 20261224,
) -> dict:
    """Run real Stim + PyMatching rotated surface-code memory at d = 3, 5, 7, (9) (rounds = d).

    Fits the empirical exponential error suppression factor Lambda_Stim from measured points
    (using Rule-of-3 / Wilson upper bound when 0 logical errors occur at high distance).
    """
    idle_p = -0.75 * math.expm1(-2.0 * float(idle_flip_rate_hz) * float(round_time_s))
    rows = []
    fit_x: list[float] = []
    fit_y: list[float] = []

    for idx, d in enumerate(distances):
        d_int = int(d)
        bx = memory_surface_code(
            "x",
            distance=d_int,
            rounds=d_int,
            shots=shots,
            seed=seed + idx * 31 + 1,
            p_2q=p_2q,
            p_1q=p_1q,
            p_ro=p_ro,
            idle_p=idle_p,
            p_leak_per_2q=p_leak_per_2q,
            loss_handling="depolarize_bound",
        )
        bz = memory_surface_code(
            "z",
            distance=d_int,
            rounds=d_int,
            shots=shots,
            seed=seed + idx * 31 + 2,
            p_2q=p_2q,
            p_1q=p_1q,
            p_ro=p_ro,
            idle_p=idle_p,
            p_leak_per_2q=p_leak_per_2q,
            loss_handling="depolarize_bound",
        )
        ex = bx["logical_error"]
        ez = bz["logical_error"]
        tot_err = int(ex["errors"] + ez["errors"])
        tot_shots = int(ex["shots"] + ez["shots"])
        mean_d_rounds = tot_err / tot_shots
        # Per-round logical error rate eps_L = 1 - (1 - P_L)^(1/d)
        if tot_err > 0:
            per_round_est = 1.0 - (1.0 - min(0.999999, mean_d_rounds)) ** (1.0 / d_int)
            per_round_upper = 1.0 - (1.0 - min(0.999999, max(ex["wilson95"][1], ez["wilson95"][1]))) ** (1.0 / d_int)
            is_upper_bound = False
            if tot_err >= 3:
                fit_x.append(0.5 * (d_int + 1))
                fit_y.append(math.log(per_round_est))
        else:
            # 0 observed errors -> conservative Rule-of-3 / 95% upper bound: 3 / tot_shots over d rounds
            ub_d = min(0.5, 3.0 / tot_shots)
            per_round_est = None
            per_round_upper = 1.0 - (1.0 - ub_d) ** (1.0 / d_int)
            is_upper_bound = True

        rows.append(
            dict(
                distance=d_int,
                rounds=d_int,
                physical_qubits_per_patch=2 * d_int * d_int - 1,
                x_logical_error=ex,
                z_logical_error=ez,
                combined_errors=tot_err,
                combined_shots=tot_shots,
                per_round_logical_error_est=per_round_est,
                per_round_logical_error_upper95=per_round_upper,
                zero_errors_upper_bound_only=is_upper_bound,
            )
        )

    # Fit log(eps_L(d)) = intercept - ((d + 1) / 2) * log(Lambda_Stim)
    lambda_stim = None
    prefactor_c = None
    if len(fit_x) >= 2:
        slope, intercept = np.polyfit(np.asarray(fit_x), np.asarray(fit_y), 1)
        if slope < 0:
            lambda_stim = float(math.exp(-slope))
            prefactor_c = float(math.exp(intercept))
    elif len(fit_x) == 1 and len(rows) >= 2:
        # Use d=3 measured and d=5 upper bound to give a conservative lower bound on Lambda_Stim
        r0, r1 = rows[0], rows[1]
        e0 = r0["per_round_logical_error_est"] or r0["per_round_logical_error_upper95"]
        e1 = r1["per_round_logical_error_est"] or r1["per_round_logical_error_upper95"]
        if e0 and e1 and e1 < e0:
            step = 0.5 * (r1["distance"] - r0["distance"])
            lambda_stim = float((e0 / e1) ** (1.0 / step))
            prefactor_c = float(e0 * (lambda_stim ** (0.5 * (r0["distance"] + 1))))

    def project_per_round_error(d: int) -> float:
        if lambda_stim is not None and prefactor_c is not None and lambda_stim > 1.0:
            return min(0.5, float(prefactor_c) * (lambda_stim ** (-0.5 * (d + 1))))
        # Fallback if above threshold
        r0 = rows[0]
        return float(r0["per_round_logical_error_est"] or r0["per_round_logical_error_upper95"])

    for row in rows:
        row["fitted_per_round_error"] = project_per_round_error(row["distance"])

    return dict(
        schema="neutral_atom/stim-surface-code-scaling-v1",
        validation="physical_validation_pending",
        distances=list(distances),
        shots_per_basis=int(shots),
        noise_inputs=dict(
            p_2q=float(p_2q),
            p_1q=float(p_1q),
            p_ro=float(p_ro),
            p_leak_per_2q=float(p_leak_per_2q),
            round_time_s=float(round_time_s),
            idle_flip_rate_hz=float(idle_flip_rate_hz),
            per_round_depolarize1=idle_p,
        ),
        lambda_stim=round(lambda_stim, 3) if lambda_stim is not None else None,
        prefactor_c_stim=round(prefactor_c, 5) if prefactor_c is not None else None,
        below_threshold=bool(lambda_stim is not None and lambda_stim > 1.0),
        rows=rows,
    )


def count_beauregard_nonclifford_gates(
    N: int = 21,
    a: int = 2,
    m: int = 11,
    *,
    synthesis_eps: float = 1e-6,
) -> dict:
    """Count exact Clifford, T/T†, and arbitrary-angle non-Clifford rotations in compiled Beauregard Shor.

    Converts arbitrary Z-rotations to Clifford+T using the Ross-Selinger (gridsynth) synthesis
    scaling N_T(eps) = ceil(3 * log2(1/eps) + 9).
    """
    t_per_arbitrary_rot = int(math.ceil(3.0 * math.log2(1.0 / synthesis_eps) + 9.0))
    stage_cache: dict[int, tuple[int, int, int, int]] = {}

    total_cz = 0
    total_clifford_1q = 0
    total_exact_t = 0
    total_arbitrary_rot = 0

    for k in range(m):
        exponent = 1 << (m - 1 - k)
        a_pow = pow(a, exponent, N)
        if a_pow not in stage_cache:
            ops = compile_controlled_modmul_beauregard(a_pow, N)["ops"]
            cz = c1q = ex_t = arb = 0
            for op in ops:
                kind = op[0]
                if kind == "cz":
                    cz += 1
                elif kind in ("h", "x"):
                    c1q += 1
                elif kind in ("p", "rz"):
                    theta = (float(op[2]) % (2.0 * math.pi))
                    # Check multiples of pi/2 (Clifford) vs odd multiples of pi/4 (T / T†)
                    q_quarter = theta / (math.pi / 4.0)
                    nearest = round(q_quarter)
                    if abs(q_quarter - nearest) < 1e-7:
                        if nearest % 2 == 0:
                            c1q += 1
                        else:
                            ex_t += 1
                    else:
                        arb += 1
            stage_cache[a_pow] = (cz, c1q, ex_t, arb)
        cz, c1q, ex_t, arb = stage_cache[a_pow]
        total_cz += cz
        total_clifford_1q += c1q
        total_exact_t += ex_t
        total_arbitrary_rot += arb

    # Semi-classical QFT adds at most (m - 1) arbitrary classical feed-forward phase rotations
    total_arbitrary_rot += max(0, m - 1)
    total_clifford_1q += 2 * m  # initial and final H per semi-classical round

    total_t_gates = total_exact_t + total_arbitrary_rot * t_per_arbitrary_rot
    return dict(
        schema="neutral_atom/beauregard-nonclifford-audit-v1",
        modulus=N,
        base=a,
        counting_qubits=m,
        beauregard_logical_qubits=2 * N.bit_length() + 3,
        synthesis_epsilon=float(synthesis_eps),
        t_gates_per_arbitrary_rotation=t_per_arbitrary_rot,
        cz_count=total_cz,
        clifford_1q_count=total_clifford_1q,
        exact_t_rotations=total_exact_t,
        arbitrary_angle_rotations=total_arbitrary_rot,
        estimated_total_t_gates=total_t_gates,
        note=(
            "Counts every non-Clifford P/Rz angle in the compiled Draper-QFT Beauregard circuit "
            "(which uses many small-angle pi/2^k Fourier rotations; switching to carry-ripple Toffoli adders "
            "reduces arbitrary rotations at the cost of extra ancilla qubits)."
        ),
    )


def estimate_ft_shor21_full_architecture(
    N: int = 21,
    a: int = 2,
    m: int = 11,
    *,
    p_2q: float = 0.001,
    p_1q: float = 0.0002,
    p_ro: float = 0.001,
    p_leak_per_2q: float = 0.0001,
    round_time_s: float = 200e-6,
    idle_flip_rate_hz: float = 25.0,
    routing_overhead_factor: float = 1.6,
    synthesis_eps: float = 1e-6,
    target_algorithm_success: float = 0.5,
    stim_shots: int = 4000,
    seed: int = 20261224,
) -> dict:
    """Full FT Shor-21 architectural resource model combining real Stim scaling, routing,
    15-to-1 magic-state distillation factories, runtime, and 1055 nm laser power budget.
    """
    gb = compile_shor_gate_budget(N, a, m)
    nc = count_beauregard_nonclifford_gates(N, a, m, synthesis_eps=synthesis_eps)
    stim_sc = sample_stim_surface_code_scaling(
        distances=(3, 5, 7),
        p_2q=p_2q,
        p_1q=p_1q,
        p_ro=p_ro,
        p_leak_per_2q=p_leak_per_2q,
        round_time_s=round_time_s,
        idle_flip_rate_hz=idle_flip_rate_hz,
        shots=stim_shots,
        seed=seed,
    )

    n_data_logical = int(gb["beauregard_total_qubits"])  # 13 for N=21
    n_routing_logical = max(n_data_logical, int(math.ceil(n_data_logical * (routing_overhead_factor - 1.0))))
    n_core_patches = n_data_logical + n_routing_logical
    total_t = int(nc["estimated_total_t_gates"])
    total_logical_ops = int(gb["full_circuit_totals"]["cz_count"]) + total_t

    # Target per-logical-operation error budget
    p_fail_budget = 1.0 - float(target_algorithm_success)
    p_magic_target = (0.25 * p_fail_budget) / max(1, total_t)
    p_clifford_target_per_cycle = (0.5 * p_fail_budget) / max(1, total_logical_ops * n_core_patches)

    # Choose data code distance d* using Stim-fitted Lambda_Stim
    lam = stim_sc["lambda_stim"]
    pref_c = stim_sc["prefactor_c_stim"]
    if lam is not None and pref_c is not None and lam > 1.0:
        # Solve pref_c * lam^(-(d+1)/2) <= p_clifford_target_per_cycle
        if pref_c <= p_clifford_target_per_cycle:
            d_data = 3
        else:
            d_raw = int(math.ceil(2.0 * (math.log(pref_c / p_clifford_target_per_cycle) / math.log(lam)) - 1.0))
            d_data = max(3, d_raw if d_raw % 2 == 1 else d_raw + 1)
    else:
        d_data = None

    # 15-to-1 Bravyi-Haah / Litinski magic-state distillation (p_out ≈ 35 * p_in^3 per level)
    p_in_magic = min(0.5, float(p_2q) + float(p_leak_per_2q))
    p_l1 = min(0.5, 35.0 * (p_in_magic ** 3))
    p_l2 = min(0.5, 35.0 * (p_l1 ** 3))

    if p_l1 <= p_magic_target:
        distill_levels = 1
        p_magic_out = p_l1
        # Litinski (2019) compact 15-to-1 factory: ~11 surface-code tiles at d_f, 1 state / (6 * d_f rounds)
        d_f1 = max(3, (d_data // 2) | 1) if d_data is not None else 7
        factory_tiles = 11
        factory_phys_qubits = factory_tiles * (2 * d_f1 * d_f1 - 1)
        cycles_per_t = 6 * d_f1
        factory_desc = f"1-level Litinski 15-to-1 (d_f={d_f1}, 11 tiles, p_out={p_l1:.2e})"
    else:
        distill_levels = 2
        p_magic_out = p_l2
        d_f1 = max(3, (d_data // 3) | 1) if d_data is not None else 5
        d_f2 = max(5, d_data - 2 if (d_data is not None and d_data >= 7) else 7)
        # 4 level-1 factories feeding 1 level-2 factory (~11 tiles each)
        factory_phys_qubits = 4 * 11 * (2 * d_f1 * d_f1 - 1) + 11 * (2 * d_f2 * d_f2 - 1)
        cycles_per_t = 6 * d_f2
        factory_desc = f"2-level (15-to-1)^2 (4x L1 d={d_f1} + 1x L2 d={d_f2}, p_out={p_l2:.2e})"

    if d_data is not None:
        q_per_patch = 2 * d_data * d_data - 1
        data_phys = n_data_logical * q_per_patch
        routing_phys = n_routing_logical * q_per_patch
        total_phys = data_phys + routing_phys + factory_phys_qubits
        # Runtime: each T-state takes cycles_per_t syndrome rounds (single factory stream), plus logical CZ cycles
        t_factory_time_s = total_t * cycles_per_t * float(round_time_s)
        clifford_time_s = int(gb["full_circuit_totals"]["circuit_depth"]) * d_data * float(round_time_s)
        est_wall_time_s = max(t_factory_time_s, clifford_time_s)
        # Required static traps at 50% loading (with 1.15x spare margin)
        req_traps_p50 = int(math.ceil(total_phys * 2.15))
        nir_rb = evaluate_large_array_architecture(
            "Rb87", wavelength_nm=1055.0, n_sites=req_traps_p50, optical_throughput=0.35
        )
        nir_cs = evaluate_large_array_architecture(
            "Cs133", wavelength_nm=1055.0, n_sites=req_traps_p50, optical_throughput=0.35
        )
    else:
        q_per_patch = data_phys = routing_phys = total_phys = None
        t_factory_time_s = clifford_time_s = est_wall_time_s = None
        req_traps_p50 = None
        nir_rb = nir_cs = None

    # Logical-level Shor-21 extrapolation using Stim-fitted scaling
    shor_ext = simulate_logical_extrapolated_shor(
        N=N, a=a, m=m,
        physical_2q_error=min(1.0, p_2q + p_leak_per_2q),
        distances=(1, 3, 5, 7, 9),
        shots_per_distance=160,
        seed=seed + 900,
    )

    return dict(
        schema="neutral_atom/ft-shor21-full-architecture-v1",
        validation="physical_validation_pending",
        coupled_to_physical_stim_shor=False,
        shor_is_error_corrected=False,
        modulus=N,
        base=a,
        counting_qubits=m,
        stim_surface_code_scaling=stim_sc,
        nonclifford_audit=nc,
        architecture_totals=dict(
            data_logical_qubits=n_data_logical,
            routing_ancilla_logical_qubits=n_routing_logical,
            required_data_distance=d_data,
            physical_qubits_per_data_patch=q_per_patch,
            data_physical_qubits=data_phys,
            routing_physical_qubits=routing_phys,
            distillation_levels=distill_levels,
            magic_state_p_target=p_magic_target,
            magic_state_p_out=p_magic_out,
            magic_state_factory_description=factory_desc,
            magic_state_factory_physical_qubits=factory_phys_qubits,
            total_physical_qubits=total_phys,
            required_static_traps_at_p50=req_traps_p50,
            estimated_t_factory_time_s=round(t_factory_time_s, 3) if t_factory_time_s is not None else None,
            estimated_clifford_time_s=round(clifford_time_s, 3) if clifford_time_s is not None else None,
            estimated_ft_runtime_s=round(est_wall_time_s, 3) if est_wall_time_s is not None else None,
        ),
        nir_1055nm_rb87_budget=nir_rb,
        nir_1055nm_cs133_budget=nir_cs,
        logical_shor21_extrapolation=shor_ext,
        scientific_boundary_note=(
            "Full fault-tolerant Shor-21 architectural projection combining real Stim d=3..7 surface-code "
            "sampling, exact Beauregard non-Clifford angle counting, Litinski 15-to-1 magic-state factory "
            "overhead, and 1055 nm dipole-trap power budgeting. Does NOT simulate physical-level Shor-21 in Stim."
        ),
    )
