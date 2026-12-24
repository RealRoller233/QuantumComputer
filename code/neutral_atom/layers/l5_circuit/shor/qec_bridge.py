"""Quantitative fault-tolerant resource & threshold bridge between d=3 memories and Shor-21.

Strictly maintains scientific red lines:
- shor_is_error_corrected = False (no end-to-end logical Shor gates or lattice surgery are simulated)
- Uses the repository's actual compiled Beauregard gate budget + measured d=3 memory rates to
  quantify the exact distance d*, physical-error threshold gap, and physical-qubit scale required.
"""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np

from ....io import read
from ....qec import compare_multi_patch_memory
from ....qec_mapping import build_extended_noise


def estimate_ft_shor_bridge(
    gate_budget: dict,
    *,
    observed_d3_logical_error_per_cycle: float | None = None,
    observed_physical_2q_error: float | None = None,
    target_algorithm_success: float = 0.5,
    threshold_2q_error: float = 0.01,
    prefactor_c: float = 0.1,
) -> dict:
    """Estimate logical error budget, required code distance d*, and physical qubit scale for Shor.

    Uses standard rotated surface-code exponential suppression heuristic:
        p_L(d) ≈ prefactor_c * (p_phys / p_th)^((d + 1) / 2)
    and 2*d^2 - 1 physical qubits per logical data patch (explicitly excluding magic-state
    distillation factory overhead, which is reported separately as a note).
    """
    totals = gate_budget.get("full_circuit_totals", gate_budget)
    cz_count = int(totals.get("cz_count", 0))
    one_q_count = int(totals.get("single_qubit_count", 0))
    total_ops = max(1, cz_count + one_q_count)
    n_logical_beauregard = int(gate_budget.get("beauregard_total_qubits", 13))
    n_logical_standard = int(gate_budget.get("standard_qft_oracle_qubits", 16))
    modulus = int(gate_budget.get("modulus", 21))

    # Target per-logical-operation error budget so exp(-N_ops * p_L) >= target_algorithm_success
    p_l_target_per_cz = -math.log(target_algorithm_success) / max(1, cz_count)
    p_l_target_per_op = -math.log(target_algorithm_success) / total_ops

    gap_ratio = None
    if observed_d3_logical_error_per_cycle is not None and p_l_target_per_cz > 0:
        gap_ratio = float(observed_d3_logical_error_per_cycle) / p_l_target_per_cz

    def _distance_for_p_phys(p_phys: float) -> dict:
        if p_phys >= threshold_2q_error:
            return dict(
                physical_2q_error=float(p_phys),
                below_threshold=False,
                suppression_factor_lambda=round(threshold_2q_error / p_phys, 4) if p_phys > 0 else None,
                required_odd_distance=None,
                physical_qubits_per_patch=None,
                data_patch_physical_qubits_beauregard=None,
                data_patch_physical_qubits_standard_qpe=None,
                note="Above rotated surface-code threshold (~1%); increasing code distance d does not suppress logical errors.",
            )
        lam = threshold_2q_error / p_phys
        # Solve prefactor_c * lam^(-(d+1)/2) <= p_l_target_per_cz
        if prefactor_c <= p_l_target_per_cz:
            d_req = 3
        else:
            ratio = math.log(prefactor_c / p_l_target_per_cz) / math.log(lam)
            d_raw = int(math.ceil(2.0 * ratio - 1.0))
            d_req = max(3, d_raw if d_raw % 2 == 1 else d_raw + 1)
        q_per_patch = 2 * d_req * d_req - 1
        return dict(
            physical_2q_error=float(p_phys),
            below_threshold=True,
            suppression_factor_lambda=round(lam, 3),
            required_odd_distance=d_req,
            physical_qubits_per_patch=q_per_patch,
            data_patch_physical_qubits_beauregard=n_logical_beauregard * q_per_patch,
            data_patch_physical_qubits_standard_qpe=n_logical_standard * q_per_patch,
            note=(
                f"d={d_req} rotated surface code ({q_per_patch} physical qubits/patch); "
                "excludes routing ancillas and non-Clifford T/Toffoli magic-state factories."
            ),
        )

    current_assessment = (
        _distance_for_p_phys(float(observed_physical_2q_error))
        if observed_physical_2q_error is not None
        else None
    )
    milestones = [_distance_for_p_phys(p) for p in (5e-3, 3e-3, 1e-3, 3e-4)]

    return dict(
        schema="neutral_atom/shor-ft-qec-bridge-v1",
        validation="physical_validation_pending",
        coupled_to_shor_circuit=False,
        shor_is_error_corrected=False,
        modulus=modulus,
        compiled_cz_count=cz_count,
        compiled_total_gates=total_ops,
        beauregard_logical_qubits=n_logical_beauregard,
        standard_qpe_logical_qubits=n_logical_standard,
        target_algorithm_success=float(target_algorithm_success),
        threshold_2q_error_assumption=float(threshold_2q_error),
        required_logical_error_per_cz=p_l_target_per_cz,
        required_logical_error_per_gate=p_l_target_per_op,
        observed_d3_logical_error_per_cycle=observed_d3_logical_error_per_cycle,
        d3_to_target_gap_ratio=gap_ratio,
        current_hardware_assessment=current_assessment,
        subthreshold_milestones=milestones,
        scientific_boundary_note=(
            "Analytical fault-tolerant resource projection only. Five d=3 memory patches (85 physical qubits) "
            "demonstrate independent storage cycles and CANNOT execute end-to-end fault-tolerant Shor-21, "
            "which additionally requires cross-patch lattice surgery and non-Clifford magic-state distillation."
        ),
    )


def compare_qec_memory_candidates(
    candidate_runs: dict[str, Path],
    *,
    gate_budget: dict,
    shots: int = 2000,
    seed: int = 42,
    n_patches: int = 5,
    work_dir: Path,
) -> dict:
    """Compare independent 5-patch d=3 memory across multiple upstream physics runs (e.g. CE, Cold, short-range)."""
    rows = []
    for label, run_path in candidate_runs.items():
        run_path = Path(run_path)
        mapping_path = run_path / "L4/mapping.json"
        if not mapping_path.is_file():
            continue
        mapping = read(mapping_path)
        comp_path = run_path / "L5/comparison.json"
        report_path = run_path / "report.json"
        report = read(report_path) if report_path.is_file() else {}
        comp_ref = read(comp_path) if comp_path.is_file() else report.get("comparison", {})
        rounds = int(comp_ref.get("rounds", 3))
        duration_s = float(comp_ref.get("duration_s", 60e-6))
        round_time_s = duration_s / rounds if rounds > 0 else 20e-6
        bare_exact = comp_ref.get("bare_exact")
        if bare_exact is not None and 0.0 < float(bare_exact) < 0.5 and duration_s > 0:
            idle_rate = -math.log1p(-2.0 * float(bare_exact)) / (2.0 * duration_s)
        else:
            idle_rate = 20.0

        optics = None
        for cand in (run_path / "L4/raman_schedule.json", run_path / "L1/optical_schedule.json"):
            if cand.is_file():
                optics = read(cand)
                break
        raman_npz = None
        npz_path = run_path / "L4/raman_thermal.npz"
        if npz_path.is_file():
            with np.load(npz_path, allow_pickle=False) as z:
                raman_npz = {k: z[k].copy() for k in z.files}
        cam_path = run_path / "L5/camera.json"
        camera = read(cam_path) if cam_path.is_file() else report.get("camera")
        ext_noise = build_extended_noise(
            mapping, optics=optics, raman_npz=raman_npz, camera=camera, loss_mode="depolarize_bound"
        )
        sub_out = Path(work_dir) / f"cmp_{label}"
        ext_rep = compare_multi_patch_memory(
            sub_out,
            dict(rounds=rounds, idle_flip_rate_hz=idle_rate),
            dict(round_time_s=round_time_s),
            dict(shots=shots, seed=seed),
            extended_noise=ext_noise,
            n_patches=n_patches,
        )
        p_cz_tot = float(sum(mapping["cz_conditional_pauli_probabilities"].values()) - mapping["cz_conditional_pauli_probabilities"]["II"]) + float(mapping["leakage_probability_excluded"])
        mean_x = float(ext_rep["bases"]["x"]["mean_single_patch_encoded_rate"])
        mean_z = float(ext_rep["bases"]["z"]["mean_single_patch_encoded_rate"])
        mean_d3 = 0.5 * (mean_x + mean_z)
        bridge = estimate_ft_shor_bridge(
            gate_budget,
            observed_d3_logical_error_per_cycle=mean_d3,
            observed_physical_2q_error=min(1.0, p_cz_tot),
        )
        rows.append(dict(
            candidate=label,
            source_run=run_path.as_posix(),
            physical_2q_error_plus_leakage=min(1.0, p_cz_tot),
            x_single_patch_rate=mean_x,
            z_single_patch_rate=mean_z,
            x_joint_5patch_rate=float(ext_rep["bases"]["x"]["joint_all_patches_error_encoded"]["rate"]),
            z_joint_5patch_rate=float(ext_rep["bases"]["z"]["joint_all_patches_error_encoded"]["rate"]),
            below_threshold=bridge["current_hardware_assessment"]["below_threshold"],
            required_odd_distance=bridge["current_hardware_assessment"]["required_odd_distance"],
            d3_to_target_gap_ratio=bridge["d3_to_target_gap_ratio"],
        ))
    return dict(
        schema="neutral_atom/shor-qec-candidate-comparison-v1",
        validation="physical_validation_pending",
        coupled_to_shor_circuit=False,
        shor_is_error_corrected=False,
        n_patches=n_patches,
        shots=shots,
        candidates=rows,
    )


def simulate_logical_extrapolated_shor(
    N: int = 21,
    a: int = 2,
    m: int = 11,
    *,
    physical_2q_error: float = 1e-3,
    threshold_2q_error: float = 0.01,
    prefactor_c: float = 0.1,
    distances: tuple[int, ...] = (1, 3, 5, 7, 9),
    shots_per_distance: int = 200,
    seed: int = 42,
) -> dict:
    """Track C: Logical-level Shor QEC extrapolation comparing bare (d=1) vs surface-code d=3,5,7,9.

    Feeds projected surface-code logical error p_L(d) into the non-cheating semi-classical Shor
    simulator (beauregard_gate_budget_surrogate). Explicitly labeled as logical-rate extrapolation
    only (NOT physical-level Stim execution of fault-tolerant Shor).
    """
    from .arithmetic import compile_shor_gate_budget
    from .semiclassical import run_semiclassical_shor

    gb = compile_shor_gate_budget(N, a, m)
    n_logical_beau = int(gb["beauregard_total_qubits"])
    lam = (threshold_2q_error / physical_2q_error) if physical_2q_error > 0 else float("inf")
    below_th = bool(physical_2q_error < threshold_2q_error)

    rows = []
    for idx, d in enumerate(distances):
        if d == 1:
            p_eff = float(physical_2q_error)
            q_per_patch = 1
        else:
            if not below_th:
                p_eff = min(0.5, float(physical_2q_error))
            else:
                p_eff = min(0.5, float(prefactor_c) * (float(physical_2q_error) / float(threshold_2q_error)) ** ((d + 1) / 2.0))
            q_per_patch = 2 * d * d - 1

        # Build a synthetic logical-gate-rate noise profile (no unheralded physical transport/loading loss)
        p15 = [p_eff / 15.0] * 15
        logical_prof = dict(
            schema="neutral_atom/shor-logical-extrapolation-profile-v1",
            validation="physical_validation_pending",
            source_run=f"logical_extrapolation:p_phys={physical_2q_error}:d={d}",
            loading=dict(connected=False, mode="not_connected", p_load=None, reservoir_sites=None, source="not_connected"),
            rearrangement=dict(connected=False, mode="not_connected", failure_rate=None, source="not_connected"),
            transport=dict(connected=True, per_atom_initially_bound=1.0, per_atom_conditional_retention=1.0, source="logical_level_no_transport"),
            cz_gate=dict(
                connected=True,
                conditional_pauli_15=p15,
                conditional_error_probability=p_eff,
                leakage_probability=0.0,
                total_error_plus_leakage=p_eff,
                duration_s=302.4e-9,
                source=f"surface_code_d{d}_extrapolation",
            ),
            single_qubit_gate=dict(connected=True, y_error_probability=p_eff * 0.1, duration_s=100e-9, source=f"surface_code_d{d}_extrapolation"),
            readout=dict(
                connected=True,
                dark_survival_per_atom=1.0,
                bright_survival_per_atom=1.0,
                flip_0_to_1=min(0.5, p_eff),
                flip_1_to_0=min(0.5, p_eff),
                symmetric_flip_rate=min(0.5, p_eff),
                exposure_s=150e-6,
                source=f"surface_code_d{d}_extrapolation",
            ),
            assumptions=["Logical-level error-rate extrapolation only; excludes physical-level routing and magic-state distillation."],
            excluded=["physical_level_stim_shor_execution", "magic_state_distillation"],
        )
        out = run_semiclassical_shor(
            N,
            a,
            m,
            noise_profile=logical_prof,
            noise_scope="beauregard_gate_budget_surrogate",
            shots=shots_per_distance,
            seed=seed + idx * 17,
        )["result"]
        gl_e = out["given_layout_factor_success_extended"]
        gl_d = out["given_layout_factor_success_direct"]
        rows.append(
            dict(
                distance=int(d),
                is_bare=(d == 1),
                physical_qubits_per_patch=q_per_patch,
                data_patch_physical_qubits_beauregard=n_logical_beau * q_per_patch,
                effective_logical_2q_error=p_eff,
                extended_factor_success=gl_e,
                direct_factor_success=gl_d,
            )
        )

    return dict(
        schema="neutral_atom/shor-logical-qec-extrapolation-v1",
        validation="physical_validation_pending",
        model_kind="logical_error_rate_extrapolation_only",
        coupled_to_physical_stim_shor=False,
        shor_is_error_corrected=False,
        modulus=N,
        base=a,
        counting_qubits=m,
        compiled_cz_count=int(gb["full_circuit_totals"]["cz_count"]),
        beauregard_logical_qubits=n_logical_beau,
        physical_2q_error=float(physical_2q_error),
        threshold_2q_error=float(threshold_2q_error),
        below_threshold=below_th,
        suppression_factor_lambda=round(lam, 3) if math.isfinite(lam) else None,
        shots_per_distance=int(shots_per_distance),
        rows=rows,
        disclaimer=(
            "逻辑错误率外推模型（将表面码每逻辑门错误率 p_L(d) 代入非作弊半经典 Shor 线路），"
            "并非物理级逐原子表面码 Shor 执行，不含魔态蒸馏开销，结果待硬件标定。"
        ),
    )
