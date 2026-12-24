"""Tests for Shor P0-P3 upgrades: L1 feasibility, native L3 rearrangement, RB5000 adapter,
true gate-by-gate Beauregard 2n+3 native 1Q+CZ simulator, and FT QEC threshold bridge.
"""
from __future__ import annotations

from pathlib import Path

import pytest

from neutral_atom.layers.l5_circuit.shor import (
    assess_l1_feasibility,
    compile_shor_gate_budget,
    estimate_ft_shor_bridge,
    execute_shor,
    load_l1_l5_noise_profile,
    load_rb5000_rearrangement_summary,
    run_beauregard_gate_by_gate,
    run_native_shor_rearrangement_benchmark,
    verify_beauregard_stage_unitary,
)

ROOT = Path(__file__).resolve().parents[1]
REF_CE = ROOT / "results/week2/d_handoff/ce"
RB5000_SUMMARY = ROOT / "results/rb5000/summary.json"


def test_p1_l1_feasibility_flags_power_and_waist_gaps():
    # Current 53S/70S bench SLM is 2.0 mW and blue420 waist is 12 um -> insufficient for 44 sites / 16q gate zone
    f = assess_l1_feasibility(
        dict(
            static_slm_delivered_mW=2.0,
            blue420_waist_um=12.0,
            infrared1013_waist_um=15.0,
            local_imaging_waist_um=100.0,
        ),
        required_atoms=16,
        reservoir_sites=44,
    )
    assert f["status"] == "hardware_upgrade_required"
    assert f["slm_power_sufficient"] is False
    assert f["rydberg_waist_covers_gate_zone"] is False
    assert f["imaging_covers_reservoir"] is True
    assert f["required_slm_power_mw"] == pytest.approx(44 * 1.6324, rel=1e-4)

    # Upgraded bench envelope for a compact 2x2 array (within 12.3x9.2 um ROI & 16.2 um AOD) passes linear check
    f_ok = assess_l1_feasibility(
        dict(
            static_slm_delivered_mW=500.0,
            blue420_waist_um=40.0,
            infrared1013_waist_um=40.0,
            local_imaging_waist_um=120.0,
        ),
        required_atoms=4,
        reservoir_sites=4,
    )
    assert f_ok["status"] == "envelope_met_uncalibrated"
    assert f_ok["slm_power_sufficient"] is True
    assert f_ok["bench_hard_bounds"]["roi_covers_reservoir"] is True
    assert f_ok["bench_hard_bounds"]["aod_covers_reservoir"] is True

    # 44-site reservoir exceeds repo 12.3x9.2 um ROI & 16.2 um AOD hard bounds even with 500 mW SLM
    f_large = assess_l1_feasibility(
        dict(static_slm_delivered_mW=500.0, blue420_waist_um=40.0, infrared1013_waist_um=40.0, local_imaging_waist_um=120.0),
        required_atoms=16,
        reservoir_sites=44,
    )
    assert f_large["status"] == "hardware_upgrade_required"
    assert f_large["bench_hard_bounds"]["roi_covers_reservoir"] is False
    assert f_large["bench_hard_bounds"]["aod_covers_reservoir"] is False


def test_p1_native_shor_rearrangement_and_rb5000_adapter():
    bench = run_native_shor_rearrangement_benchmark(16, 44, p_load=0.5, trials=25, seed=7)
    assert bench["insufficient_atoms"] + bench["geometry_succeeded"] + bench["geometry_failed"] == 25
    assert bench["eligible_trials"] == bench["geometry_succeeded"] + bench["geometry_failed"]
    assert 0.0 <= bench["failure_rate"] <= 1.0
    assert bench["geometry_succeeded"] > 0

    if RB5000_SUMMARY.is_file():
        rb = load_rb5000_rearrangement_summary(RB5000_SUMMARY)
        assert rb["total_trials"] == 1000
        assert rb["failure_rate"] == pytest.approx(0.069, abs=1e-6)

        prof_rb = load_l1_l5_noise_profile(
            REF_CE,
            rearrangement_mode="external_batch_report",
            rearrangement_report=RB5000_SUMMARY,
        )
        assert prof_rb["rearrangement"]["connected"] is True
        assert prof_rb["rearrangement"]["failure_rate"] == pytest.approx(0.069, abs=1e-6)

    prof_native = load_l1_l5_noise_profile(
        REF_CE,
        rearrangement_mode="native_shor_planner",
        reservoir_sites=44,
        rearrangement_trials=20,
        required_atoms=16,
    )
    assert prof_native["rearrangement"]["connected"] is True
    assert prof_native["rearrangement"]["source"] == "connected_native_shor_l3_planner"
    assert "l1_feasibility" in prof_native


def test_p2_beauregard_stage_unitary_and_true_gate_by_gate_shor15_and_shor21(tmp_path):
    # 1. Exact native 1Q+CZ unitary check for N=15 (11q) and N=21 (13q)
    chk15 = verify_beauregard_stage_unitary(7, 15)
    assert chk15["passed"] is True
    assert chk15["total_qubits"] == 11
    assert chk15["max_amplitude_error"] < 1e-11
    assert chk15["max_ancilla_residual_probability"] < 1e-11

    chk21 = verify_beauregard_stage_unitary(2, 21, test_inputs=[1, 2, 10])
    assert chk21["passed"] is True
    assert chk21["total_qubits"] == 13
    assert chk21["max_amplitude_error"] < 1e-11

    # 2. Ideal true gate-by-gate Shor-15 (11q, 12 shots) recovers factors 3*5 cleanly
    out15 = run_beauregard_gate_by_gate(15, 7, 8, shots=12, seed=42)
    res15 = out15["result"]
    assert res15["resource_accounting"]["is_gate_by_gate_algorithm_execution"] is True
    assert res15["resource_accounting"]["actually_simulated_statevector_qubits"] == 11
    assert sum(res15["terminal_counts"].values()) == 12
    assert res15["terminal_counts"]["factor_recovered"] >= 4
    assert res15["gate_by_gate_verification"]["max_ancilla_residual_probability_ideal"] < 1e-11

    # 3. Noisy true gate-by-gate Shor-15 with 70S-CE noise (fast due to early absorbing leakage)
    prof = load_l1_l5_noise_profile(REF_CE)
    out15_noisy = run_beauregard_gate_by_gate(
        15, 7, 8, noise_profile=prof, noise_scope="full_compiled_gate_budget", shots=10, seed=42
    )
    res15_n = out15_noisy["result"]
    assert sum(res15_n["terminal_counts"].values()) == 10
    assert res15_n["terminal_counts"]["gate_leakage"] > 0
    assert res15_n["full_process_factor_success_extended"] is None

    # 4. Unified execute_shor CLI/pipeline path with beauregard_gate_by_gate
    cfg = tmp_path / "shor15_bg.json"
    cfg.write_text(
        '{"schema":"neutral_atom/shor-config-v1","modulus":15,"base":7,"counting_qubits":8,'
        '"qft_architecture":"beauregard_gate_by_gate","shots":6,"seed":42,"noise_scope":"ideal"}',
        encoding="utf-8",
    )
    run_out = tmp_path / "run_bg"
    rep = execute_shor(cfg, run_out, ideal_only=True)
    assert rep["shor"]["qft_architecture"] == "beauregard_gate_by_gate"
    assert (run_out / "L5/shor/beauregard_distribution.json").is_file()


def test_p3_ft_shor_bridge_honest_above_and_below_threshold():
    gb = compile_shor_gate_budget(21, 2, 11)
    # 70S-CE physical 2Q error+leakage ~3.2% (> 1% threshold)
    br_above = estimate_ft_shor_bridge(
        gb,
        observed_d3_logical_error_per_cycle=0.0186,
        observed_physical_2q_error=0.032,
    )
    assert br_above["shor_is_error_corrected"] is False
    assert br_above["coupled_to_shor_circuit"] is False
    assert br_above["current_hardware_assessment"]["below_threshold"] is False
    assert br_above["current_hardware_assessment"]["required_odd_distance"] is None
    assert br_above["d3_to_target_gap_ratio"] > 500
    # Subthreshold milestone at 0.1% physical 2Q error yields concrete odd distance d* >= 5
    m_1e3 = next(m for m in br_above["subthreshold_milestones"] if m["physical_2q_error"] == pytest.approx(1e-3))
    assert m_1e3["below_threshold"] is True
    assert m_1e3["required_odd_distance"] >= 5
    assert m_1e3["required_odd_distance"] % 2 == 1
    assert m_1e3["data_patch_physical_qubits_beauregard"] == 13 * (2 * m_1e3["required_odd_distance"] ** 2 - 1)
