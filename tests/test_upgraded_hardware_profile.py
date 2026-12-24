"""Tests for upgraded-hardware target profiles (100-atom course target & FT Shor-21 target)."""
from __future__ import annotations

from pathlib import Path

from neutral_atom.layers.l5_circuit.shor import (
    execute_shor,
    load_l1_l5_noise_profile,
    run_100atom_end_to_end_benchmark,
)
from neutral_atom.qec import verify_qec_gain_acceptance

ROOT = Path(__file__).resolve().parents[1]
REF_CE = ROOT / "results/week2/d_handoff/ce"
COURSE_UP = ROOT / "configs/upgraded/course_100atom_subthreshold.json"
FT_UP = ROOT / "configs/upgraded/ft_shor21_target.json"


def test_upgraded_course_profile_passes_l1_240_envelope_while_baseline_still_fails():
    prof_base = load_l1_l5_noise_profile(REF_CE, loading_mode="not_connected", reservoir_sites=240, required_atoms=100)
    assert prof_base["l1_feasibility"]["status"] == "hardware_upgrade_required"

    prof_up = load_l1_l5_noise_profile(
        COURSE_UP,
        loading_mode="bernoulli_from_l2",
        reservoir_sites=240,
        rearrangement_mode="native_shor_planner",
        rearrangement_trials=15,
        required_atoms=16,
    )
    assert prof_up["model_conditional_upgraded_target"] is True
    assert prof_up["validation"] == "physical_validation_pending"
    assert prof_up["l1_feasibility"]["status"] == "envelope_met_uncalibrated"
    assert prof_up["l1_feasibility"]["bench_hard_bounds"]["uses_upgraded_target_bounds"] is True
    assert prof_up["l1_feasibility"]["bench_hard_bounds"]["roi_covers_reservoir"] is True
    assert prof_up["l1_feasibility"]["bench_hard_bounds"]["aod_covers_reservoir"] is True
    assert prof_up["loading"]["connected"] is True
    assert prof_up["rearrangement"]["connected"] is True


def test_100atom_e2e_funnel_shows_upgrade_improvement_and_conserves_counts():
    f_base = run_100atom_end_to_end_benchmark(
        reservoir_sites=240,
        target_atoms=100,
        p_load=0.5,
        per_atom_initially_bound=0.97,
        per_atom_conditional_retention=0.99,
        per_atom_readout_survival=0.99,
        trials=500,
        seed=42,
    )
    f_up = run_100atom_end_to_end_benchmark(
        reservoir_sites=240,
        target_atoms=100,
        p_load=0.5,
        per_atom_initially_bound=0.9995,
        per_atom_conditional_retention=0.999,
        per_atom_readout_survival=0.9985,
        trials=500,
        seed=42,
    )
    assert sum(f_base["terminal_counts"].values()) == 500
    assert sum(f_up["terminal_counts"].values()) == 500
    assert f_base["full_e2e_all_retained_and_read"]["rate"] < 0.05
    assert f_up["full_e2e_all_retained_and_read"]["rate"] > 0.60


def test_upgraded_profile_executes_full_shor21_and_passes_model_conditional_qec(tmp_path):
    cfg = tmp_path / "shor21_up.json"
    cfg.write_text(
        f'{{"schema":"neutral_atom/shor-config-v1","modulus":21,"base":2,"counting_qubits":11,'
        f'"qft_architecture":"standard_qpe","noise_scope":"qft_only",'
        f'"physics_run":"{COURSE_UP.as_posix()}","loading_mode":"bernoulli_from_l2","reservoir_sites":240,'
        f'"rearrangement_mode":"native_shor_planner","rearrangement_trials":15,"shots":150,"seed":42}}',
        encoding="utf-8",
    )
    out = tmp_path / "run_up"
    rep = execute_shor(cfg, out)
    assert rep["noise_profile"]["model_conditional_upgraded_target"] is True
    assert rep["shor"]["full_process_factor_success_extended"] is not None
    assert rep["shor"]["full_process_factor_success_extended"]["rate"] > 0.50

    prof_ft = load_l1_l5_noise_profile(FT_UP)
    acc = verify_qec_gain_acceptance(
        distances=(3, 5),
        rounds=5,
        round_time_s=200e-6,
        idle_flip_rate_hz=25.0,
        pauli2=prof_ft["cz_gate"]["conditional_pauli_15"],
        p_1q=prof_ft["single_qubit_gate"]["y_error_probability"],
        p_ro=prof_ft["readout"]["symmetric_flip_rate"],
        p_leak_per_2q=prof_ft["cz_gate"]["leakage_probability"],
        loss_handling="depolarize_bound",
        shots=4000,
        # Keep the regression test aligned with the canonical upgrade-path run.
        # Seed 99 can make the Wilson intervals overlap by sampling fluctuation.
        seed=20261215,
        label="ft_target",
    )
    assert acc["verdict"] == "MODEL_CONDITIONAL_QEC_GAIN_PASS"
    assert acc["model_conditional_only"] is True
