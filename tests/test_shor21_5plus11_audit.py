"""Comprehensive audit, L1-L5 interface, 10-bucket failure-path, and 5-patch QEC tests for Shor-21 (5+11)."""
from __future__ import annotations

import importlib.util
import json
import shutil
from pathlib import Path

import pytest

from neutral_atom.io import check, read, write
from neutral_atom.layers.l5_circuit.shor.arithmetic import compile_shor_gate_budget
from neutral_atom.layers.l5_circuit.shor.circuit import (
    continued_fraction_convergents,
    continued_fraction_factor,
    ideal_statevector,
    run_ideal_shor,
    validate_shor_inputs,
    verify_iqft_bit_order,
)
from neutral_atom.layers.l5_circuit.shor.noise import (
    apply_noise_overrides,
    execute_shor,
    load_l1_l5_noise_profile,
    run_noisy_shor,
)
from neutral_atom.qec import compare_multi_patch_memory

ROOT = Path(__file__).resolve().parents[1]
CE_REF = ROOT / "results/week2/d_handoff/ce"
D100_REPORT = ROOT / "results/d100_pr22/500us/report.json"

ALL_10_TERMINAL_BUCKETS = {
    "loading_insufficient",
    "rearrangement_failed",
    "transport_initially_unbound",
    "transport_loss",
    "gate_leakage",
    "readout_loss",
    "readout_error",
    "gate_error",
    "continued_fraction_failed",
    "factor_recovered",
}


def _make_full_l1_l5_fixture(dst: Path) -> Path:
    """Create a self-contained L1-L5 physics run fixture under tmp_path without relying on local runs/."""
    shutil.copytree(CE_REF, dst)
    write(
        dst / "L1/ce/power_budget.json",
        dict(
            lasers=dict(
                static_slm=dict(source_mw=80.0, delivered_mw=20.0, wavelength_nm=850.0, waist_input_um=1.0),
                blue420=dict(source_mw=10.0, delivered_mw=5.0, wavelength_nm=420.0, waist_input_um=12.0),
                infrared1013=dict(source_mw=50.0, delivered_mw=30.0, wavelength_nm=1013.0, waist_input_um=15.0),
            )
        ),
    )
    write(
        dst / "L1/ce/calculated_fields.json",
        dict(
            intensity_unit="W/m^2",
            magnetic_unit="T",
            gate_event_ref="cz-70s-candidate",
            gate_site_fields=dict(A0=dict(x_m=0.0, y_m=0.0, z_m=0.0)),
        ),
    )
    write(
        dst / "L2/preparation.json",
        dict(
            cooling=dict(temperature_final_uK=201.983),
            tweezer=dict(depth_mK=1.0, power_per_tweezer_mW=1.63242475, wavelength_nm=850.0),
            loading=dict(p_load=0.5, n_sites=16, target_needed_atoms=4),
        ),
    )
    write(
        dst / "L3/rearrangement.json",
        dict(geometry_success=True, ready_for_physical_gate=False, atoms=[{"atom_id": "A0"}, {"atom_id": "A1"}]),
    )
    write(dst / "L3/report.json", dict(strategy="greedy_then_backtracking", min_separation_um=1.5))
    write(
        dst / "L4/rydberg_gate.json",
        dict(distance_m=3.6e-6, pulse_durations_s=[1.5120881694624952e-7, 1.5120881694624952e-7]),
    )
    write(
        dst / "L4/error_budget.json",
        dict(terms=[dict(label="intermediate_state_scattering", status="unknown")]),
    )
    comp = read(dst / "report.json")["comparison"]
    write(dst / "L5/comparison.json", comp)
    return dst


def test_shor21_5plus11_math_bit_order_convergents_and_resources():
    cfg = read(ROOT / "configs/shor21_5plus11.json")
    check("shor_config", cfg)
    assert (cfg["modulus"], cfg["base"], cfg["counting_qubits"]) == (21, 2, 11)

    state, meta = ideal_statevector(21, 2, 11)
    assert meta["work_qubits"] == 5
    assert meta["counting_qubits"] == 11
    assert meta["total_qubits"] == 16
    assert len(state) == 1 << 16
    assert meta["norm_error"] < 1e-12
    # 11-qubit IQFT: 5 SWAPs (15 CZ) + 55 CPs (110 CZ) = 125 native CZ
    assert meta["iqft_gate_counts"]["cz"] == 125

    # Verify all 11 controlled modmul multipliers (MSB-first k=0..10)
    expected_mults = [16, 4, 16, 4, 16, 4, 16, 4, 16, 4, 2]
    got_mults = [s["multiplier_mod_N"] for s in meta["stage_multipliers"]]
    assert got_mults == expected_mults
    assert meta["bit_order_audit"]["passed"] is True
    assert meta["bit_order_audit"]["fft_cross_check_max_abs_error"] < 1e-12
    assert verify_iqft_bit_order(11)["passed"] is True

    # Verify full Euclidean continued-fraction convergents catch y=108 (q=18) missed by limit_denominator(20)=19
    convs = continued_fraction_convergents(108, 2048, 20)
    assert [q for _, q in convs] == [1, 18, 19]
    post_108 = continued_fraction_factor(108, 2048, 21, 2)
    assert post_108["convergent_denominator"] == 19
    assert post_108["direct_factors"] is None
    assert post_108["convergent_order"] == 18
    assert post_108["convergent_factors"] == [3, 7]
    assert post_108["extended_factors"] == [3, 7]
    assert any(c["candidate_r"] == 18 and c["gcd_minus"] == 7 and c["gcd_plus"] == 3 for c in post_108["gcd_candidates"])

    # Verify resource accounting strictly separates 16-qubit algorithm vs 13-qubit Beauregard compiler
    budget = compile_shor_gate_budget(21, 2, 11)
    ra = budget["resource_accounting"]
    assert ra["algorithm_circuit_qubits"] == 16
    assert ra["algorithm_work_qubits"] == 5
    assert ra["algorithm_control_qubits"] == 11
    assert ra["compiler_resource_qubits"] == 13
    assert ra["is_gate_by_gate_5plus11_decomposition"] is False

    ideal = run_ideal_shor(21, 2, 11, shots=500, seed=20261223)["result"]
    assert ideal["order_and_bit_order_audit"]["base_order_r"] == 6
    assert set(ideal["terminal_counts"]) == ALL_10_TERMINAL_BUCKETS
    assert sum(ideal["terminal_counts"].values()) == 500
    assert ideal["qec_execution_status"]["shor_is_error_corrected"] is False
    assert ideal["full_process_factor_success_extended"] is None


def test_l1_l5_provenance_does_not_mask_unconnected_layers(tmp_path):
    phys = _make_full_l1_l5_fixture(tmp_path / "phys_ce")
    profile = load_l1_l5_noise_profile(phys)
    prov = profile["l1_l5_provenance"]
    for layer in (
        "L1_optics_and_control",
        "L2_preparation_and_loading",
        "L3_rearrangement",
        "L3_transport",
        "L4_single_qubit_gate",
        "L4_two_qubit_gate",
        "L5_readout",
        "L5_qec_memory",
    ):
        assert layer in prov

    # L1, L2, L3_rearrangement, and L5_qec_memory must NOT be masked as connected or 1.0
    assert prov["L1_optics_and_control"]["enters_shor_shot_decision"] is False
    assert prov["L1_optics_and_control"]["connection_status"] == "indirect_upstream_only"
    assert prov["L2_preparation_and_loading"]["enters_shor_shot_decision"] is False
    assert prov["L2_preparation_and_loading"]["connection_status"] == "not_connected"
    assert prov["L3_rearrangement"]["enters_shor_shot_decision"] is False
    assert prov["L3_rearrangement"]["connection_status"] == "not_connected"
    assert profile["rearrangement"]["failure_rate"] is None
    assert prov["L5_qec_memory"]["enters_shor_shot_decision"] is False

    # Running with unconnected L2/L3 reports full_process as None, not a masked rate
    out = run_noisy_shor(21, 2, 11, profile, noise_scope="beauregard_gate_budget_surrogate", shots=60, seed=11)
    res = out["result"]
    assert res["full_process_factor_success_direct"] is None
    assert res["full_process_factor_success_extended"] is None
    assert "L2_preparation_and_loading" in res["full_process_not_available_reason"]
    assert "L3_rearrangement" in res["full_process_not_available_reason"]
    assert res["resource_accounting"]["algorithm_circuit_qubits"] == 16
    assert res["resource_accounting"]["compiler_resource_qubits"] == 13
    assert res["resource_accounting"]["actually_simulated_statevector_qubits"] == 11
    assert res["resource_accounting"]["is_gate_by_gate_algorithm_execution"] is False


def test_all_10_shot_terminal_buckets_and_full_process_mode(tmp_path):
    phys = _make_full_l1_l5_fixture(tmp_path / "phys_ce")

    # 1. Connect L2 Bernoulli loading + external L3 rearrangement summary with non-zero failure rate
    ext_rearr = tmp_path / "rearr_summary.json"
    write(ext_rearr, dict(rearrangement_failure_rate=0.25, trials=100, rearrangement_failed=25))

    full_profile = load_l1_l5_noise_profile(
        phys,
        loading_mode="bernoulli_from_l2",
        reservoir_sites=20,  # p_load=0.5, target=16 -> substantial loading_insufficient count
        rearrangement_mode="external_batch_report",
        rearrangement_report=ext_rearr,
    )
    assert full_profile["loading"]["connected"] is True
    assert full_profile["rearrangement"]["connected"] is True
    full_run = run_noisy_shor(21, 2, 11, full_profile, noise_scope="qft_only", shots=300, seed=7)
    res_full = full_run["result"]
    tc_full = res_full["terminal_counts"]
    assert set(tc_full) == ALL_10_TERMINAL_BUCKETS
    assert sum(tc_full.values()) == 300
    assert tc_full["loading_insufficient"] > 0
    assert res_full["full_process_factor_success_extended"] is not None
    assert res_full["full_process_factor_success_extended"]["total"] == 300

    # Also test loading PR #25 d100_pr22 rearrangement report format directly
    d100_prof = load_l1_l5_noise_profile(
        phys,
        loading_mode="bernoulli_from_l2",
        reservoir_sites=44,
        rearrangement_mode="external_batch_report",
        rearrangement_report=D100_REPORT,
        rearrangement_scenario="p50",
    )
    assert d100_prof["rearrangement"]["connected"] is True
    assert d100_prof["rearrangement"]["failure_rate"] == 0.0

    # 2. Controlled buckets test: verify gate_error, readout_error, continued_fraction_failed, factor_recovered
    base = load_l1_l5_noise_profile(phys)
    # Trigger gate_error specifically (no transport loss, no leakage, no readout loss/flip, moderate CZ error)
    p_gate = apply_noise_overrides(
        base,
        dict(
            cz_total_error_override=0.004,
            leakage_scale=0.0,
            single_qubit_scale=0.0,
            transport_retention_override=1.0,
            readout_bright_retention_override=1.0,
            readout_flip_override=0.0,
        ),
    )
    p_gate["readout"]["dark_survival_per_atom"] = 1.0
    tc_gate = run_noisy_shor(21, 2, 11, p_gate, noise_scope="qft_only", shots=200, seed=5)["result"]["terminal_counts"]
    assert sum(tc_gate.values()) == 200
    assert tc_gate["gate_error"] > 0
    assert tc_gate["readout_error"] == 0
    assert tc_gate["factor_recovered"] > 0

    # Trigger readout_error specifically (ideal gates, nonzero readout bit flip)
    p_ro = apply_noise_overrides(
        base,
        dict(
            cz_error_scale=0.0,
            leakage_scale=0.0,
            single_qubit_scale=0.0,
            transport_retention_override=1.0,
            readout_bright_retention_override=1.0,
            readout_flip_override=0.08,
        ),
    )
    p_ro["readout"]["dark_survival_per_atom"] = 1.0
    tc_ro = run_noisy_shor(21, 2, 11, p_ro, noise_scope="qft_only", shots=200, seed=5)["result"]["terminal_counts"]
    assert sum(tc_ro.values()) == 200
    assert tc_ro["readout_error"] > 0
    assert tc_ro["gate_error"] == 0
    assert tc_ro["continued_fraction_failed"] > 0
    assert tc_ro["factor_recovered"] > 0


def test_shor21_failure_paths_and_input_validation(tmp_path):
    # Invalid N / a / qubit cap
    with pytest.raises(ValueError):
        validate_shor_inputs(20, 3, 11)
    with pytest.raises(ValueError):
        validate_shor_inputs(21, 3, 11)
    with pytest.raises(ValueError):
        validate_shor_inputs(21, 2, 16)  # 5 + 16 = 21 > 20 cap

    # Missing L4/mapping.json
    empty_dir = tmp_path / "empty_run"
    empty_dir.mkdir()
    with pytest.raises(FileNotFoundError):
        load_l1_l5_noise_profile(empty_dir)

    # Invalid loading / rearrangement configuration
    phys = _make_full_l1_l5_fixture(tmp_path / "phys_ce")
    with pytest.raises(ValueError):
        load_l1_l5_noise_profile(phys, loading_mode="bernoulli_from_l2", reservoir_sites=None)
    with pytest.raises(ValueError):
        load_l1_l5_noise_profile(phys, rearrangement_mode="external_batch_report", rearrangement_report=None)
    with pytest.raises(FileNotFoundError):
        load_l1_l5_noise_profile(
            phys,
            rearrangement_mode="external_batch_report",
            rearrangement_report=tmp_path / "nonexistent.json",
        )

    # Noisy scope without physics_run
    with pytest.raises(ValueError):
        execute_shor(ROOT / "configs/shor21_5plus11.json", tmp_path / "no_phys", noise_scope="qft_only")

    # Existing output directory rejected
    existing = tmp_path / "already_exists"
    existing.mkdir()
    with pytest.raises(FileExistsError):
        execute_shor(ROOT / "configs/shor21_5plus11.json", existing, ideal_only=True, shots_override=10)


def test_five_logical_memory_is_decoupled_from_shor_and_audit_script_runs(tmp_path):
    phys = _make_full_l1_l5_fixture(tmp_path / "phys_ce")
    mapping = read(phys / "L4/mapping.json")
    mem = compare_multi_patch_memory(
        tmp_path / "mem_only",
        dict(rounds=3, idle_flip_rate_hz=20.0),
        dict(round_time_s=20e-6),
        dict(shots=400, seed=42),
        gate_p=dict(pauli2=mapping["cx_pauli_channel_2"]),
        n_patches=5,
    )
    assert mem["n_patches"] == 5
    assert mem["total_physical_qubits_for_patches"] == 85
    assert mem["fits_within_100_atom_target"] is True
    assert mem["coupled_to_shor_circuit"] is False
    assert mem["shor_is_error_corrected"] is False
    assert len(mem["bases"]["x"]["per_patch"]) == 5
    assert len(mem["bases"]["z"]["per_patch"]) == 5

    # Audit runner end-to-end smoke test
    spec = importlib.util.spec_from_file_location("run_shor21_5plus11_audit", ROOT / "scripts/run_shor21_5plus11_audit.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    audit_out = tmp_path / "audit_smoke"
    audit = mod.run_audit(
        config_path=ROOT / "configs/shor21_5plus11.json",
        out_dir=audit_out,
        physics_run=phys,
        shor_shots=60,
        qec_shots=200,
        seed=123,
    )
    assert (audit_out / "audit_report.json").is_file()
    assert (audit_out / "audit_report.md").is_file()
    assert (audit_out / "five_logical_memory/summary.json").is_file()
    assert audit["five_logical_memory"]["shor_is_error_corrected"] is False
    assert audit["runs"]["noisy_beauregard_surrogate"]["shor"]["resource_accounting"]["compiler_resource_qubits"] == 13
    assert audit["runs"]["noisy_beauregard_surrogate"]["shor"]["resource_accounting"]["algorithm_circuit_qubits"] == 16

    # Verify docs/scale-up-100-atoms-five-logical.md exists and has balanced Markdown code fences
    doc = ROOT / "docs/scale-up-100-atoms-five-logical.md"
    assert doc.is_file()
    text = doc.read_text(encoding="utf-8")
    assert text.count("```") % 2 == 0
    assert not text.rstrip().endswith("```") or text.rstrip().endswith("```\n") or text.count("```") % 2 == 0
    assert "runs/shor21-5plus11-audit" in text
    assert "configs/shor21_5plus11.json" in text
