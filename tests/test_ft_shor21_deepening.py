"""Tests for FT Shor-21 deepening: real Stim d=3..7 scaling, Beauregard non-Clifford T-count,
15-to-1 magic-state factory & routing ledger, and 1055 nm large-array physical trap model.
"""
from __future__ import annotations

from neutral_atom.layers.l5_circuit.shor import (
    compare_850_vs_1055_architectures,
    compute_far_detuned_trap,
    count_beauregard_nonclifford_gates,
    estimate_ft_shor21_full_architecture,
    sample_stim_surface_code_scaling,
)


def test_nir_1055nm_trap_physics_separates_wavelength_and_scattering():
    from neutral_atom.layers.l2_preparation.tweezer import GaussianTweezer

    rb850 = compute_far_detuned_trap("Rb87", wavelength_nm=850.0, waist_um=1.0, depth_mK=1.0)
    rb1055 = compute_far_detuned_trap("Rb87", wavelength_nm=1055.0, waist_um=1.0, depth_mK=1.0)
    cs1055 = compute_far_detuned_trap("Cs133", wavelength_nm=1055.0, waist_um=1.0, depth_mK=1.0)
    gt850_scalar_mw = GaussianTweezer(850e-9, 1e-6, 1e-3).scalar_power_W * 1e3

    # Counter-rotating term lowers required 850 nm power slightly (~3.7%) vs RWA-only GaussianTweezer.scalar_power_W
    assert 0.90 * gt850_scalar_mw < rb850["power_per_tweezer_mW"] < gt850_scalar_mw
    # 1055 nm Rb needs ~3x more power than 850 nm Rb, but cuts photon scattering by >5x
    assert rb1055["power_per_tweezer_mW"] > 2.8 * rb850["power_per_tweezer_mW"]
    assert rb1055["scattering_rate_Hz"] < 0.2 * rb850["scattering_rate_Hz"]
    # Cs D1/D2 lines (895/852 nm) are closer to 1055 nm than Rb (795/780 nm), so Cs needs less power per trap at 1055 nm
    assert cs1055["power_per_tweezer_mW"] < rb1055["power_per_tweezer_mW"]

    cmp = compare_850_vs_1055_architectures(n_sites_list=(240, 12100))
    assert len(cmp["rows"]) == 6
    cs_12k = next(r for r in cmp["rows"] if r["n_sites"] == 12100 and r["trap"]["species"] == "Cs133")
    assert 100.0 < cs_12k["required_source_power_W"] < 350.0


def test_beauregard_nonclifford_audit_and_stim_d3_to_d7_scaling():
    nc = count_beauregard_nonclifford_gates(21, 2, 11, synthesis_eps=1e-6)
    assert nc["cz_count"] == 28226
    assert nc["arbitrary_angle_rotations"] > 1000
    assert nc["estimated_total_t_gates"] > nc["cz_count"]

    sc = sample_stim_surface_code_scaling(
        distances=(3, 5, 7),
        p_2q=0.002,
        p_1q=0.0004,
        p_ro=0.002,
        p_leak_per_2q=0.0002,
        shots=2500,
        seed=42,
    )
    assert sc["below_threshold"] is True
    assert sc["lambda_stim"] is not None and sc["lambda_stim"] > 1.5
    e3 = sc["rows"][0]["per_round_logical_error_est"]
    e5 = sc["rows"][1]["per_round_logical_error_est"] or sc["rows"][1]["per_round_logical_error_upper95"]
    assert e5 < e3


def test_full_ft_shor21_architecture_ledger_includes_routing_factory_and_1055nm():
    arch = estimate_ft_shor21_full_architecture(
        21, 2, 11, p_2q=0.001, p_1q=0.0002, p_ro=0.001, p_leak_per_2q=0.0001, stim_shots=2000, seed=42
    )
    assert arch["shor_is_error_corrected"] is False
    assert arch["coupled_to_physical_stim_shor"] is False
    assert arch["validation"] == "physical_validation_pending"
    tot = arch["architecture_totals"]
    assert tot["required_data_distance"] is not None and tot["required_data_distance"] >= 5
    assert tot["total_physical_qubits"] == (
        tot["data_physical_qubits"] + tot["routing_physical_qubits"] + tot["magic_state_factory_physical_qubits"]
    )
    assert tot["magic_state_factory_physical_qubits"] > 0
    assert tot["estimated_ft_runtime_s"] > 0
    assert arch["nir_1055nm_rb87_budget"]["required_source_power_W"] > 0
    assert arch["nir_1055nm_cs133_budget"]["required_source_power_W"] > 0
