from __future__ import annotations

from neutral_atom.layers.l5_circuit.shor.ft_resource_model import estimate_ft_shor21_resources


def test_resource_model_compiles_modmul_and_counts_overheads():
    report = estimate_ft_shor21_resources()
    assert report["native_gate_stream"]["stream_compiled_from_modular_multiplication"] is True
    assert report["native_gate_stream"]["total_gate_positions"] > 100_000
    assert report["non_clifford_resource_model"]["logical_t_injections"] > 0
    assert report["non_clifford_resource_model"]["raw_magic_states_required"] == (
        report["non_clifford_resource_model"]["logical_t_injections"] * 15
    )


def test_1024_site_screening_envelope_has_capacity_for_model_plan():
    report = estimate_ft_shor21_resources()
    capacity = report["array_capacity_model"]
    assert report["patch_and_routing_resources"]["active_physical_qubits"] == 748
    assert capacity["optical_tweezer_sites"] == 1024
    assert capacity["screening_passes_target"] is True
    assert report["experimental_gate"]["claimable_now"] is False

