"""Unit & validation tests for non-cheating Griffiths-Niu semi-classical QFT Shor engine."""
from pathlib import Path

import numpy as np
import pytest

from neutral_atom.io import check, read, write
from neutral_atom.layers.l5_circuit.shor.circuit import ideal_statevector
from neutral_atom.layers.l5_circuit.shor.noise import execute_shor, load_l1_l5_noise_profile
from neutral_atom.layers.l5_circuit.shor.semiclassical import (
    run_semiclassical_shor,
    semiclassical_exact_distribution,
    validate_semiclassical_inputs,
)

ROOT = Path(__file__).resolve().parents[1]
CE_COLD_REF = ROOT / "results/week2/d_handoff/ce_cold"


@pytest.mark.parametrize("N,a,m", [(15, 7, 8), (21, 2, 11)])
def test_semiclassical_exact_distribution_matches_standard_qpe(N, a, m):
    _, meta = ideal_statevector(N, a, m)
    p_std = meta["counting_probabilities"]
    p_sc = semiclassical_exact_distribution(N, a, m)
    np.testing.assert_allclose(p_sc, p_std, rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize(
    "N,a,m,expected_factors",
    [
        (77, 2, 14, "7x11"),
        (143, 2, 16, "11x13"),
        (1003, 2, 20, "17x59"),
    ],
)
def test_semiclassical_non_cheating_factors_7_to_10_bit_moduli(N, a, m, expected_factors):
    out = run_semiclassical_shor(N, a, m, shots=120, seed=42)
    res = out["result"]
    assert res["qft_architecture"] == "semiclassical_qft"
    assert res["resource_accounting"]["actually_simulated_statevector_qubits"] == N.bit_length() + 1
    assert res["resource_accounting"]["algorithm_circuit_qubits"] == m + N.bit_length()
    assert res["resource_accounting"]["compiler_resource_qubits"] == 2 * N.bit_length() + 3
    assert res["qec_execution_status"]["shor_is_error_corrected"] is False
    assert sum(res["terminal_counts"].values()) == 120
    assert res["given_layout_factor_success_extended"]["rate"] > res["random_baseline"]["direct_factor_probability"]
    found = {row["extended_factors"] for row in out["attempts"] if row["extended_factors"]}
    assert expected_factors in found


def test_semiclassical_noisy_10_bucket_conservation_and_snapshot_replay(tmp_path):
    prof = load_l1_l5_noise_profile(CE_COLD_REF)
    out = run_semiclassical_shor(
        143, 2, 16, noise_profile=prof, noise_scope="qft_only", shots=150, seed=7
    )
    res = out["result"]
    assert sum(res["terminal_counts"].values()) == 150
    assert res["full_process_factor_success_extended"] is None
    assert "L2_preparation_and_loading" in res["full_process_not_available_reason"]

    # Also test execute_shor dispatch + snapshot replay for semiclassical_qft
    cfg = dict(
        schema="neutral_atom/shor-config-v1",
        modulus=143,
        base=2,
        counting_qubits=16,
        qft_architecture="semiclassical_qft",
        shots=80,
        seed=19,
        max_multiplier=4,
        noise_scope="ideal",
        physics_run=None,
    )
    check("shor_config", cfg)
    cfg_path = tmp_path / "sc_cfg.json"
    write(cfg_path, cfg)
    r1 = execute_shor(cfg_path, tmp_path / "run1", ideal_only=True)
    r2 = execute_shor(tmp_path / "run1/inputs/shor_config.json", tmp_path / "run2", ideal_only=True)
    assert r1 == r2
    assert (tmp_path / "run1/L5/shor/semiclassical_distribution.json").is_file()


def test_semiclassical_validation_rejects_invalid_inputs():
    for bad in [(23, 2, 10), (100, 3, 14), (77, 7, 14), (4097, 2, 24), (143, 2, 25)]:
        with pytest.raises(ValueError):
            validate_semiclassical_inputs(*bad)
