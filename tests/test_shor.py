import pytest

from neutral_atom.shor import multiplicative_order, phase_probabilities, run_shor_demo


def test_phase_probabilities_are_normalized():
    probabilities = phase_probabilities(order=3, counting_bits=5)
    assert len(probabilities) == 32
    assert probabilities.sum() == pytest.approx(1.0)


def test_shor_demo_factors_1003_with_fixed_seed():
    report = run_shor_demo(shots=4096, seed=20261215)
    assert report["factors"] == [17, 59]
    assert report["registers"]["total_logical_qubits"] == 30
    assert report["noise_model"] == "none"
    assert report["neutral_atom_mapping"] == "not connected"
    assert report["factor_recovery_wilson95"][0] < report["factor_recovery_rate"]
    assert report["factor_recovery_wilson95"][1] > report["factor_recovery_rate"]


def test_order_and_non_coprime_shortcut():
    assert multiplicative_order(2, 1003) == 232
    report = run_shor_demo(modulus=21, base=7, shots=8)
    assert report["status"] == "factor_found_by_gcd"
    assert report["factors"] == [3, 7]
