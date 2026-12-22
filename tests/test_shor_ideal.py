"""P1 unit & validation tests for non-cheating ideal RSA5 (N=21) Shor engine."""
import csv
from pathlib import Path

import numpy as np
import pytest

from neutral_atom.io import check, read
from neutral_atom.layers.l5_circuit.shor.circuit import (
    apply_native_op,
    continued_fraction_factor,
    controlled_modmul_permutation,
    execute_shor_ideal,
    ideal_statevector,
    inverse_qft_native_ops,
    random_baseline_stats,
    run_ideal_shor,
)

ROOT = Path(__file__).resolve().parents[1]


def test_shor_config_schema_valid():
    cfg = read(ROOT / "configs/shor_rsa5.json")
    check("shor_config", cfg)


def test_native_iqft_matches_exact_dft_matrix():
    m = 5
    Q = 1 << m
    ops = inverse_qft_native_ops(m)
    rng = np.random.default_rng(123)
    vec = rng.normal(size=Q) + 1j * rng.normal(size=Q)
    vec /= np.linalg.norm(vec)
    got = vec.copy()
    for op in ops:
        got = apply_native_op(got, m, op)
    # Standard inverse QFT: (1/sqrt(Q)) sum_x exp(-2pi i x y / Q) psi[x] == np.fft.fft(psi) / sqrt(Q)
    expected = np.fft.fft(vec) / np.sqrt(Q)
    np.testing.assert_allclose(got, expected, rtol=1e-11, atol=1e-11)


def test_controlled_modmul_is_bijective_and_unitary():
    for a in (2, 10, 11, 4, 5):
        perm = controlled_modmul_permutation(a, 21, 5)
        assert len(perm) == 32
        assert sorted(perm.tolist()) == list(range(32))
        # Basis states >= N remain untouched
        np.testing.assert_array_equal(perm[21:], np.arange(21, 32))


@pytest.mark.parametrize("base", [2, 10, 11])
def test_ideal_rsa5_nontrivial_bases_factor_21(base):
    state, meta = ideal_statevector(N=21, a=base, m=10)
    assert meta["total_qubits"] == 15
    assert meta["norm_error"] < 1e-12
    assert np.isclose(np.vdot(state, state).real, 1.0, atol=1e-12)
    # 10-qubit IQFT: 5 SWAPs (15 CZ) + 45 CPs (90 CZ) = 105 native CZ
    assert meta["iqft_gate_counts"]["cz"] == 105

    payload = run_ideal_shor(N=21, a=base, m=10, shots=1000, seed=42)
    res = payload["result"]
    assert res["exact_theory"]["true_order_diagnostic"] == 6
    assert res["exact_theory"]["direct_exact_order_probability"] == pytest.approx(0.3221, abs=1e-3)
    assert res["exact_theory"]["direct_factor_probability"] == pytest.approx(0.3222, abs=1e-3)
    # Quantum period finding strictly beats uniform random guessing
    assert res["exact_theory"]["direct_factor_probability"] > res["random_baseline"]["direct_factor_probability"]
    assert sum(res["terminal_counts"].values()) == 1000
    assert res["given_layout_factor_success_direct"]["rate"] > 0.25


@pytest.mark.parametrize("base,expected_r", [(4, 3), (16, 3), (5, 6), (17, 6), (20, 2)])
def test_ideal_rsa5_counterexample_bases_fail_factoring_honestly(base, expected_r):
    payload = run_ideal_shor(N=21, a=base, m=10, shots=200, seed=7)
    res = payload["result"]
    assert res["exact_theory"]["true_order_diagnostic"] == expected_r
    assert res["exact_theory"]["direct_factor_probability"] == 0.0
    assert res["given_layout_factor_success_direct"]["successes"] == 0


def test_non_cheating_generalizes_to_n15():
    payload = run_ideal_shor(N=15, a=7, m=8, shots=400, seed=11)
    res = payload["result"]
    assert res["exact_theory"]["true_order_diagnostic"] == 4
    assert res["exact_theory"]["direct_factor_probability"] == pytest.approx(0.5, abs=1e-6)
    found = {row["direct_factors"] for row in payload["attempts"] if row["direct_factors"]}
    assert found == {"3x5"}


def test_continued_fraction_edge_cases():
    assert continued_fraction_factor(0, 1024, 21, 2)["direct_factors"] is None
    # 171 / 1024 ~ 1/6 => r = 6 => factors [3, 7]
    hit = continued_fraction_factor(171, 1024, 21, 2)
    assert hit["convergent_denominator"] == 6
    assert hit["direct_order_valid"] is True
    assert hit["direct_factors"] == [3, 7]
    rb = random_baseline_stats(21, 2, 10)
    assert 0.0 < rb["direct_factor_probability"] < 0.25


def test_execute_shor_ideal_and_snapshot_replay(tmp_path):
    out1 = tmp_path / "run1"
    out2 = tmp_path / "run2"
    r1 = execute_shor_ideal(ROOT / "configs/shor_rsa5.json", out1, shots_override=256, seed_override=99)
    r2 = execute_shor_ideal(out1 / "inputs/shor_config.json", out2)
    assert r1 == r2
    assert (out1 / "run.json").is_file()
    assert (out1 / "L5/shor/ideal_distribution.json").is_file()
    with (out1 / "L5/shor/attempts.csv").open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 256
    with pytest.raises(FileExistsError):
        execute_shor_ideal(ROOT / "configs/shor_rsa5.json", out1)
