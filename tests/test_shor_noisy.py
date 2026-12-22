"""P2 tests: Beauregard 1Q+CZ compiler truth-table equivalence, resource estimates, and L3-L5 noisy Shor."""
from pathlib import Path

import numpy as np
import pytest

from neutral_atom.io import read
from neutral_atom.layers.l5_circuit.shor.arithmetic import (
    apply_arithmetic_op,
    compile_controlled_modmul_beauregard,
    compile_shor_gate_budget,
    estimate_shor_resources,
)
from neutral_atom.layers.l5_circuit.shor.noise import (
    apply_noise_overrides,
    execute_shor,
    load_l1_l5_noise_profile,
    run_noisy_shor,
)

ROOT = Path(__file__).resolve().parents[1]
CE_REF = ROOT / "results/week2/d_handoff/ce"
CE_COLD_REF = ROOT / "results/week2/d_handoff/ce_cold"


def _basis_index_beauregard(ctrl: int, y: int, b: int, anc: int, n: int) -> int:
    # MSB-first: [ctrl (1)] [x (n)] [b (n+1)] [anc (1)]
    return (ctrl << (2 * n + 2)) | (y << (n + 2)) | (b << 1) | anc


def test_beauregard_compiler_exact_truth_table_on_n15_and_n21():
    # Test N=15 (11 qubits) and N=21 (13 qubits) exact native 1Q+CZ equivalence
    for N, a_mult, test_inputs in [
        (15, 7, [(0, 5), (1, 1), (1, 4), (1, 13)]),
        (21, 2, [(0, 9), (1, 1), (1, 11), (1, 19)]),
    ]:
        compiled = compile_controlled_modmul_beauregard(a_mult, N)
        n = compiled["work_qubits"]
        total_q = compiled["total_qubits"]
        assert total_q == 2 * n + 3
        assert compiled["cz_count"] > 0
        for ctrl, y in test_inputs:
            psi = np.zeros(1 << total_q, dtype=np.complex128)
            psi[_basis_index_beauregard(ctrl, y, 0, 0, n)] = 1.0
            for op in compiled["ops"]:
                psi = apply_arithmetic_op(psi, total_q, op)
            expected_y = (a_mult * y) % N if ctrl == 1 else y
            target_idx = _basis_index_beauregard(ctrl, expected_y, 0, 0, n)
            prob = float(abs(psi[target_idx]) ** 2)
            assert prob == pytest.approx(1.0, abs=1e-10), f"failed for N={N}, a={a_mult}, ctrl={ctrl}, y={y}"


def test_gate_budget_and_decimal_5digit_resource_estimate():
    budget = compile_shor_gate_budget(21, 2, 10)
    assert budget["beauregard_total_qubits"] == 13
    assert budget["standard_qft_oracle_qubits"] == 15
    assert budget["iqft_totals"]["cz_count"] == 105
    assert budget["full_circuit_totals"]["cz_count"] > 10000
    assert len(budget["stages"]) == 10

    dec = estimate_shor_resources(10403)
    assert dec["bit_length_n"] == 14
    assert dec["decimal_digits"] == 5
    assert dec["beauregard_qubits"] == 31
    assert dec["statevector_feasible"] is False
    assert dec["beauregard_statevector_ram_gib"] >= 32.0
    assert dec["estimated_native_cz_upper_bound"] > budget["full_circuit_totals"]["cz_count"]


def test_l1_l5_noise_profile_extraction_and_zero_noise_limit():
    hot = load_l1_l5_noise_profile(CE_REF)
    cold = load_l1_l5_noise_profile(CE_COLD_REF)
    assert hot["cz_gate"]["conditional_error_probability"] > cold["cz_gate"]["conditional_error_probability"]
    assert hot["cz_gate"]["leakage_probability"] > cold["cz_gate"]["leakage_probability"]
    assert hot["readout"]["bright_survival_per_atom"] < cold["readout"]["bright_survival_per_atom"]
    assert 0.0 < hot["readout"]["symmetric_flip_rate"] < 0.2

    # Zeroing all noise recovers ideal theoretical Shor distribution
    zero_profile = apply_noise_overrides(
        hot,
        dict(
            cz_error_scale=0.0,
            leakage_scale=0.0,
            single_qubit_scale=0.0,
            transport_retention_override=1.0,
            readout_bright_retention_override=1.0,
            readout_flip_override=0.0,
        ),
    )
    zero_profile["readout"]["dark_survival_per_atom"] = 1.0
    zero_run = run_noisy_shor(
        21, 2, 10, zero_profile, noise_scope="full_compiled_gate_budget", shots=600, seed=42
    )
    res = zero_run["result"]
    assert res["readable_shots"] == 600
    assert sum(res["terminal_counts"].values()) == 600
    assert res["terminal_counts"]["gate_leakage"] == 0
    assert res["terminal_counts"]["readout_loss"] == 0
    assert res["given_layout_factor_success_direct"]["rate"] == pytest.approx(0.3222, abs=0.06)


def test_noisy_shor_ce_vs_cold_and_snapshot_replay(tmp_path):
    hot_dir = tmp_path / "hot"
    hot_replay = tmp_path / "hot_replay"
    cold_qft_dir = tmp_path / "cold_qft"

    r_hot = execute_shor(
        ROOT / "configs/shor_rsa5.json",
        hot_dir,
        physics_run=CE_REF,
        noise_scope="full_compiled_gate_budget",
        shots_override=150,
        seed_override=7,
    )
    r_rep = execute_shor(hot_dir / "inputs/shor_config.json", hot_replay)
    assert r_hot == r_rep
    assert (hot_dir / "resource_estimate.json").is_file()
    assert (hot_dir / "L5/shor/noise_profile.json").is_file()
    assert (hot_dir / "run.json").is_file()
    # At 201.98 uK with full >10k CZ gate budget, almost all attempts leak or lose atoms
    tc = r_hot["shor"]["terminal_counts"]
    assert sum(tc.values()) == 150
    assert tc["gate_leakage"] + tc["transport_initially_unbound"] + tc["transport_loss"] + tc["readout_loss"] > 140

    # Under 5 uK + qft_only scope, readable shots and direct factoring are measurable
    r_cold = execute_shor(
        ROOT / "configs/shor_rsa5.json",
        cold_qft_dir,
        physics_run=CE_COLD_REF,
        noise_scope="qft_only",
        shots_override=200,
        seed_override=7,
    )
    assert sum(r_cold["shor"]["terminal_counts"].values()) == 200
    assert r_cold["shor"]["readable_shots"] > 0
    assert read(cold_qft_dir / "report.json")["validation"] == "physical_validation_pending"


def test_shor_read_only_plot_and_scan_script_smoke(tmp_path):
    import importlib.util
    from neutral_atom.plot import render

    run_dir = tmp_path / "shor_run"
    execute_shor(
        ROOT / "configs/shor_rsa5.json",
        run_dir,
        physics_run=CE_COLD_REF,
        noise_scope="qft_only",
        shots_override=120,
        seed_override=13,
    )
    render(run_dir)
    assert (run_dir / "shor_summary.png").is_file()
    assert (run_dir / "Shor运行报告.md").is_file()

    spec = importlib.util.spec_from_file_location("shor_rsa5_scan", ROOT / "scripts/shor_rsa5_scan.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    scan_dir = tmp_path / "scan"
    summary = mod.run_shor_scan(
        scan_dir,
        shots=80,
        seed=5,
        cz_grid=(0.0, 1e-4, 1e-2),
        retention_grid=(0.5, 1.0),
        flip_grid=(0.0, 0.06),
        plot=True,
    )
    assert summary["validation"] == "physical_validation_pending"
    assert (scan_dir / "shor_scan.csv").is_file()
    assert (scan_dir / "shor_scan.json").is_file()
    assert (scan_dir / "shor_scan.png").is_file()
    # Zero CZ error strictly beats 1e-2 CZ error under full gate budget
    cz_full = [r for r in summary["scan_rows"] if r["sweep"] == "cz_error_full"]
    assert cz_full[0]["e2e_direct_rate"] > cz_full[-1]["e2e_direct_rate"]
