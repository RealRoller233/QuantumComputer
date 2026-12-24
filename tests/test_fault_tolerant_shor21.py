from __future__ import annotations

from neutral_atom.layers.l5_circuit.shor.fault_tolerant_shor21 import (
    FaultTolerantShor21Config,
    run_fault_tolerant_shor21,
)


def test_zero_noise_runs_every_gate_and_recovers_21():
    result = run_fault_tolerant_shor21(
        shots=8,
        seed=1234,
        config=FaultTolerantShor21Config(
            p_2q=0.0,
            p_1q=0.0,
            idle_p=0.0,
            p_ro=0.0,
            p_leak_per_2q=0.0,
            p_loss_per_meas=0.0,
        ),
    )
    assert result["status"] == "completed"
    assert result["shor_is_error_corrected"] is True
    assert result["resource_accounting"]["logical_algorithm_qubits"] == 13
    assert result["resource_accounting"]["physical_qubits_bare_floor"] == 221
    assert result["gate_audit"]["total_qec_cycles_executed"] > 0
    assert result["gate_audit"]["unique_gate_positions"] > 1000
    assert result["all_attempts_factor_success_direct"]["successes"] > 0
    assert result["max_statevector_norm_error"] < 1e-10


def test_noisy_run_preserves_auditable_terminal_counts():
    result = run_fault_tolerant_shor21(
        shots=2,
        seed=5678,
        config=FaultTolerantShor21Config(
            p_2q=0.0001,
            p_1q=0.00005,
            idle_p=0.00001,
            p_ro=0.0001,
        ),
    )
    assert result["terminal_counts"]
    assert sum(result["terminal_counts"].values()) == 2
    assert result["qec_execution_status"]["all_compiled_native_algorithm_gates_wrapped"] is True

