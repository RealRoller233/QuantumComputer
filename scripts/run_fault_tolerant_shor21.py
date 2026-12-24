#!/usr/bin/env python3
"""Run the complete per-gate encoded Shor-21 local model."""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

from neutral_atom.layers.l5_circuit.shor.fault_tolerant_shor21 import (
    FaultTolerantShor21Config,
    run_fault_tolerant_shor21,
)


def main() -> int:
    parser = argparse.ArgumentParser(description="Per-gate QEC Shor-21 model")
    parser.add_argument("--out", type=Path, default=Path("runs/ft_shor21"))
    parser.add_argument("--shots", type=int, default=8)
    parser.add_argument("--seed", type=int, default=20261224)
    parser.add_argument("--p-2q", type=float, default=0.001)
    parser.add_argument("--p-1q", type=float, default=0.0002)
    parser.add_argument("--idle-p", type=float, default=0.0002)
    parser.add_argument("--p-ro", type=float, default=0.001)
    parser.add_argument("--p-leak", type=float, default=0.0)
    parser.add_argument("--p-loss", type=float, default=0.0)
    parser.add_argument(
        "--non-clifford-logical-error",
        type=float,
        default=0.0,
        help="Residual logical error probability for each P/Rz gate in the model",
    )
    parser.add_argument("--syndrome-rounds", type=int, default=3)
    args = parser.parse_args()

    config = FaultTolerantShor21Config(
        p_2q=args.p_2q,
        p_1q=args.p_1q,
        idle_p=args.idle_p,
        p_ro=args.p_ro,
        p_leak_per_2q=args.p_leak,
        p_loss_per_meas=args.p_loss,
        non_clifford_logical_error=args.non_clifford_logical_error,
        syndrome_rounds=args.syndrome_rounds,
    )
    started = time.perf_counter()
    report = run_fault_tolerant_shor21(shots=args.shots, seed=args.seed, config=config)
    report["execution_wall_time_seconds"] = time.perf_counter() - started
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps({
        "status": report["status"],
        "model_status": report["model_status"],
        "physical_qubits_bare_floor": report["resource_accounting"]["physical_qubits_bare_floor"],
        "all_attempts_factor_success_direct": report["all_attempts_factor_success_direct"],
        "all_attempts_factor_success_extended": report["all_attempts_factor_success_extended"],
        "total_qec_cycles_executed": report["gate_audit"]["total_qec_cycles_executed"],
        "execution_wall_time_seconds": report["execution_wall_time_seconds"],
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

