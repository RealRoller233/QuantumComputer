#!/usr/bin/env python3
"""Write the resource and apparatus screening report for FT Shor-21."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from neutral_atom.layers.l5_circuit.shor.ft_resource_model import estimate_ft_shor21_resources


def main() -> int:
    parser = argparse.ArgumentParser(description="Audit FT Shor-21 resources")
    parser.add_argument("--out", type=Path, default=Path("runs/ft_shor21_resources"))
    parser.add_argument("--distance", type=int, default=3)
    parser.add_argument("--epsilon", type=float, default=1e-3)
    parser.add_argument("--sites", type=int, default=1024)
    parser.add_argument("--capture", type=float, default=0.85)
    parser.add_argument("--rearrange", type=float, default=0.995)
    parser.add_argument("--transport", type=float, default=0.9995)
    args = parser.parse_args()
    report = estimate_ft_shor21_resources(
        distance=args.distance,
        rotation_synthesis_epsilon=args.epsilon,
        optical_sites=args.sites,
        p_capture=args.capture,
        p_rearrange=args.rearrange,
        p_transport=args.transport,
    )
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps({
        "optical_tweezer_sites": report["array_capacity_model"]["optical_tweezer_sites"],
        "active_physical_qubits": report["patch_and_routing_resources"]["active_physical_qubits"],
        "required_atoms": report["array_capacity_model"]["required_atoms_for_data_routing_and_factory"],
        "probability_enough_atoms": report["array_capacity_model"]["probability_enough_atoms"],
        "logical_t_injections": report["non_clifford_resource_model"]["logical_t_injections"],
        "raw_magic_states_required": report["non_clifford_resource_model"]["raw_magic_states_required"],
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

