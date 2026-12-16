"""Adapt D's validated rearrangement JSON to a geometry-only B/L4 handoff."""
import argparse
from pathlib import Path

from ...io import write
from .json_interface import read_output_json

OUTPUT_VERSION = "neutral_atom/l3-l4-geometry-v1"
UNRESOLVED = ["arrival.velocity_m_s", "arrival.residual_phase_rad", "gate.event_ref", "gate.duration_s"]


def adapt_geometry(record):
    pair = record["selected_pair"]
    gate = None
    if pair is not None:
        gate = dict(atom_ids=pair["atom_ids"], basis_order=pair["basis_order"],
                    qubit_order=pair["qubit_order"], distance_m=pair["distance_m"],
                    atoms=[dict(atom_id=atom["atom_id"], site_id=atom["site_id"], xyz_m=atom["xyz_m"])
                           for atom in pair["atoms"]])
    return dict(
        schema_version=OUTPUT_VERSION,
        source=dict(schema_version=record["schema_version"], run_id=record["run_id"],
                    input_sha256=record["source_input"]["json_input"]["sha256"]),
        status="geometry_ready_physics_pending" if record["geometry_success"] else "rearrangement_failed",
        geometry_success=record["geometry_success"], failure_reason=record["failure_reason"], gate=gate,
        ready_for_physical_gate=False, foundation_arrival_compatible=False,
        unresolved=UNRESOLVED if gate is not None else ["geometry_success"],
        missing_sources=record["missing_sources"], pending_integration=record["pending_integration"],
        validation="physical_validation_pending")


def read_geometry(path):
    return adapt_geometry(read_output_json(path))


def write_geometry(source, out):
    handoff = read_geometry(source)
    write(Path(out), handoff)
    return handoff


def main():
    parser = argparse.ArgumentParser(description="Validate D/L3 JSON and export geometry-only B/L4 handoff")
    parser.add_argument("source", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    handoff = write_geometry(args.source, args.out)
    print(handoff["status"], "physical_gate_ready=false")


if __name__ == "__main__":
    main()
