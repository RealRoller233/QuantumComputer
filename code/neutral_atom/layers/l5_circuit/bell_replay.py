"""Replay a D transport handoff through the foundation CZ and the D Bell circuit."""

import hashlib
import json

import numpy as np

from ..l3_rearrangement.bell_handoff import validate_handoff
from .bell import CONTROL_H, TARGET_H, build_bell_report, diagnose_density_matrix


LOGICAL_ROWS = [0, 1, 3, 4]
FULL_BASIS = ["00", "01", "0r", "10", "11", "1r", "r0", "r1", "rr"]
LEAKAGE_ROWS = [2, 5, 6, 7, 8]
REFERENCE_KEYS = ("arrival", "gate", "geometry", "rydberg")


def write_json(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def make_channels(root, handoff, reference, handoff_sha256):
    ids = handoff["atom_ids"]
    draws = handoff["draws"]
    retained_ids = [d["draw_id"] for d in draws if all(a["retained"] for a in d["atoms"])]
    if not retained_ids:
        return None

    # These are the numerical entry points from the shared foundation/PR #7.
    from neutral_atom.fields import evaluate, resolve_geometry
    from neutral_atom.rydberg import gate_channel_record, model_gate, thermal_gate

    geometry = resolve_geometry(reference["geometry"])
    ref_gate = reference["gate"]
    nominal_atoms = handoff["representative_atoms"]
    ref_sites = {a["atom_id"]: a["xyz_m"] for a in reference["arrival"]["atoms"]}
    ref_midpoint = np.mean([ref_sites[atom_id] for atom_id in ref_gate["atom_ids"]], axis=0)
    d_midpoint = np.mean([a["trap_center_xyz_m"] for a in nominal_atoms], axis=0)
    offset = ref_midpoint - d_midpoint
    nominal_positions = np.asarray([a["xyz_m"] for a in nominal_atoms]) + offset
    gate = dict(ref_gate, atom_ids=ids, distance_m=float(np.linalg.norm(nominal_positions[1] - nominal_positions[0])))
    arrival = {"success": True, "reason": None, "source": "D cold center translated to B optical frame", "atoms": [
        {"atom_id": atom_id, "xyz_m": position.tolist(), "velocity_m_s": atom["velocity_m_s"], "residual_phase_rad": None}
        for atom_id, position, atom in zip(ids, nominal_positions, nominal_atoms, strict=True)
    ]}
    from ...io import check, read
    check("arrival", arrival)
    write_json(root / "L3" / "gate_arrival.json", arrival)
    arrival = read(root / "L3" / "gate_arrival.json")
    fields = evaluate(root, geometry, arrival, gate)
    candidate = reference.get("candidate")
    if reference.get("thermal_70s"):
        from .d_thermal import propagate
        centers = np.array([a["trap_center_xyz_m"] for a in nominal_atoms])
        if not np.isclose(np.linalg.norm(centers[0]-centers[1]), candidate["fit"]["distance_m"],
                          atol=1e-15, rtol=0):
            raise ValueError("70S pulse and D trap spacing differ")
        result = propagate(root, handoff, reference, candidate, retained_ids)
        record, channels, thermal = result["physics"], result["channels"], result["summary"]
        channel_record = result["channel"]
    elif candidate:
        nominal, record = candidate["operator"], candidate["gate"]
        centers = np.array([a["trap_center_xyz_m"] for a in nominal_atoms])
        if not np.isclose(np.linalg.norm(centers[0] - centers[1]), record["distance_m"], atol=1e-15, rtol=0):
            raise ValueError("70S nominal gate requires the fitted trap separation")
        channels = np.broadcast_to(nominal, (len(retained_ids), 9, 4))
        thermal = dict(event_ref=gate["event_ref"], status="not_modelled", metrics=None,
                       retained_pairs=len(retained_ids), thermal_pairs=len(draws),
                       method="Nominal 70S control. Arrival affects eligibility only, not the operator.")
    else:
        _, nominal, record = model_gate(reference["rydberg"], fields, gate, arrival)
        states = {}
        for index, atom_id in enumerate(ids):
            atoms = [draw["atoms"][index] for draw in draws]
            states[atom_id] = (np.asarray([a["xyz_m"] for a in atoms]) + offset,
                               np.asarray([a["velocity_m_s"] for a in atoms]),
                               np.asarray([a["retained"] for a in atoms]),
                               np.asarray([a["initially_bound"] for a in atoms]))
        _, channels, thermal = thermal_gate(reference["rydberg"], geometry, fields, gate, states)
    if not reference.get("thermal_70s"):
        channel_record = gate_channel_record(gate["event_ref"], nominal, channels, retained_ids)
    if candidate and not reference.get("thermal_70s"):
        channel_record["thermal"].update(status="nominal_repeated_for_draw_index_only",
                                          weights="same 70S operator on every retained draw")
    channel_record.update(atom_ids=ids, handoff_sha256=handoff_sha256,
                          reference_position_offset_m=offset.tolist(),
                          reference_alignment="translate D trap midpoint to the B reference pair midpoint",
                          sample_time_s=handoff["sample_time_s"],
                          residual_phase_consumed=False)
    write_json(root / "L1" / "resolved_geometry.json", geometry)
    write_json(root / "L4" / "gate.json", gate)
    write_json(root / "L4" / "rydberg_gate.json", record)
    write_json(root / "L4" / "thermal_gate.json", thermal)
    write_json(root / "L4" / "gate_channel.json", channel_record)
    np.savez_compressed(root / "L4" / "thermal_channels.npz", kraus=channels,
                        draw_indices=np.asarray(retained_ids, dtype=int))
    return gate["event_ref"]


def read_channels(root, handoff, handoff_sha256):
    directory = root / "L4"
    record = json.loads((directory / "gate_channel.json").read_bytes())
    if (record["schema"] != "neutral_atom/l4-gate-channel-v1" or record["input_basis"] != handoff["basis_order"]
            or record["output_basis"] != FULL_BASIS or record["logical_output_indices"] != LOGICAL_ROWS
            or record["atom_ids"] != handoff["atom_ids"] or record["handoff_sha256"] != handoff_sha256):
        raise ValueError("gate channel does not match the saved Bell handoff, atom order or basis")
    with np.load(directory / "thermal_channels.npz", allow_pickle=False) as file:
        draws, operators = file["draw_indices"], file["kraus"]
    if (draws.ndim != 1 or not np.issubdtype(draws.dtype, np.integer)
            or draws.tolist() != record["thermal"]["draw_indices"] or len(set(draws.tolist())) != len(draws)
            or operators.shape != (len(draws), 9, 4) or not np.all(np.isfinite(operators))
            or not np.allclose(operators.conj().transpose(0, 2, 1) @ operators, np.eye(4), atol=1e-10, rtol=0)):
        raise ValueError("invalid per-draw Kraus operators or sample indices")
    return dict(zip(draws.tolist(), operators, strict=True))


def evaluate_bell(handoff, channels):
    """Sum unnormalized surviving states before conditioning on logical survival."""
    draws = handoff["draws"]
    retained = {d["draw_id"] for d in draws if all(a["retained"] for a in d["atoms"])}
    if channels.keys() != retained:
        raise ValueError("CZ channels must cover exactly the retained original draw IDs")
    before_cz = (TARGET_H @ CONTROL_H)[:, 0]
    density = np.zeros((4, 4), dtype=complex)
    leakage = 0.
    attempts = []
    for draw in draws:
        draw_id = draw["draw_id"]
        if draw_id in channels:
            output = channels[draw_id] @ before_cz
            logical = TARGET_H @ output[LOGICAL_ROWS]
            leaked = output[LEAKAGE_ROWS]
            p_leak = float(np.clip(np.vdot(leaked, leaked).real, 0, 1))
            leakage += p_leak
            density += np.outer(logical, logical.conj())
            attempts.append({"draw_id": draw_id, "cz_executed": True, "gate_leakage_probability": p_leak})
        else:
            status = "transport_loss" if all(a["initially_bound"] for a in draw["atoms"]) else "initially_unbound"
            attempts.append({"draw_id": draw_id, "cz_executed": False, "terminal_status": status})
    counts = handoff["counts"]
    survival = float(np.trace(density).real)
    return {
        **counts,
        "status": "completed" if retained else "skipped_no_retained_pair",
        "initially_unbound_pairs": counts["draws"] - counts["initially_bound_pairs"],
        "transport_loss_pairs": counts["initially_bound_pairs"] - counts["retained_pairs"],
        "gate_leakage_expected_count": leakage if retained else None,
        "gate_leakage_given_retention": leakage / len(retained) if retained else None,
        "logical_survival_expected_count": survival,
        "bell_given_logical_survival": diagnose_density_matrix(density / survival) if survival > 0 else None,
        "attempts": attempts,
    }


def replay(handoff_path, bundle_path, root):
    raw = handoff_path.read_bytes()
    handoff = validate_handoff(json.loads(raw))
    digest = hashlib.sha256(raw).hexdigest()
    bundle = json.loads(bundle_path.read_bytes())
    paths = {key: bundle_path.parent / bundle[key] for key in REFERENCE_KEYS}
    reference_bytes = {key: path.read_bytes() for key, path in paths.items()}
    reference = {key: json.loads(content) for key, content in reference_bytes.items()}
    root.mkdir(parents=True, exist_ok=False)
    inputs = root / "inputs"
    inputs.mkdir()
    (inputs / "handoff.json").write_bytes(raw)
    reference_dir = inputs / "reference"
    reference_dir.mkdir()
    for key, content in reference_bytes.items():
        (reference_dir / f"{key}.json").write_bytes(content)
    write_json(reference_dir / "bundle.json", {key: key + ".json" for key in REFERENCE_KEYS})
    event_ref = make_channels(root, handoff, reference, digest)
    channels = read_channels(root, handoff, digest) if event_ref else {}
    bell = evaluate_bell(handoff, channels)
    attempts = bell.pop("attempts")
    write_json(root / "L5" / "attempts.json", attempts)
    phases = build_bell_report()
    if not phases["ideal_reference_passed"]:
        raise ValueError("ideal Bell controls failed")
    write_json(root / "L5" / "phase_controls.json", phases["phase_controls"])
    report = dict(bell, validation="physical_validation_pending", scope="simulated_pair_transport_and_cz",
                  atom_ids=handoff["atom_ids"], sample_time_s=handoff["sample_time_s"],
                  handoff_sha256=digest, gate_event_ref=event_ref,
                  rydberg_state=reference["rydberg"]["states"]["rydberg"],
                  transport_phase_model="not_computed",
                  phase_controls="ideal_circuit_fixture",
                  event_clock="D local snapshots sampled at CZ for the reference; H gates are ideal",
                  missing_sources=["residual_phase", "axial_motion", "full_preparation_and_readout", "unknown_gate_dissipation"])
    write_json(root / "report.json", report)
    return report
