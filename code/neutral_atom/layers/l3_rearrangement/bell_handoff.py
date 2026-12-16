"""Export the selected Bell pair from a saved D transport run."""

import argparse
import hashlib
import json
import math
from pathlib import Path

from .transport import validate_transport_result


SCHEMA = "neutral_atom/d-bell-handoff-v1"


def pair_counts(draws):
    return {
        "draws": len(draws),
        "initially_bound_pairs": sum(all(atom["initially_bound"] for atom in draw["atoms"]) for draw in draws),
        "retained_pairs": sum(all(atom["retained"] for atom in draw["atoms"]) for draw in draws),
    }


def build_handoff(source):
    raw = Path(source).read_bytes()
    run = validate_transport_result(json.loads(raw))
    samples = run["thermal_samples"]
    if run["status"] != "modelled" or samples is None:
        raise ValueError("Bell handoff requires a transport result with saved thermal draws")
    pair = run["selected_pair"]
    ids = pair["atom_ids"]
    order = samples["atom_order"]
    slots = [order.index(atom_id) for atom_id in ids]
    if len(order) != len(set(order)) or pair["basis_order"] != ["00", "01", "10", "11"]:
        raise ValueError("ambiguous thermal atom order or unsupported logical basis")
    representative = [
        {key: atom[key] for key in ("atom_id", "xyz_m", "velocity_m_s", "trap_center_xyz_m")}
        for atom in pair["atoms"]
    ]
    fields = ("gate_xy_m", "gate_velocity_xy_m_s", "initially_bound", "retained")
    draws = []
    for draw_id, (positions, velocities, initially_bound, retained) in enumerate(
        zip(*(samples[name] for name in fields), strict=True)
    ):
        if any(len(values) != len(order) for values in (positions, velocities, initially_bound, retained)):
            raise ValueError(f"thermal atom axis mismatch for draw {draw_id}")
        atoms = []
        for atom, slot in zip(representative, slots, strict=True):
            atoms.append({
                "atom_id": atom["atom_id"],
                "xyz_m": [*positions[slot], atom["xyz_m"][2]],
                "velocity_m_s": [*velocities[slot], 0.0],
                "initially_bound": initially_bound[slot],
                "retained": retained[slot],
                "residual_phase_rad": None,
            })
        draws.append({"draw_id": draw_id, "atoms": atoms})
    counts = pair_counts(draws)
    saved = run["retention"]["pair"]
    if counts != {"draws": saved["draws"], "initially_bound_pairs": saved["initially_bound"],
                  "retained_pairs": saved["retained"]}:
        raise ValueError("thermal pair masks disagree with saved transport counts")
    return validate_handoff({
        "schema_version": SCHEMA,
        "interface_status": "proposed_pending_team_review",
        "validation": run["validation"],
        "demo_input": run["demo_input"],
        "source_sha256": hashlib.sha256(raw).hexdigest(),
        "geometry_run_id": run["geometry_run_id"],
        "transport_model": run["model"],
        "temperature_k": run["config"]["physical_parameters"]["temperature_k"],
        "seed": run["config"]["precision"]["seed"],
        "coordinate_frame": run["coordinate_frame"],
        "coordinate_unit": run["coordinate_unit"],
        "axial_motion": "fixed_input_plane_and_zero_axial_velocity",
        "phase_model": run["phase_model"],
        "sample_time_s": run["gate_start_s"],
        "schedule": run["schedule"],
        "atom_ids": ids,
        "basis_order": pair["basis_order"],
        "representative_atoms": representative,
        "counts": counts,
        "draws": draws,
    })


def validate_handoff(data):
    if (data["schema_version"] != SCHEMA or data["basis_order"] != ["00", "01", "10", "11"]
            or data["coordinate_frame"] != "lab_xyz" or data["coordinate_unit"] != "m"
            or data["phase_model"] != "not_computed" or data["validation"] != "physical_validation_pending"):
        raise ValueError("unsupported Bell handoff schema, basis, units or modelling status")
    ids = data["atom_ids"]
    if len(ids) != 2 or len(set(ids)) != 2 or [a["atom_id"] for a in data["representative_atoms"]] != ids:
        raise ValueError("Bell handoff requires two distinct ordered atom IDs")
    for index, draw in enumerate(data["draws"]):
        if type(draw["draw_id"]) is not int or draw["draw_id"] != index or [a["atom_id"] for a in draw["atoms"]] != ids:
            raise ValueError("draw or atom order disagrees with the original handoff numbering")
        for atom in draw["atoms"]:
            for key in ("xyz_m", "velocity_m_s"):
                if len(atom[key]) != 3 or not all(type(value) in (int, float) and math.isfinite(value) for value in atom[key]):
                    raise ValueError(f"invalid {key} for draw {index}")
            if (type(atom["initially_bound"]) is not bool or type(atom["retained"]) is not bool
                    or (atom["retained"] and not atom["initially_bound"]) or atom["residual_phase_rad"] is not None):
                raise ValueError(f"invalid transport masks or phase for draw {index}")
    if not data["draws"] or pair_counts(data["draws"]) != data["counts"]:
        raise ValueError("missing draws or inconsistent pair counts")
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("transport_result", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    handoff = build_handoff(args.transport_result)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("x", encoding="utf-8") as file:
        json.dump(handoff, file, ensure_ascii=False, separators=(",", ":"), allow_nan=False)
        file.write("\n")
    print(handoff["counts"])


if __name__ == "__main__":
    main()
