"""Replace resolved short-range layouts and recompute the p04 layout statistics."""
import argparse
import csv
import json
from pathlib import Path

from neutral_atom.io import read, write
from neutral_atom.layers.l5_circuit.week2_batch import aggregate


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--baseline-layouts", type=Path, required=True)
    parser.add_argument("--baseline-report", type=Path, required=True)
    parser.add_argument("--replacement-layouts", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    with args.baseline_layouts.open(encoding="utf-8-sig", newline="") as stream:
        baseline = list(csv.DictReader(stream))
    replacements = json.loads(args.replacement_layouts.read_text(encoding="utf-8"))
    replacement_by_id = {row["trial_id"]: row for row in replacements}
    if len(replacement_by_id) != len(replacements):
        raise ValueError("replacement trial IDs must be unique")
    baseline_by_id = {row["trial_id"]: row for row in baseline}
    if len(baseline_by_id) != len(baseline) or not set(replacement_by_id) <= set(baseline_by_id):
        raise ValueError("replacement trial IDs do not match the baseline p04 layouts")
    if any(baseline_by_id[trial]["status"] != "unresolved_arc" for trial in replacement_by_id):
        raise ValueError("only unresolved baseline layouts can be replaced")

    base_report = read(args.baseline_report)
    shots = base_report["shots_per_layout"]
    for row in replacements:
        original = baseline_by_id[row["trial_id"]]
        if row["status"] != "completed" or row["occupancy_sha256"] != original["occupancy_sha256"]:
            raise ValueError("each replacement must resolve the original occupancy")
        for name in ("bell", "grover"):
            stats = row[name]
            if stats["attempts"] != shots or sum(stats["terminals"].values()) != shots:
                raise ValueError("replacement counts must match the baseline shots per layout")

    merged = []
    for old in baseline:
        new = replacement_by_id.get(old["trial_id"])
        if new is None:
            bell = dict(successes=int(old["bell_correct"]), valid=int(old["bell_valid"]),
                        attempts=shots, terminals={})
            grover = dict(successes=int(old["grover_correct"]), valid=int(old["grover_valid"]),
                          attempts=shots, terminals={})
            geometry_success = old["geometry_success"].lower() == "true"
            resource_sufficient = int(old["n_atoms"]) >= 4
            status = old["status"]
        else:
            bell, grover = new["bell"], new["grover"]
            geometry_success = bool(new["geometry_success"])
            resource_sufficient = bool(new["resource_sufficient"])
            status = new["status"]
        merged.append(dict(trial_id=old["trial_id"], status=status, geometry_success=geometry_success,
                           resource_sufficient=resource_sufficient, bell=bell, grover=grover))

    if len(merged) != base_report["layouts"] or any(row["status"] == "unresolved_arc" for row in merged):
        raise ValueError("combined p04 report must include every layout with no unresolved rows")
    report = dict(
        validation="physical_validation_pending",
        scope="complete p04 layout set, combining frozen baseline and fresh short-range replacements",
        gate_mode="70S_thermal_short_positive_candidate",
        p_load=float(base_report["p_load"]),
        layouts=len(merged),
        shots_per_layout=shots,
        thermal_samples_per_layout=base_report["thermal_samples_per_layout"],
        resource_sufficient=sum(row["resource_sufficient"] for row in merged),
        geometry_successes=sum(row["geometry_success"] for row in merged),
        replacement_layouts=len(replacement_by_id),
        bell=aggregate(merged, "bell"),
        grover=aggregate(merged, "grover"),
        uncertainty="2000 layout bootstrap replicates (seed 20261218); only unresolved layouts were rerun",
        provenance=dict(baseline_layouts=str(args.baseline_layouts), baseline_report=str(args.baseline_report),
                        replacement_layouts=str(args.replacement_layouts)),
    )
    for algorithm in ("bell", "grover"):
        report[algorithm]["terminals"] = dict(base_report[algorithm]["known_terminals"])
        for row in replacements:
            for name, count in row[algorithm]["terminals"].items():
                report[algorithm]["terminals"][name] = report[algorithm]["terminals"].get(name, 0) + count
    write(args.out, report)
    print(report)


if __name__ == "__main__":
    main()
