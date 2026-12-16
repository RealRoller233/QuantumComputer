"""Independent A to D replay of the published PR #9 trial index and geometry counts."""
import csv
import hashlib
import io
import json
from pathlib import Path

import numpy as np

from neutral_atom.io import check, read
from neutral_atom.layers.l3_rearrangement.a_adapter import FIELDS, adapt_a_inputs
from neutral_atom.layers.l3_rearrangement.json_interface import create_input_json
from neutral_atom.layers.l3_rearrangement.planner import plan_rearrangement


BASE = Path("results/week2/l2_preparation")
EXAMPLES = BASE / "representative_inputs"


def check_example(path):
    manifest = read(path / "manifest.json")
    for key, info in manifest["files"].items():
        assert hashlib.sha256((path / key).read_bytes()).hexdigest() == info["sha256"]
    data = create_input_json(path)
    e = read(path / "e_preparation.json")
    check("preparation", e)
    occupied = [row for row in data["occupancy"] if row["occupied"]]
    assert [a["atom_id"] for a in e["atoms"]] == [r["atom_id"] for r in occupied]
    for atom, row in zip(e["atoms"], occupied, strict=True):
        np.testing.assert_allclose(atom["xyz_m"], [row[k]*1e-6 for k in FIELDS[2:5]], rtol=0, atol=1e-18)
    assert manifest["trial_id"] == data["preparation"]["loading"]["trial_id"]
    return data


def replay():
    examples = {p.name: check_example(p) for p in EXAMPLES.iterdir() if p.is_dir()}
    assert len(examples) == 5
    data = examples["baseline_sufficient"]
    screening = read(Path("configs/knobs/l2_preparation_week2_optimization.json"))["tweezer"]
    final = data["preparation"]["cooling"]["temperature_final_uK"]
    depth = data["preparation"]["tweezer"]["depth_mK"]
    limit = screening["max_temperature_to_depth_ratio"]
    print("screening vs transport (uK)", screening["screening_temperature_uK"], final,
          "ratio", final / (depth * 1000), "limit", limit,
          "passing depth candidates at transport temperature (mK)",
          [d for d in screening["depth_candidates_mK"] if final / (d * 1000) <= limit])
    summary = read(BASE / "d_rearrangement_summary.json")
    with (BASE / "loading_scan.csv").open() as f:
        scan = list(csv.DictReader(f))
    stream = io.StringIO()
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow("trial_id p_index trial_index p_load seed n_sites n_atoms target_needed_atoms resource_sufficient occupancy_file occupancy_sha256".split())
    digest = hashlib.sha256()
    total, successes, atom_count = 0, 0, 0
    for point, expected in zip(scan, summary["points"], strict=True):
        i, p, count = int(point["p_index"]), float(point["p_load"]), int(point["n_trials"])
        seeds = np.random.SeedSequence([20261215, i]).generate_state(count)
        enough = filled = 0
        for j, seed in enumerate(seeds):
            mask = (np.random.default_rng(seed).random(16) < p).astype(np.uint8)
            trial = f"p{i:02d}_t{j:04d}"
            n = int(mask.sum())
            row = dict(trial_id=trial, p_index=i, trial_index=j, p_load=p, seed=int(seed),
                       n_sites=16, n_atoms=n, target_needed_atoms=4, resource_sufficient=n >= 4)
            digest.update(json.dumps(row, sort_keys=True, separators=(",", ":")).encode())
            digest.update(mask.tobytes())
            records = []
            table = io.StringIO()
            sites = csv.DictWriter(table, fieldnames=FIELDS, lineterminator="\n")
            sites.writeheader()
            k = 0
            for site, taken in zip(data["occupancy"], mask, strict=True):
                entry = dict(site, occupied=int(taken), atom_id=f"{trial}_A{k:04d}" if taken else "")
                records.append(entry)
                sites.writerow(entry)
                k += int(taken)
            writer.writerow([*row.values(), f"trials/p{i:02d}/{trial}.csv", hashlib.sha256(table.getvalue().encode()).hexdigest()])
            scenario, _ = adapt_a_inputs(records, data["machine"], {"loading": row}, {})
            result = plan_rearrangement(scenario, strategy="greedy_then_backtracking")
            enough += n >= 4
            filled += result["success"]
            atom_count += n
        assert filled == expected["geometry_successes"]
        assert enough == int(point["resource_successes"]) == expected["resource_sufficient_trials"]
        assert filled/count == expected["rearrangement_success_rate"]
        assert filled/enough == expected["conditional_rearrangement_success_rate"]
        print(p, enough, filled, count)
        total += count
        successes += filled
    blob = stream.getvalue().encode()
    sha = hashlib.sha1(b"blob %d\0" % len(blob) + blob).hexdigest()
    print(total, successes, atom_count, digest.hexdigest(), sha)
    assert digest.hexdigest() == summary["a_trial_digest"]
    assert sha == "c0b3415aa96116267fa8ecdab3aa2ad62ad5c917"  # PR #9 loading_trials.csv


if __name__ == "__main__":
    replay()
