"""D/L3 批量消费 A 第二周公开运行目录；仅做几何重排统计。"""
import argparse
import copy
import csv
import hashlib
import json
import math
import platform
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path
from statistics import NormalDist

import numpy as np

from .a_adapter import adapt_a_inputs
from .json_interface import build_output_json, read_output_json
from .planner import plan_rearrangement

ROOT = Path(__file__).resolve().parents[4]
PUBLIC_FIELDS = ["trial_id", "p_index", "trial_index", "p_load", "seed", "n_sites",
                 "n_atoms", "target_needed_atoms", "resource_sufficient"]


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def write_json(path, payload):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8", newline="\n")


def write_csv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parse_bool(value):
    if value == "True":
        return True
    if value == "False":
        return False
    raise ValueError("非法布尔字符串")


def public_trial(row):
    return {
        "trial_id": row["trial_id"],
        "p_index": int(row["p_index"]),
        "trial_index": int(row["trial_index"]),
        "p_load": float(row["p_load"]),
        "seed": int(row["seed"]),
        "n_sites": int(row["n_sites"]),
        "n_atoms": int(row["n_atoms"]),
        "target_needed_atoms": int(row["target_needed_atoms"]),
        "resource_sufficient": parse_bool(row["resource_sufficient"]),
    }


def independent_trial_digest(rows):
    digest = hashlib.sha256()
    for row in rows:
        public = public_trial(row)
        digest.update(json.dumps(public, sort_keys=True, separators=(",", ":")).encode("utf-8"))
        path = row["_a_run"] / row["occupancy_file"]
        if sha256(path) != row["occupancy_sha256"]:
            raise ValueError(f"{public['trial_id']} 占据文件摘要不匹配")
        with path.open(encoding="utf-8", newline="") as handle:
            records = list(csv.DictReader(handle))
        occupied = np.array([int(record["occupied"]) for record in records], dtype=np.uint8)
        digest.update(occupied.tobytes())
    return digest.hexdigest()


def wilson(successes, total, confidence=0.95):
    if total == 0:
        return None, None
    z = NormalDist().inv_cdf(0.5 + confidence / 2)
    p = successes / total
    denominator = 1 + z**2 / total
    centre = (p + z**2 / (2 * total)) / denominator
    half = z * math.sqrt(p * (1 - p) / total + z**2 / (4 * total**2)) / denominator
    low = 0.0 if successes == 0 else centre - half
    high = 1.0 if successes == total else centre + half
    return low, high


def run_batch(a_run, out, max_trials_per_point=None, max_search_states=10000):
    started = time.time()
    started_at = time.strftime("%Y-%m-%dT%H:%M:%S%z")
    a_run = a_run.resolve()
    if out.exists():
        raise FileExistsError("D 批量输出目录已存在")
    out.mkdir(parents=True)
    manifest = read_json(a_run / "batch_manifest.json")
    if manifest.get("schema") != "neutral_atom/a-week2-batch-v1" or manifest.get("demo_input") != 0:
        raise ValueError("A 输入不是第二周正式批量契约")
    with (a_run / manifest["trial_table"]).open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    for row in rows:
        row["_a_run"] = a_run
    if independent_trial_digest(rows) != manifest["trial_digest"]:
        raise ValueError("A 批量试验内容或公开摘要不匹配")
    machine = read_json(a_run / "machine_week2.json")
    preparation_template = read_json(a_run / "preparation.json")
    upstream_report = read_json(a_run / "report.json")
    if max_trials_per_point is not None:
        counts = Counter()
        selected = []
        for row in rows:
            p_index = int(row["p_index"])
            if counts[p_index] < max_trials_per_point:
                selected.append(row)
                counts[p_index] += 1
        rows = selected

    results = []
    representatives = {}
    counterfactual_cases = []
    for index, row in enumerate(rows):
        public = public_trial(row)
        occupancy_path = a_run / row["occupancy_file"]
        with occupancy_path.open(encoding="utf-8", newline="") as handle:
            records = list(csv.DictReader(handle))
        preparation = copy.deepcopy(preparation_template)
        preparation["loading"] = {
            "trial_id": public["trial_id"], "seed": public["seed"], "p_load": public["p_load"],
            "n_sites": public["n_sites"], "n_atoms": public["n_atoms"],
            "target_needed_atoms": public["target_needed_atoms"],
            "resource_sufficient": public["resource_sufficient"], "demo_input": 0,
        }
        scenario, metadata = adapt_a_inputs(records, machine, preparation, upstream_report)
        report = plan_rearrangement(scenario, strategy="greedy_then_backtracking",
                                    max_search_states=max_search_states)
        report.update(
            input_kind="a_week2_formal_batch", demo_input=0, upstream=metadata,
            provenance={"occupancy": {"path": row["occupancy_file"], "sha256": sha256(occupancy_path)},
                        "a_trial_digest": manifest["trial_digest"]},
            input_scenario=scenario, run_id=f"d_week2_{public['trial_id']}")
        report["assumptions"][0] = "Geometry and occupancy read from A week2 files; physical validation remains pending."
        output = build_output_json(report, metadata)
        output_path = out / "trials" / f"p{public['p_index']:02d}" / f"{public['trial_id']}.json"
        write_json(output_path, output)
        read_output_json(output_path)
        result = {
            **public,
            "geometry_success": report["success"],
            "failure_reason": report["failure_reason"] or "",
            "move_count": report["metrics"]["move_count"],
            "total_distance_m": report["metrics"]["total_distance_um"] * 1e-6,
            "visited_states": report["search"]["visited_states"],
            "output_file": output_path.relative_to(out).as_posix(),
            "output_sha256": sha256(output_path),
        }
        results.append(result)
        if not counterfactual_cases and report["success"] and max_search_states > 1:
            limited = plan_rearrangement(scenario, strategy="greedy_then_backtracking", max_search_states=1)
            if limited["failure_reason"] == "search_limit_reached":
                limited.update(input_kind=report["input_kind"], demo_input=0, upstream=metadata,
                               provenance=report["provenance"], input_scenario=scenario,
                               run_id=report["run_id"] + "_limit1")
                example = "representative/search_limit_counterfactual.json"
                write_json(out / example, build_output_json(limited, metadata))
                read_output_json(out / example)
                counterfactual_cases.append({"artifact": example, "trial_id": public["trial_id"],
                                             "max_search_states": 1, "failure_reason": limited["failure_reason"]})
        if report["success"]:
            representatives.setdefault("success", output_path)
        else:
            representatives.setdefault(report["failure_reason"], output_path)
        if (index + 1) % 100 == 0 or index + 1 == len(rows):
            write_csv(out / "d_rearrangement_trials.csv", results)

    points = []
    for p_index, p_load in enumerate(manifest["p_load_values"]):
        selected = [row for row in results if row["p_index"] == p_index]
        if not selected:
            continue
        successes = sum(row["geometry_success"] for row in selected)
        resource = [row for row in selected if row["resource_sufficient"]]
        conditional_successes = sum(row["geometry_success"] for row in resource)
        low, high = wilson(successes, len(selected))
        conditional_low, conditional_high = wilson(conditional_successes, len(resource))
        points.append({
            "p_index": p_index,
            "p_load": p_load,
            "n_trials": len(selected),
            "geometry_successes": successes,
            "rearrangement_success_rate": successes / len(selected),
            "wilson_low": low,
            "wilson_high": high,
            "resource_sufficient_trials": len(resource),
            "conditional_successes": conditional_successes,
            "conditional_rearrangement_success_rate": conditional_successes / len(resource) if resource else None,
            "conditional_wilson_low": conditional_low,
            "conditional_wilson_high": conditional_high,
            "failure_reasons": dict(Counter(row["failure_reason"] for row in selected if row["failure_reason"])),
        })
    artifacts = ["d_rearrangement_trials.csv", *(case["artifact"] for case in counterfactual_cases)]
    for label, source in representatives.items():
        relative = Path("representative") / f"{label}.json"
        destination = out / relative
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_bytes(source.read_bytes())
        artifacts.append(relative.as_posix())
    total_success = sum(row["geometry_success"] for row in results)
    low, high = wilson(total_success, len(results))
    summary = {
        "schema": "neutral_atom/d-week2-rearrangement-summary-v1",
        "a_run_id": manifest["run_id"],
        "a_trial_digest": manifest["trial_digest"],
        "d_run_id": out.parent.name,
        "n_trials_total": len(results),
        "max_trials_per_point": max_trials_per_point,
        "points": points,
        "overall": {
            "geometry_successes": total_success,
            "rearrangement_success_rate": total_success / len(results),
            "wilson_low": low,
            "wilson_high": high,
        },
        "success_scope": "geometry_only",
        "counterfactual_cases": counterfactual_cases,
        "runtime": {
            "started_at": started_at,
            "finished_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
            "elapsed_s": round(time.time() - started, 3),
            "platform": platform.platform(),
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "git_commit": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
            "git_dirty": bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()),
        },
        "ready_for_physical_gate": False,
        "e_arrival_schema_compatible": False,
        "validation": "physical_validation_pending",
        "missing_sources": ["transport_dynamics", "transport_loss", "arrival_velocity", "residual_phase"],
        "artifacts": artifacts,
    }
    write_json(out / "d_rearrangement_summary.json", summary)
    return summary


def main():
    parser = argparse.ArgumentParser(description="A week2 批量公开文件 → D 几何重排统计")
    parser.add_argument("--a-run", type=Path, required=True)
    parser.add_argument("--run-id", default="week2-d-rearrangement-" + time.strftime("%Y%m%dT%H%M%S"))
    parser.add_argument("--max-trials-per-point", type=int)
    parser.add_argument("--max-search-states", type=int, default=10000)
    args = parser.parse_args()
    out = ROOT / "runs" / args.run_id / "l3_rearrangement"
    summary = run_batch(args.a_run, out, args.max_trials_per_point, args.max_search_states)
    print("D week2 geometry batch:", summary["n_trials_total"], "trials")
    print("Overall success:", summary["overall"]["rearrangement_success_rate"])
    print("Output:", out)


if __name__ == "__main__":
    main()
