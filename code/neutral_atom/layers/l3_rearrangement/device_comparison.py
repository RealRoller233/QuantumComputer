"""Paired L3 benchmark for device, path policy and blocking clearance."""

import argparse
from collections import Counter
from copy import deepcopy
import csv
import hashlib
from itertools import combinations
import json
import math
from pathlib import Path

import numpy as np

from .a_adapter import adapt_a_inputs, read_json
from .benchmark import ROOT, write
from .json_interface import build_output_json, load_input_json
from .planner import plan_rearrangement
from .transport import evaluate_transport, interval, validate_config


def validate_settings(settings):
    def positive(value):
        return type(value) in (int, float) and math.isfinite(value) and value > 0

    for key in ("trials", "max_search_states"):
        if type(settings[key]) is not int or settings[key] < 1:
            raise ValueError(f"{key} 必须为正整数")
    for key in ("occupancy_seed", "thermal_seed"):
        if type(settings[key]) is not int or settings[key] < 0:
            raise ValueError(f"{key} 必须为非负整数")
    for key in ("load_probability", "success_tolerance_fraction"):
        if type(settings[key]) not in (int, float) or not 0 <= settings[key] <= 1:
            raise ValueError(f"{key} 必须在 0 和 1 之间")
    for key in ("minimum_design_clearance_um", "continuous_reference_distance_um",
                "continuous_reference_duration_us"):
        if not positive(settings[key]):
            raise ValueError(f"{key} 必须为有限正数")
    gaps = settings["clearances_um"]
    if not isinstance(gaps, list) or not gaps or not all(positive(gap) for gap in gaps) or len(set(gaps)) != len(gaps):
        raise ValueError("clearances_um 必须包含唯一的有限正数")
    devices = settings["devices"]
    if set(devices) != {"AOM", "SLM", "EOM"}:
        raise ValueError("器件设置必须包含 AOM、SLM、EOM")
    slm = devices["SLM"]
    for key in ("refresh_hz", "max_displacement_um_per_frame", "reference_distance_um", "reference_retention"):
        if not positive(slm[key]):
            raise ValueError(f"SLM {key} 必须为有限正数")
    if slm["reference_retention"] > 1:
        raise ValueError("SLM 参考保留率不能超过 1")
    for device in ("AOM", "EOM"):
        settle = devices[device]["settle_us_per_move"]
        if settle != 0 and not positive(settle):
            raise ValueError(f"{device} settle_us_per_move 必须为有限非负数")


def slm_result(moves, settings, hold_s, initially_bound):
    """Serial hologram frames and a distance-scaled literature survival proxy."""
    frames = 0
    for move in moves:
        points = [move["start_um"], *move.get("waypoints_um", []), move["end_um"]]
        frames += sum(math.ceil(math.dist(a, b) / settings["max_displacement_um_per_frame"])
                      for a, b in zip(points, points[1:]))
    distance_um = math.fsum(move["distance_um"] for move in moves)
    probability = settings["reference_retention"] ** (distance_um / settings["reference_distance_um"])
    return {"duration_ms": 1000 * (frames / settings["refresh_hz"] + hold_s),
            "initially_bound": initially_bound, "retained": initially_bound * probability,
            "conditional_retention_model": probability, "frame_count": frames}


def summarize(trials, settings):
    keys = list(trials[0]["conditions"])
    active_keys = [key for key in keys if any(t["conditions"][key]["success"] for t in trials)]
    paired = [t for t in trials if active_keys and all(t["conditions"][k]["success"] for k in active_keys)]
    # Bootstrap at the loading-trial level so thermal draws sharing a plan stay together.
    indices = np.random.default_rng(settings["occupancy_seed"] + 1).integers(
        len(trials), size=(2000, len(trials)))
    table = []
    for key in keys:
        plans = [trial["conditions"][key] for trial in trials]
        good = [p for p in plans if p["success"]]
        geometry_rate = interval(len(good), len(trials))
        for device in settings["devices"]:
            scored = [p["devices"][device] for p in good]
            times = [row["duration_ms"] for row in scored]
            common_times = [t["conditions"][key]["devices"][device]["duration_ms"] for t in paired] if good else []
            score = np.array([p["devices"][device]["retained"] if p["success"] else 0. for p in plans], dtype=float)
            score /= settings["thermal_samples"]
            table.append({
                "condition_id": key, "device": device, "path": plans[0]["path"],
                "clearance_um": plans[0]["clearance_um"],
                "geometry_rate": geometry_rate["rate"],
                "geometry_successes": len(good), "geometry_trials": len(trials),
                "geometry_wilson95": geometry_rate["wilson95"],
                "modeled_success_rate": float(np.mean(score)),
                "modeled_success_bootstrap95": np.quantile(score[indices].mean(axis=1), [.025, .975]).tolist(),
                "conditional_retention_rate": (sum(row["retained"] for row in scored)
                                               / sum(row["initially_bound"] for row in scored)
                                               if sum(row["initially_bound"] for row in scored) else None),
                "median_ms_successful_geometry": float(np.median(times)) if times else None,
                "median_ms_common_geometry": float(np.median(common_times)) if common_times else None,
                "common_geometry_trials": len(common_times),
                "plans_using_detours": sum(any("waypoints_um" in m for m in p["moves"]) for p in good),
                "failure_reasons": dict(Counter(p["failure_reason"] for p in plans if not p["success"])),
            })
    return table, [t["trial"] for t in paired]


def recommend(table, settings, *, exclude_unvalidated):
    eligible = [row for row in table if row["clearance_um"] >= settings["minimum_design_clearance_um"]
                and row["median_ms_common_geometry"] is not None
                and (not exclude_unvalidated or settings["devices"][row["device"]]["planning_baseline"])]
    if not eligible:
        return None
    best_rate = max(row["modeled_success_rate"] for row in eligible)
    candidates = [row for row in eligible if row["modeled_success_rate"] >= best_rate - settings["success_tolerance_fraction"]]
    return min(candidates, key=lambda row: (row["median_ms_common_geometry"], -row["modeled_success_rate"],
                                            -row["clearance_um"], row["path"] != "straight"))


def motion_config(settings, transport_settings):
    config = deepcopy(transport_settings)
    config["precision"].update(samples=settings["thermal_samples"], steps_per_period=settings["steps_per_period"])
    config["schedule"].update(
        move_duration_s=settings["continuous_reference_duration_us"] * 1e-6,
        reference_distance_m=settings["continuous_reference_distance_um"] * 1e-6,
        gate_hold_s=settings["gate_hold_us"] * 1e-6)
    validate_config(config)
    return config


def score_plan(report, geometry_metadata, provenance, run_id, settings, config):
    geometry = build_output_json(dict(report, run_id=run_id, provenance=provenance), geometry_metadata)
    outcomes = {}
    for device in ("AOM", "EOM"):
        config["schedule"]["settle_per_move_s"] = settings["devices"][device]["settle_us_per_move"] * 1e-6
        state = evaluate_transport(geometry, config, include_samples=False, include_trace=False)
        targets = state["retention"]["targets"]
        outcomes[device] = {
            "duration_ms": 1e3 * state["gate_start_s"],
            "initially_bound": targets["initially_bound"], "retained": targets["retained"],
            "conditional_retention_model": targets["conditional_retention"]["rate"],
        }
    outcomes["SLM"] = slm_result(report["moves"], settings["devices"]["SLM"],
                                 config["schedule"]["gate_hold_s"], outcomes["AOM"]["initially_bound"])
    return outcomes


def compare_paths(case, target_spacing, limit):
    if case["min_separation_um"] > target_spacing:
        blocked = {"success": False, "failure_reason": "target_spacing_below_clearance", "moves": []}
        return (("straight", blocked), ("detour", blocked))
    straight = plan_rearrangement(case, "greedy_then_backtracking", limit)
    detour = straight if straight["success"] or straight["failure_reason"] == "insufficient_atoms" else plan_rearrangement(
        case, "greedy_then_detour", limit)
    return (("straight", straight), ("detour", detour))


def evaluate_case(case, target_spacing, metadata, provenance, number, settings, config):
    trial = {"trial": number, "occupied_sites": [a["site_id"] for a in case["atoms"]], "conditions": {}}
    cache = {}
    for clearance in settings["clearances_um"]:
        case["min_separation_um"] = clearance
        for path, report in compare_paths(case, target_spacing, settings["max_search_states"]):
            row = {key: report[key] for key in ("success", "failure_reason", "moves")}
            row.update(path=path, clearance_um=clearance)
            trial["conditions"][f"{path}@{str(float(clearance)).removesuffix('.0')}"] = row
            if report["success"]:
                route_key = json.dumps(row["moves"], sort_keys=True)
                if route_key not in cache:
                    cache[route_key] = score_plan(report, metadata, provenance, f"device-comparison-{number}", settings, config)
                row["devices"] = cache[route_key]
    return trial


def blocking_stress(scenario, target_spacing, metadata, provenance, settings, config):
    """Prefill three real gate sites and leave one eligible atom behind an occupied gate."""
    reserve = "reservoir:r3c2"
    if reserve not in {site["site_id"] for site in scenario["sites"]}:
        return None
    occupied = [reserve, "gate:r0c0", "gate:r0c1", "gate:r1c0"]
    case = dict(scenario, atoms=[{"atom_id": f"stress_atom_{i}", "site_id": site} for i, site in enumerate(occupied)])
    config["precision"]["seed"] = settings["thermal_seed"] + settings["trials"]
    return evaluate_case(case, target_spacing, metadata, provenance, "blocked", settings, config)


def run(source, settings, transport_settings, *, progress=False, stress_only=False):
    validate_settings(settings)
    records, machine, prep, upstream, provenance = load_input_json(source)
    scenario, metadata = adapt_a_inputs(records, machine, prep, upstream)
    reservoir = [s["site_id"] for s in scenario["sites"] if s["site_id"] not in scenario["target_sites"]]
    targets = [s["position_um"] for s in scenario["sites"] if s["site_id"] in scenario["target_sites"]]
    target_spacing = min(math.dist(a, b) for a, b in combinations(targets, 2))
    config = motion_config(settings, transport_settings)
    stress = blocking_stress(scenario, target_spacing, metadata, provenance, settings, config)
    if stress_only:
        return stress
    masks = (np.random.default_rng(settings["occupancy_seed"]).random((settings["trials"], len(reservoir)))
             < settings["load_probability"])
    trials = []
    for number, mask in enumerate(masks):
        case = dict(scenario, atoms=[{"atom_id": f"site_atom_{i:02d}", "site_id": site}
                                     for i, (site, loaded) in enumerate(zip(reservoir, mask)) if loaded])
        config["precision"]["seed"] = settings["thermal_seed"] + number
        trials.append(evaluate_case(case, target_spacing, metadata, provenance, number, settings, config))
        if progress and (number + 1) % 10 == 0:
            print(f"Finished {number + 1}/{len(masks)} paired loading trials", flush=True)
    table, paired = summarize(trials, settings)
    return {
        "schema_version": "neutral_atom/d-device-comparison-v1", "validation": "physical_validation_pending",
        "settings": settings, "physical_parameters": config["physical_parameters"], "source": provenance,
        "sites": scenario["sites"], "target_sites": scenario["target_sites"], "target_spacing_um": target_spacing,
        "trials": trials, "blocking_stress": stress,
        "summary": table, "common_geometry_trial_indices": paired,
        "recommendation": {
            "model_fastest_at_target_success": recommend(table, settings, exclude_unvalidated=False),
            "hardware_baseline_at_target_success": recommend(table, settings, exclude_unvalidated=True),
        },
        "missing_sources": ["measured_clearance_and_trap_crosstalk", "handoff_and_background_losses",
                            "calibrated_AOD_EOD_settling_and_range", "matching_SLM_loss_calibration"],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=ROOT / "examples/contracts/d_rearrangement_input_v1.json")
    parser.add_argument("--config", type=Path, default=ROOT / "configs/knobs/d_device_comparison.json")
    parser.add_argument("--transport-config", type=Path, default=ROOT / "configs/knobs/d_transport.json")
    parser.add_argument("--out", type=Path, default=ROOT / "runs/d-device-comparison")
    args = parser.parse_args()
    result = run(args.input, read_json(args.config), read_json(args.transport_config), progress=True)
    result["configuration_hashes"] = {name: hashlib.sha256(path.read_bytes()).hexdigest()
                                      for name, path in (("comparison", args.config), ("transport", args.transport_config))}
    args.out.mkdir(parents=True, exist_ok=True)
    write(args.out / "comparison.json", result)
    with (args.out / "summary.csv").open("w", newline="", encoding="utf-8-sig") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(result["summary"][0]))
        writer.writeheader()
        writer.writerows(result["summary"])
    for kind, selected in result["recommendation"].items():
        print(kind, json.dumps(selected, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
