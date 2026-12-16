"""固定输入 benchmark + 多步运动扫描；文件落盘后再画图。"""

import argparse
import copy
import hashlib
import json
from pathlib import Path
import platform
import time

import numpy as np

if __package__:
    from .a_adapter import adapt_a_inputs, read_json
    from .a_demo import run
    from .json_interface import load_input_json, read_output_json
    from .planner import plan_rearrangement
    from .transport import evaluate_transport, interval, meets_constraints, validate_config, validate_transport_result
else:
    from a_adapter import adapt_a_inputs, read_json
    from a_demo import run
    from json_interface import load_input_json, read_output_json
    from planner import plan_rearrangement
    from transport import evaluate_transport, interval, meets_constraints, validate_config, validate_transport_result

ROOT = Path(__file__).resolve().parents[4]


def write(path, data):
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def geometry_benchmark(scenario, settings):
    trials, seed, probability = settings["trials"], settings["seed"], settings["load_probability"]
    if type(trials) is not int or not 1 <= trials <= 1000 or not 0 <= probability <= 1:
        raise ValueError("benchmark trials 应为 1..1000，装载概率为 0..1")
    if type(settings["max_search_states"]) is not int or settings["max_search_states"] < 1:
        raise ValueError("非法搜索上限")
    source_sites = [site["site_id"] for site in scenario["sites"] if site["site_id"] not in scenario["target_sites"]]
    masks = np.random.default_rng(seed).random((trials, len(source_sites))) < probability
    policies = ["greedy", "greedy_then_backtracking"]
    rows = []
    for number, mask in enumerate(masks):
        case = copy.deepcopy(scenario)
        case["atoms"] = [{"atom_id": f"trial_atom_{index:02d}", "site_id": site}
                         for index, (site, occupied) in enumerate(zip(source_sites, mask)) if occupied]
        for policy in policies:
            started = time.perf_counter()
            result = plan_rearrangement(case, strategy=policy, max_search_states=settings["max_search_states"])
            elapsed = time.perf_counter()-started
            rows.append({"trial": number, "policy": policy, "occupied_sites": [a["site_id"] for a in case["atoms"]],
                         "resource_sufficient": len(case["atoms"]) >= len(case["target_sites"]),
                         "success": result["success"], "failure_reason": result["failure_reason"],
                         "metrics": result["metrics"], "planning_wall_time_s": elapsed})
    summaries = {}
    for policy in policies:
        selected = [row for row in rows if row["policy"] == policy]
        sufficient = [row for row in selected if row["resource_sufficient"]]
        successful = [row for row in selected if row["success"]]
        reasons = {}
        for row in selected:
            if not row["success"]:
                reasons[row["failure_reason"]] = reasons.get(row["failure_reason"], 0)+1
        summaries[policy] = {"all_trials": interval(len(successful), trials),
                             "resource_sufficient_trials": interval(sum(row["success"] for row in sufficient), len(sufficient)),
                             "failure_reasons": reasons,
                             "mean_moves_success_only": float(np.mean([row["metrics"]["move_count"] for row in successful])) if successful else None,
                             "mean_distance_success_only_m": float(np.mean([row["metrics"]["total_distance_um"]*1e-6 for row in successful])) if successful else None,
                             "mean_planning_wall_time_s": float(np.mean([row["planning_wall_time_s"] for row in selected]))}
    paired = [number for number in range(trials) if all(row["success"] for row in rows if row["trial"] == number)]
    return {"schema_version": "neutral_atom/d-geometry-benchmark-v1", "settings": settings,
            "input_kind": "synthetic_Bernoulli_occupancy_development_benchmark",
            "validation": "physical_validation_pending", "source_sites": source_sites,
            "paired_trial_indices_both_succeed": paired, "summaries": summaries, "trials": rows,
            "comparison_note": "All-trial success uses identical occupancy masks. Success-only costs have different denominators; compare costs on paired successful trials only.",
            "paired_costs": {policy: {"trial_indices": paired,
                                      "distance_m": [row["metrics"]["total_distance_um"]*1e-6 for row in rows if row["policy"] == policy and row["trial"] in paired]}
                             for policy in policies}}


def scan_transport(geometry, config):
    durations = config["optimization"]["move_durations_s"]
    if not durations or len(durations) > 30 or any(type(t) not in (int, float) or not np.isfinite(t) or t <= 0 for t in durations):
        raise ValueError("时长扫描应包含 1..30 个有限正数")
    constraints = config["optimization"]["constraints"]
    if not 0 <= constraints["minimum_target_retention_wilson_lower95"] <= 1 or any(
            not np.isfinite(constraints[k]) or constraints[k] <= 0 for k in ("maximum_target_cold_offset_m", "maximum_target_cold_speed_m_s")):
        raise ValueError("非法优化约束")
    candidates = []
    for duration in sorted(set(durations)):
        parameters = copy.deepcopy(config)
        parameters["schedule"]["move_duration_s"] = duration
        state = evaluate_transport(geometry, parameters, include_samples=False)
        candidates.append({"move_duration_s": duration, "satisfies_constraints": meets_constraints(state, constraints), "result": state})
    feasible = [c for c in candidates if c["satisfies_constraints"]]
    selected = min(feasible, key=lambda c: c["result"]["metrics"]["transport_duration_s"]) if feasible else None
    return {"schema_version": "neutral_atom/d-duration-scan-v1", "constraints": constraints,
            "constraint_status": config["optimization"]["constraint_status"],
            "objective": config["optimization"]["objective"], "common_random_seed": config["precision"]["seed"],
            "candidates": candidates, "selected_move_duration_s": selected["move_duration_s"] if selected else None,
            "status": "grid_candidate_selected" if selected else "no_feasible_grid_candidate",
            "selection_note": "Selection and evaluation share development samples; not an independent validation or a global optimum."}


def convergence_check(geometry, config, base):
    refined = copy.deepcopy(config)
    refined["precision"]["steps_per_period"] *= 2
    fine = evaluate_transport(geometry, refined, include_samples=False)
    differences = {key: abs(fine["metrics"][key]-base["metrics"][key]) for key in
                   ("target_cold_offset_max_m", "target_cold_speed_max_m_s", "target_cold_energy_max_k")}
    rates = [r["retention"]["targets"]["conditional_retention"]["rate"] for r in (fine, base)]
    retention_change = abs(rates[0]-rates[1]) if all(r is not None for r in rates) else None
    tolerances = {"target_cold_offset_max_m": 1e-9, "target_cold_speed_max_m_s": 1e-3, "target_cold_energy_max_k": 1e-6}
    return {"coarse_steps_per_period": config["precision"]["steps_per_period"],
            "fine_steps_per_period": refined["precision"]["steps_per_period"], "absolute_differences": differences,
            "absolute_tolerances": tolerances, "retention_rate_absolute_change": retention_change,
            "retention_rate_tolerance": 0.02,
            "passed": all(differences[k] <= tolerances[k] for k in differences) and retention_change is not None and retention_change <= 0.02,
            "scope": "time-step convergence only; not model or physical validation"}


def plot_benchmark(directory):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    directory = Path(directory)
    scan = read_json(directory/"transport_scan.json")
    geometry = read_json(directory/"geometry_benchmark.json")
    candidates = scan["candidates"]
    times = [c["result"]["metrics"]["transport_duration_s"]*1e6 for c in candidates]
    survival = [c["result"]["retention"]["targets"]["conditional_retention"] for c in candidates]
    fig, axes = plt.subplots(2, 2, figsize=(11, 8), layout="constrained")
    labels = ["Greedy", "Backtracking"]
    values = [geometry["summaries"][p]["all_trials"]["rate"] for p in ("greedy", "greedy_then_backtracking")]
    axes[0, 0].bar(labels, values, color=["#d68b17", "#1876b8"])
    axes[0, 0].set(title="Geometry completion (all identical trials)", ylabel="Fraction", ylim=(0, 1.15))
    for i, value in enumerate(values):
        axes[0, 0].text(i, value+.025, f"{value:.1%}", ha="center")
    axes[0, 1].errorbar(times, [s["rate"] if s["rate"] is not None else np.nan for s in survival],
                      yerr=[[max(0., s["rate"]-s["wilson95"][0]) if s["wilson95"] else 0. for s in survival],
                            [max(0., s["wilson95"][1]-s["rate"]) if s["wilson95"] else 0. for s in survival]],
                      fmt="o-", capsize=4)
    axes[0, 1].axhline(scan["constraints"]["minimum_target_retention_wilson_lower95"], ls="--", color="gray")
    axes[0, 1].set(title="All 4 targets retained | initially bound", ylabel="Model probability (Wilson 95%)", ylim=(0, 1.05))
    for axis, key, factor, label, limit in [
        (axes[1, 0], "target_cold_offset_max_m", 1e9, "Max cold-center offset (nm)", "maximum_target_cold_offset_m"),
        (axes[1, 1], "target_cold_speed_max_m_s", 1, "Max cold-center speed (m/s)", "maximum_target_cold_speed_m_s")]:
        axis.plot(times, [c["result"]["metrics"][key]*factor for c in candidates], "o-")
        axis.axhline(scan["constraints"][limit]*factor, ls="--", color="gray")
        axis.set(ylabel=label)
        axis.set_yscale("log")
    for axis in (axes[0, 1], axes[1, 0], axes[1, 1]):
        axis.set_xscale("log")
        chosen_time = next((c["result"]["metrics"]["transport_duration_s"]*1e6 for c in candidates
                            if c["move_duration_s"] == scan["selected_move_duration_s"]), times[len(times)//2])
        tick_times = times if len(times) <= 7 else sorted(set([times[0], times[2], chosen_time, times[-1]]))
        axis.set_xticks(tick_times, [f"{t:.0f}" for t in tick_times], minor=False)
        from matplotlib.ticker import NullFormatter
        axis.xaxis.set_minor_formatter(NullFormatter())
        axis.set_xlabel("Total schedule to gate (us, log scale)")
        axis.grid(alpha=.2)
    fig.suptitle("D metrics: geometry and effective transport\nCommon thermal draws | 2D model | phase not computed | physical validation pending")
    fig.savefig(directory/"transport_metrics.png", dpi=160)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description="D 几何对照 + 连续搬运动力学 + 时长优化")
    parser.add_argument("--input-json", type=Path, default=ROOT/"examples/contracts/d_rearrangement_input_v1.json")
    parser.add_argument("--transport-config", type=Path, default=ROOT/"configs/knobs/d_transport.json")
    parser.add_argument("--output-root", type=Path, default=ROOT/"runs")
    parser.add_argument("--plot-run", type=Path, help="仅从已保存 JSON 重画图")
    args = parser.parse_args()
    if args.plot_run:
        plot_benchmark(args.plot_run)
        return
    config = read_json(args.transport_config)
    validate_config(config)
    _, directory = run(None, args.output_root, input_json=args.input_json)
    geometry = read_output_json(directory/"rearrangement.json")
    inputs = load_input_json(args.input_json)
    scenario, _ = adapt_a_inputs(*inputs[:4])
    write(directory/"inputs/transport_config.json", config)
    write(directory/"geometry_benchmark.json", geometry_benchmark(scenario, config["benchmark"]))
    print("Geometry benchmark saved", flush=True)
    if not geometry["geometry_success"]:
        write(directory/"transport_result.json", evaluate_transport(geometry, config))
        print(f"Geometry failed; transport skipped: {directory}")
        return
    baseline = evaluate_transport(geometry, config)
    write(directory/"transport_baseline.json", baseline)
    scan = scan_transport(geometry, config)
    write(directory/"transport_scan.json", scan)
    print(f"Duration scan saved: {scan['status']}", flush=True)
    if scan["selected_move_duration_s"] is not None:
        chosen = copy.deepcopy(config)
        chosen["schedule"]["move_duration_s"] = scan["selected_move_duration_s"]
        result = evaluate_transport(geometry, chosen)
        result["selection_status"] = scan["status"]
        result["numerical_convergence"] = convergence_check(geometry, chosen, result)
        independent = copy.deepcopy(chosen)
        independent["precision"].update(config["independent_validation"])
        if independent["precision"]["seed"] == chosen["precision"]["seed"]:
            raise ValueError("独立验证必须使用不同随机种子")
        held_out = evaluate_transport(geometry, independent)
        held_out["model_constraints_satisfied"] = meets_constraints(held_out, scan["constraints"])
        write(directory/"transport_validation.json", held_out)
        independent_baseline = copy.deepcopy(config)
        independent_baseline["precision"].update(config["independent_validation"])
        held_out_baseline = evaluate_transport(geometry, independent_baseline)
        write(directory/"transport_validation_baseline.json", held_out_baseline)
        result["independent_validation"] = {"config": independent["precision"], "retention": held_out["retention"],
                                            "metrics": held_out["metrics"], "model_constraints_satisfied": held_out["model_constraints_satisfied"],
                                            "paired_baseline_retention": held_out_baseline["retention"],
                                            "paired_baseline_metrics": held_out_baseline["metrics"]}
    else:
        result = copy.deepcopy(baseline)
        result["selection_status"] = "no_feasible_grid_candidate; baseline retained as failed comparison"
    result["geometry_input"] = geometry
    result["model_constraints_satisfied"] = meets_constraints(result, scan["constraints"])
    result["source_config_sha256"] = hashlib.sha256(args.transport_config.read_bytes()).hexdigest()
    result["execution_environment"] = {"python": platform.python_version(), "numpy": np.__version__}
    validate_transport_result(result)
    write(directory/"transport_result.json", result)
    plot_benchmark(directory)
    print(f"Baseline metrics: {baseline['metrics']}")
    print(f"Scan: {scan['status']}; selected move duration: {scan['selected_move_duration_s']}")
    print(f"Result metrics: {result['metrics']}")
    print(f"Convergence: {result.get('numerical_convergence')}")
    print(f"Output: {directory}")


if __name__ == "__main__":
    main()
