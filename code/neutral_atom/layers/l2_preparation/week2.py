"""A/L2 第二周：批量装载统计、离散设计筛选与下游公开契约。"""
import argparse
import copy
import csv
import hashlib
import json
import math
import shutil
import time
import tracemalloc
from pathlib import Path

import numpy as np

from neutral_atom.io import check

from . import common, levels, loading, optimization, rydberg, statistics, week1, week2_plots

ROOT = Path(__file__).resolve().parents[4]
CONFIG_PATHS = {
    "machine": ROOT / "configs" / "machine" / "l2_preparation.json",
    "models": ROOT / "configs" / "knobs" / "l2_preparation_models.json",
    "statistics": ROOT / "configs" / "knobs" / "l2_preparation_week2_statistics.json",
    "optimization": ROOT / "configs" / "knobs" / "l2_preparation_week2_optimization.json",
    "runtime": ROOT / "configs" / "knobs" / "l2_preparation_week2_runtime.json",
}
WEEK1_PREPARATION = ROOT / "results" / "week1" / "l2_preparation" / "preparation.json"


def write_json(path, payload):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8", newline="\n")


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def trials_digest(trials):
    digest = hashlib.sha256()
    for trial in trials:
        public = statistics.public_trial_row(trial)
        digest.update(json.dumps(public, sort_keys=True, separators=(",", ":")).encode("utf-8"))
        digest.update(np.asarray(trial["occupied"], dtype=np.uint8).tobytes())
    return digest.hexdigest()


def write_trial_table(out, reservoir, trials, write_occupancy):
    rows = []
    atom_ids = set()
    occupied_sites = demo_sites = checked_sites = 0
    missing_ids = 0
    counts_match = True
    for trial in trials:
        row = statistics.public_trial_row(trial)
        records = statistics.records_for_trial(reservoir, trial)
        ids = [record["atom_id"] for record in records if record["occupied"]]
        checked_sites += len(records)
        demo_sites += sum(record["demo_input"] != 0 for record in records)
        occupied_sites += len(ids)
        missing_ids += sum(not atom_id for atom_id in ids)
        atom_ids.update(ids)
        counts_match &= len(records) == trial["n_sites"] and len(ids) == trial["n_atoms"]
        if write_occupancy:
            path = out / "trials" / f"p{trial['p_index']:02d}" / f"{trial['trial_id']}.csv"
            path.parent.mkdir(parents=True, exist_ok=True)
            loading.write_occupancy_csv(records, path)
            row["occupancy_file"] = path.relative_to(out).as_posix()
            row["occupancy_sha256"] = sha256(path)
        rows.append(row)
    week1.write_csv(out / "loading_trials.csv", rows)
    return {
        "formal_trials_not_demo": {"pass": demo_sites == 0, "checked_trials": len(rows),
                                   "checked_sites": checked_sites, "flagged_sites": demo_sites},
        "occupancy_counts_match_trials": {"pass": counts_match, "checked_trials": len(rows)},
        "occupied_atom_ids_unique": {"pass": not missing_ids and len(atom_ids) == occupied_sites,
                                     "occupied_sites": occupied_sites, "unique_ids": len(atom_ids),
                                     "missing_ids": missing_ids},
    }


def selected_machine(machine, optimization_result):
    selected = copy.deepcopy(machine)
    selected["description"] = "A/L2 第二周离散筛选后的公开机器描述；仍非实验标定。"
    selected["tweezer"]["depth_mK"] = optimization_result["selected"]["tweezer_depth_mK"]
    gate = next(zone for zone in selected["zones"] if zone["name"] == "gate")
    gate["spacing_um"] = optimization_result["selected"]["gate_spacing_um"]
    selected["week2_selection"] = {
        "method": optimization_result["method"],
        "validation": "physical_validation_pending",
        "scope": "declared discrete candidates only",
    }
    return selected


def trial_preparation(base, zone, trial, records, machine, optimization_result):
    preparation = copy.deepcopy(base)
    preparation["schema"] = "neutral_atom/preparation-v2"
    preparation["week"] = 2
    preparation["validation"] = "physical_validation_pending"
    occupancy = loading.occupancy_stats(records, "gate", trial["target_needed_atoms"])
    preparation["loading"] = {
        **occupancy,
        "trial_id": trial["trial_id"],
        "seed": trial["seed"],
        "p_load": trial["p_load"],
        "demo_input": 0,
        "initial_zone": zone.name,
        "gate_zone_filled_by": "L3_rearrangement",
    }
    preparation["tweezer"] = {
        **next(row for row in optimization_result["tweezer_candidates"]
               if row["depth_mK"] == optimization_result["selected"]["tweezer_depth_mK"]),
        "status": "离散筛选候选；双线模型，未完成多能级极化率验证",
    }
    preparation["optimization"] = {
        "method": optimization_result["method"],
        "selected": optimization_result["selected"],
        "scope": "declared candidates and engineering constraints only",
    }
    preparation["missing_sources"] = sorted(set(preparation.get("missing_sources", [])) | {
        "transport_dynamics_and_loss",
        "experimental_machine_calibration",
    })
    return preparation


def write_d_input(parent, label, zone, trial, machine, base_preparation, optimization_result, run_id):
    directory = parent / label
    directory.mkdir(parents=True, exist_ok=False)
    records = statistics.records_for_trial(zone, trial)
    loading.write_occupancy_csv(records, directory / "occupancy_initial.csv")
    write_json(directory / "machine.json", machine)
    preparation = trial_preparation(base_preparation, zone, trial, records, machine, optimization_result)
    write_json(directory / "preparation.json", preparation)
    e_input = {
        "source": f"A/L2 {run_id}/{trial['trial_id']} occupancy_initial.csv; physical_validation_pending",
        "atoms": [{"atom_id": record["atom_id"],
                   "xyz_m": [record[key] * 1e-6 for key in ("x_um", "y_um", "z_um")]}
                  for record in records if record["occupied"]],
    }
    check("preparation", e_input)
    write_json(directory / "e_preparation.json", e_input)
    report = {
        "schema": "neutral_atom/layer-report-v1",
        "layer": "L2",
        "week": 2,
        "run_id": run_id,
        "trial_id": trial["trial_id"],
        "status": "passed_with_warnings",
        "validation": "physical_validation_pending",
        "checks": {
            "occupancy_count_consistent": {
                "pass": preparation["loading"]["n_atoms"] == trial["n_atoms"],
                "n_atoms": trial["n_atoms"],
            },
            "resource_semantics_correct": {
                "pass": preparation["loading"]["resource_sufficient"] == trial["resource_sufficient"],
                "resource_sufficient": trial["resource_sufficient"],
            },
        },
        "key_results": {
            "p_load": trial["p_load"],
            "n_atoms": trial["n_atoms"],
            "resource_sufficient": trial["resource_sufficient"],
        },
        "limitations": preparation["missing_sources"],
        "warnings": [{"code": "model_only", "message": "正式统计仍为模型输出，不是实验测量。"}],
    }
    write_json(directory / "report.json", report)
    names = ["occupancy_initial.csv", "machine.json", "preparation.json", "report.json", "e_preparation.json"]
    manifest = {
        "schema": "neutral_atom/a-week2-d-input-v1",
        "source_run": run_id,
        "trial_id": trial["trial_id"],
        "demo_input": 0,
        "files": {name: {"sha256": sha256(directory / name)} for name in names},
    }
    write_json(directory / "manifest.json", manifest)
    return directory


def import_d_summary(out, source, digest):
    summary = json.loads(source.read_text(encoding="utf-8"))
    if summary.get("schema") != "neutral_atom/d-week2-rearrangement-summary-v1":
        raise ValueError("D 批量结果 Schema 不匹配")
    if summary.get("a_trial_digest") != digest:
        raise ValueError("D 结果对应的 A 批量试验哈希不匹配")
    if not summary.get("points"):
        raise ValueError("D 批量结果没有逐工作点统计")
    write_json(out / "d_rearrangement_summary.json", summary)
    for artifact in summary.get("artifacts", []):
        relative = Path(artifact)
        if relative.is_absolute() or ".." in relative.parts:
            raise ValueError("D 产物索引只允许相对路径")
        source_path = source.parent / relative
        destination = out / "d_artifacts" / relative
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source_path, destination)
    return summary


def export_results(out, export_dir, parameter_path=None):
    if export_dir.exists():
        raise FileExistsError("选定结果目录已存在；请使用新目录，避免旧产物残留")
    export_dir.mkdir(parents=True)
    selected_names = [
        "batch_manifest.json", "config_used.json", "run.json", "preparation.json", "report.json",
        "machine_week2.json", "optimization.json", "parameters.csv", "loading_trials.csv",
        "loading_scan.csv", "loading_distribution.csv", "representative_cases.json", "temperature_depth_screening.csv",
        "d_rearrangement_summary.json", "loading_distribution.png", "loading_success_scan.png",
        "parameter_optimization.png", "temperature_depth_screening.png",
    ]
    for name in selected_names:
        source = out / name
        if source.exists():
            shutil.copy2(source, export_dir / name)
    for directory in ("representative_inputs", "d_artifacts"):
        if (out / directory).exists():
            shutil.copytree(out / directory, export_dir / directory)
    if parameter_path is not None:
        parameter_path.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(out / "parameters.csv", parameter_path)
    files = []
    for source in sorted(export_dir.rglob("*")):
        if source.is_file():
            files.append({
                "file": source.relative_to(export_dir).as_posix(),
                "sha256": sha256(source),
            })
    manifest = {
        "schema": "neutral_atom/selected-results-v1",
        "source_run": out.parent.parent.name + "/" + out.parent.name,
        "validation": "physical_validation_pending",
        "files": files,
        "parameter_table": parameter_path.relative_to(ROOT).as_posix() if parameter_path is not None else None,
    }
    write_json(export_dir / "manifest.json", manifest)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--run-id", default="week2-a-preparation-" + time.strftime("%Y%m%dT%H%M%S"))
    parser.add_argument("--smoke", action="store_true", help="使用 smoke 样本且不导出正式结果")
    parser.add_argument("--n-trials", type=int, help="诊断用样本量；不等于正式 1000 次/点")
    parser.add_argument("--no-occupancy", action="store_true", help="诊断时不写全部逐试验 CSV")
    parser.add_argument("--no-export", action="store_true")
    parser.add_argument("--export-dir", type=Path)
    parser.add_argument("--d-summary", type=Path, help="已完成且带 A 试验哈希的 D 批量结果")
    args = parser.parse_args()

    t0 = time.time()
    tracemalloc.start()
    common.use_headless_backend()
    configs = {name: common.load_config(path) for name, path in CONFIG_PATHS.items()}
    machine = configs["machine"]
    models = configs["models"]
    stat_config = configs["statistics"]
    runtime = configs["runtime"]
    n_trials = args.n_trials if args.n_trials is not None else (
        stat_config["smoke_trials"] if args.smoke else stat_config["n_trials"])
    formal = (not args.smoke and args.n_trials is None and not args.no_occupancy
              and runtime["write_all_occupancy"] and n_trials == stat_config["n_trials"])
    out = common.begin_run(
        ROOT / runtime["run_root"] / args.run_id / "l2_preparation",
        ROOT, CONFIG_PATHS, stat_config["base_seed"], configs,
        {"week": 2, "owner": "A", "layer": "L2", "run_id": args.run_id,
         "threads": runtime["threads"], "validation": "physical_validation_pending",
         "accepted_inputs": "公共机器几何与第一周 ARC 评估；未消费 L1 场表",
         "n_trials_per_point": n_trials, "formal_statistics": formal})

    reservoir = week1.zone_from_config(next(zone for zone in machine["zones"] if zone["name"] == "reservoir"))
    trials = statistics.generate_trials(
        reservoir, stat_config["p_load_values"], n_trials, stat_config["base_seed"],
        stat_config["target_needed_atoms"])
    digest = trials_digest(trials)
    repeated = statistics.generate_trials(
        reservoir, stat_config["p_load_values"], n_trials, stat_config["base_seed"],
        stat_config["target_needed_atoms"])
    reproducible = digest == trials_digest(repeated)
    del repeated
    summaries = statistics.summarize_trials(trials, stat_config["confidence_level"])
    baseline = next(row for row in summaries if row["p_load"] == stat_config["baseline_p_load"])
    distribution = statistics.count_distribution(trials, stat_config["baseline_p_load"])

    occupancy_checks = write_trial_table(out, reservoir, trials, runtime["write_all_occupancy"] and not args.no_occupancy)
    week1.write_csv(out / "loading_scan.csv", summaries)
    week1.write_csv(out / "loading_distribution.csv", distribution)

    assessment = json.loads((ROOT / machine["rydberg"]["arc_assessment"]).read_text(encoding="utf-8"))
    optimization_result = optimization.build_optimization(machine, assessment, configs["optimization"])
    write_json(out / "optimization.json", optimization_result)
    machine_week2 = selected_machine(machine, optimization_result)
    write_json(out / "machine_week2.json", machine_week2)
    week1.write_csv(out / "temperature_depth_screening.csv", optimization_result["temperature_depth_grid"])

    base_preparation = json.loads(WEEK1_PREPARATION.read_text(encoding="utf-8"))
    representatives = {}
    conditions = {
        "baseline_sufficient": lambda row: row["p_load"] == 0.5 and row["resource_sufficient"],
        "baseline_exactly_four": lambda row: row["p_load"] == 0.5 and row["n_atoms"] == 4,
        "baseline_insufficient": lambda row: row["p_load"] == 0.5 and not row["resource_sufficient"],
        "lowest_p_insufficient": lambda row: row["p_load"] == 0.3 and not row["resource_sufficient"],
        "highest_p_assumed": lambda row: row["p_load"] == 0.8,
    }
    for label, condition in conditions.items():
        trial = next((row for row in trials if condition(row)), None)
        if trial is not None:
            directory = write_d_input(out / "representative_inputs", label, reservoir, trial,
                                      machine_week2, base_preparation, optimization_result, args.run_id)
            representatives[label] = {
                "trial_id": trial["trial_id"],
                "p_load": trial["p_load"],
                "n_atoms": trial["n_atoms"],
                "resource_sufficient": trial["resource_sufficient"],
                "input_dir": directory.relative_to(out).as_posix(),
            }
    write_json(out / "representative_cases.json", representatives)

    preparation = {
        "schema": "neutral_atom/preparation-v2",
        "layer": "L2",
        "week": 2,
        "validation": "physical_validation_pending",
        "atom": copy.deepcopy(base_preparation["atom"]),
        "cooling": copy.deepcopy(base_preparation["cooling"]),
        "tweezer": copy.deepcopy(base_preparation["tweezer"]),
        "rydberg": copy.deepcopy(base_preparation["rydberg"]),
        "loading": {
            "baseline": baseline,
            "n_trials_total": len(trials),
            "n_trials_per_point": n_trials,
            "p_load_values": stat_config["p_load_values"],
            "demo_input": 0,
            "trial_digest": digest,
            "trial_table": "loading_trials.csv",
            "occupancy_root": "trials/",
            "representative_cases": representatives,
            "p_load_optimization": "not_optimized_exogenous_assumption",
        },
        "optimization": {
            "selected": optimization_result["selected"],
            "method": optimization_result["method"],
            "not_optimized": optimization_result["not_optimized"],
        },
        "accepted_inputs": {
            "machine_geometry": CONFIG_PATHS["machine"].relative_to(ROOT).as_posix(),
            "arc_assessment": machine["rydberg"]["arc_assessment"],
            "L1_field_table": "not_used_in_this_phenomenological_week2_run",
        },
        "missing_sources": [
            "experimental_mot_loading_rate", "experimental_mot_loss_rate",
            "measured_load_probability", "multilevel_tweezer_polarizability",
            "experimental_machine_calibration", "transport_dynamics_and_loss",
        ],
    }
    write_json(out / "preparation.json", preparation)
    batch_manifest = {
        "schema": "neutral_atom/a-week2-batch-v1",
        "run_id": args.run_id,
        "trial_digest": digest,
        "trial_table": "loading_trials.csv",
        "n_trials_total": len(trials),
        "n_trials_per_point": n_trials,
        "p_load_values": stat_config["p_load_values"],
        "demo_input": 0,
        "representative_inputs": representatives,
        "validation": "physical_validation_pending",
    }
    write_json(out / "batch_manifest.json", batch_manifest)

    level_rows = levels.cross_check()
    trap_selected = optimization_result["tweezer_candidates"]
    trap_selected = next(row for row in trap_selected
                         if row["depth_mK"] == optimization_result["selected"]["tweezer_depth_mK"])
    c6_anchor = rydberg.implied_c6_GHz_um6(
        models["rydberg"]["anchor_reference_R_um"],
        models["rydberg"]["anchor_reference_v_over_omega"], machine["rydberg"]["omega_rabi_Hz"])
    week1.write_parameters(out / "parameters.csv", machine_week2, models, level_rows, trap_selected, c6_anchor)
    with open(out / "parameters.csv", "a", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["week2.n_trials_per_point", n_trials, "-", "固定种子序列", "正式统计" if formal else "smoke/diagnostic", "A", "数值设置"])
        writer.writerow(["week2.base_seed", stat_config["base_seed"], "-", "第二周统计配置", "非演示种子42", "A", "数值设置"])
        writer.writerow(["optimization.gate_spacing_um", optimization_result["selected"]["gate_spacing_um"], "um", "已保存 ARC 直接失谐候选", "离散候选内最大直接V/Omega", "A", "离散筛选候选"])
        writer.writerow(["optimization.tweezer_depth_mK", optimization_result["selected"]["tweezer_depth_mK"], "mK", "固定波长和束腰", "kBT/U0<=0.2下最小总功率", "A", "离散筛选候选"])

    d_summary = import_d_summary(out, args.d_summary, digest) if args.d_summary else None
    d_points_valid = d_summary is not None and d_summary["n_trials_total"] == len(trials) and all(
        row["p_index"] == a["p_index"] and row["p_load"] == a["p_load"]
        and row["n_trials"] == a["n_trials"] and row["resource_sufficient_trials"] == a["resource_successes"]
        and 0 <= row["geometry_successes"] == row["conditional_successes"] <= a["resource_successes"]
        and math.isclose(row["rearrangement_success_rate"], row["geometry_successes"] / row["n_trials"])
        for row, a in zip(sorted(d_summary["points"], key=lambda point: point["p_index"]), summaries))
    if d_summary is not None:
        d_points_valid = (d_points_valid and len(d_summary["points"]) == len(summaries)
                          and d_summary["overall"]["geometry_successes"] ==
                          sum(row["geometry_successes"] for row in d_summary["points"]))
    if runtime["save_plots"]:
        week2_plots.make_plots(out)

    trial_ids = [trial["trial_id"] for trial in trials]
    seed_values = [trial["seed"] for trial in trials]
    d_required = formal and not args.no_export
    checks = {
        "trial_stream_reproducible": {"pass": reproducible, "trial_digest": digest},
        "sample_sizes_match_request": {"pass": all(row["n_trials"] == n_trials for row in summaries),
                                       "n_trials_per_point": n_trials, "n_points": len(summaries)},
        "trial_ids_unique": {"pass": len(trial_ids) == len(set(trial_ids)), "count": len(trial_ids)},
        "derived_seeds_unique": {"pass": len(seed_values) == len(set(seed_values)), "count": len(seed_values)},
        **occupancy_checks,
        "wilson_intervals_valid": {"pass": all(0 <= row["resource_wilson_low"] <= row["resource_success_rate"]
                                                <= row["resource_wilson_high"] <= 1 for row in summaries)},
        "theoretical_probability_monotonic": {"pass": all(a["theoretical_resource_probability"]
                                                            <= b["theoretical_resource_probability"]
                                                            for a, b in zip(summaries, summaries[1:]))},
        "representative_cases_complete": {"pass": all(label in representatives for label in
                                                       ("baseline_sufficient", "baseline_insufficient", "highest_p_assumed"))
                                           and (not formal or "baseline_exactly_four" in representatives),
                                          "labels": sorted(representatives)},
        "gate_selection_meets_constraints": {"pass": optimization_result["selected"]["gate_direct_v_over_omega"] >= 20,
                                              "selected_um": optimization_result["selected"]["gate_spacing_um"]},
        "tweezer_selection_meets_constraints": {"pass": trap_selected["feasible"],
                                                 "selected_mK": trap_selected["depth_mK"]},
        "d_batch_digest_matches": {"pass": d_summary is not None or not d_required,
                                    "status": "completed" if d_summary else "pending",
                                    "required_for_export": d_required},
        "d_sample_sizes_and_denominators": {"pass": d_points_valid or (d_summary is None and not d_required),
                                             "status": "completed" if d_points_valid else "pending_or_invalid"},
    }
    warnings = [
        {"code": "physical_validation_pending", "message": "全部统计与筛选均为模型输出，不是实验测量。"},
        {"code": "discrete_optimization_scope", "message": "最优值仅对声明候选和工程约束成立，不是全局物理最优。"},
        {"code": "p_load_not_optimized", "message": "p_load 是外生性能假设；最高扫描点不得冒称已实现机器参数。"},
    ]
    limitations = list(preparation["missing_sources"])
    if d_summary is None:
        warnings.append({"code": "d_batch_pending", "message": "D 批量几何重排尚未接入；当前只有 A 资源充足率。"})
        limitations.append("d_batch_rearrangement")
    passed = all(check["pass"] for check in checks.values())
    report = {
        "schema": "neutral_atom/layer-report-v1",
        "layer": "L2",
        "week": 2,
        "run_id": args.run_id,
        "status": ("passed_with_warnings" if warnings else "passed") if passed else "failed",
        "validation": "physical_validation_pending",
        "checks": checks,
        "key_results": {
            "n_trials_total": len(trials),
            "baseline_resource_success_rate": baseline["resource_success_rate"],
            "baseline_resource_wilson95": [baseline["resource_wilson_low"], baseline["resource_wilson_high"]],
            "baseline_theoretical_resource_probability": baseline["theoretical_resource_probability"],
            "selected_gate_spacing_um": optimization_result["selected"]["gate_spacing_um"],
            "selected_tweezer_depth_mK": optimization_result["selected"]["tweezer_depth_mK"],
            "selected_tweezer_total_power_mW": optimization_result["selected"]["tweezer_total_power_all_sites_mW"],
            "d_baseline_rearrangement_success_rate": next((row["rearrangement_success_rate"] for row in d_summary["points"]
                                                            if row["p_load"] == 0.5), None) if d_summary else None,
            "d_elapsed_s": d_summary.get("runtime", {}).get("elapsed_s") if d_summary else None,
        },
        "peak_traced_memory_MiB": tracemalloc.get_traced_memory()[1] / 2**20,
        "limitations": limitations,
        "warnings": warnings,
    }
    common.finish_run(out, t0, report)
    tracemalloc.stop()
    if not passed:
        raise RuntimeError("第二周验收未通过；结果保留在 %s，未导出选定结果" % out)
    if formal and not args.no_export:
        export_dir = args.export_dir or ROOT / runtime["export_dir"]
        parameter_path = None if args.export_dir else ROOT / runtime["parameter_table"]
        export_results(out, export_dir, parameter_path)
    print("L2 week2 %s: %s" % (report["status"].upper(), out))
    print("baseline resource = %.4f [%.4f, %.4f]; selected gate = %.1f um; depth = %.2f mK" % (
        baseline["resource_success_rate"], baseline["resource_wilson_low"], baseline["resource_wilson_high"],
        optimization_result["selected"]["gate_spacing_um"], optimization_result["selected"]["tweezer_depth_mK"]))


if __name__ == "__main__":
    main()
