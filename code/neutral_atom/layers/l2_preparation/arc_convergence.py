"""θ=90° ARC 基组/本征矢收敛扫描与局部 C6 拟合复核。"""
import argparse
import csv
import json
import shutil
import time
import traceback
from pathlib import Path

import numpy as np

from . import common, rydberg

ROOT = Path(__file__).resolve().parents[4]
R_GRID_UM = [3.5, 3.6, 4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0, 7.5, 8.0]
LOCAL_FIT_MIN_UM = [3.5, 4.0, 4.5, 5.0, 5.5, 6.0]
DIRECT_R_UM = [3.6, 4.5, 6.0]
OMEGA_HZ = 4.51e6
CONVERGENCE_TOLERANCE = 0.10
CONFIGS = [
    {"label": "baseline_n200", "n_range": 3, "l_range": 3, "energy_delta_Hz": 25e9, "n_eigenvectors": 200},
    {"label": "baseline_n400", "n_range": 3, "l_range": 3, "energy_delta_Hz": 25e9, "n_eigenvectors": 400},
    {"label": "n_range4", "n_range": 4, "l_range": 3, "energy_delta_Hz": 25e9, "n_eigenvectors": 400},
    {"label": "l_range4", "n_range": 3, "l_range": 4, "energy_delta_Hz": 25e9, "n_eigenvectors": 400},
    {"label": "energy35", "n_range": 3, "l_range": 3, "energy_delta_Hz": 35e9, "n_eigenvectors": 400},
]


def direct_observables(rows):
    ordered = sorted(rows, key=lambda row: row["R_um"])
    r = np.array([row["R_um"] for row in ordered])
    detuning = np.array([row["detuning_GHz"] for row in ordered])
    weight = np.array([row["pair_state_weight"] for row in ordered])
    return [
        {
            "R_um": target,
            "detuning_GHz": float(np.interp(target, r, detuning)),
            "v_over_omega": float(np.interp(target, r, detuning) * 1e9 / OMEGA_HZ),
            "pair_state_weight": float(np.interp(target, r, weight)),
        }
        for target in DIRECT_R_UM
    ]


def local_fits(rows):
    r = np.array([row["R_um"] for row in rows])
    detuning = np.array([row["detuning_GHz"] for row in rows])
    weight = np.array([row["pair_state_weight"] for row in rows])
    results = []
    for minimum in LOCAL_FIT_MIN_UM:
        selected = r >= minimum - 1e-12
        fit, _ = rydberg.fit_c6_curve(r[selected], detuning[selected])
        fit["fit_min_um"] = minimum
        fit["fit_max_um"] = 8.0
        fit["min_pair_state_weight"] = float(np.min(weight[selected]))
        results.append(fit)
    return results


def flatten_summary(record):
    rows = []
    base = {
        "label": record["label"],
        "n_range": record["config"]["n_range"],
        "l_range": record["config"]["l_range"],
        "energy_delta_GHz": record["config"]["energy_delta_Hz"] / 1e9,
        "n_eigenvectors": record["config"]["n_eigenvectors_actual"],
        "basis_dimension": record["config"]["basis_dimension"],
        "elapsed_s": record["elapsed_s"],
    }
    for item in record["direct"]:
        for metric in ("detuning_GHz", "v_over_omega", "pair_state_weight"):
            rows.append({**base, "metric": metric, "R_or_fit_min_um": item["R_um"], "value": item[metric]})
    for fit in record["local_fits"]:
        for metric in ("c6_GHz_um6", "offset_GHz", "rms_residual_GHz", "max_abs_residual_GHz", "min_pair_state_weight"):
            rows.append({**base, "metric": metric, "R_or_fit_min_um": fit["fit_min_um"], "value": fit[metric]})
    return rows


def add_convergence_comparison(records):
    complete = {record["label"]: record for record in records if record["status"] == "computed"}
    reference = complete.get("baseline_n400")
    if reference is None:
        return {"status": "missing_baseline", "tolerance": CONVERGENCE_TOLERANCE, "variants": []}
    reference_c6 = next(fit["c6_GHz_um6"] for fit in reference["local_fits"] if fit["fit_min_um"] == 6.0)
    reference_direct = {item["R_um"]: item["detuning_GHz"] for item in reference["direct"]}
    variants = []
    for label in ("baseline_n200", "n_range4", "l_range4", "energy35"):
        record = complete.get(label)
        if record is None:
            variants.append({"label": label, "status": "missing_or_failed", "pass": False})
            continue
        c6 = next(fit["c6_GHz_um6"] for fit in record["local_fits"] if fit["fit_min_um"] == 6.0)
        direct_change = {
            str(r): abs(next(item["detuning_GHz"] for item in record["direct"] if item["R_um"] == r) - reference_direct[r]) / abs(reference_direct[r])
            for r in DIRECT_R_UM
        }
        c6_change = abs(c6 - reference_c6) / abs(reference_c6)
        max_change = max([c6_change] + list(direct_change.values()))
        variants.append({
            "label": label,
            "status": "computed",
            "c6_6_to_8_um": c6,
            "c6_relative_change": c6_change,
            "direct_detuning_relative_change": direct_change,
            "max_relative_change": max_change,
            "pass": max_change < CONVERGENCE_TOLERANCE,
        })
    return {
        "status": "converged_within_10pct" if all(v["pass"] for v in variants) else "not_converged_or_incomplete",
        "tolerance": CONVERGENCE_TOLERANCE,
        "reference": "baseline_n400",
        "variants": variants,
    }


def save_plots(out, payload):
    common.use_headless_backend()
    import matplotlib.pyplot as plt

    records = [record for record in payload["records"] if record["status"] == "computed"]
    fig, ax = plt.subplots(figsize=(7.4, 4.5))
    for record in records:
        fits = record["local_fits"]
        ax.plot([fit["fit_min_um"] for fit in fits], [fit["c6_GHz_um6"] for fit in fits],
                "o-", ms=4, lw=1.3, label=record["label"])
    ax.set(xlabel="局部拟合最小距离 (μm；上限固定 8 μm)", ylabel="拟合 C$_6$/h (GHz·μm$^6$)",
           title="θ=90° 局部拟合区间敏感性")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)
    common.savefig(fig, out / "arc_local_fit_ranges.png")
    plt.close(fig)

    variants = [v for v in payload["convergence"]["variants"] if v["status"] == "computed"]
    if variants:
        labels = [v["label"] for v in variants]
        x = np.arange(len(labels))
        fig, ax = plt.subplots(figsize=(9.2, 4.5))
        metrics = [("C$_6$（6–8 μm）", lambda v: v["c6_relative_change"], "o")] + [
            ("直接失谐 %.1f μm" % r, lambda v, r=r: v["direct_detuning_relative_change"][str(r)], marker)
            for r, marker in zip(DIRECT_R_UM, ("s", "^", "D"))
        ]
        for label, getter, marker in metrics:
            values = np.array([100 * getter(v) for v in variants])
            nonzero = values > 0
            ax.semilogy(x[nonzero], values[nonzero], marker, ms=7, ls="None", label=label)
            for xpos in x[~nonzero]:
                ax.text(xpos, 1.2e-8, "0", ha="center", va="bottom", fontsize=8)
        ax.axhline(100 * CONVERGENCE_TOLERANCE, color="tab:red", ls="--", label="10% 参考线")
        ax.set_ylim(1e-8, 30)
        ax.set_xticks(x, labels)
        ax.set(xlabel="相对 baseline_n400 的单参数变化", ylabel="相对变化 (%)，对数坐标",
               title="ARC 基组与本征矢收敛对照")
        ax.grid(alpha=0.3, which="both")
        ax.legend(fontsize=8)
        common.savefig(fig, out / "arc_basis_convergence.png")
        plt.close(fig)


def build_assessment(payload):
    records = {record["label"]: record for record in payload["records"] if record["status"] == "computed"}
    reference = records["baseline_n400"]
    fit = next(item for item in reference["local_fits"] if item["fit_min_um"] == 6.0)
    local_c6 = [item["c6_GHz_um6"] for item in reference["local_fits"]]
    converged = payload["convergence"]["status"] == "converged_within_10pct"
    return {
        "schema": "neutral_atom/arc-assessment-v1",
        "source_run": payload["run_id"],
        "theta": payload["theta"],
        "c6_candidate_GHz_um6": fit["c6_GHz_um6"],
        "c6_fit_range_um": [6.0, 8.0],
        "c6_fit": fit,
        "c6_status": "numerically_converged_within_10pct" if converged else "candidate_not_converged",
        "basis_convergence": payload["convergence"],
        "direct_blockade": reference["direct"],
        "local_fit_relative_spread": (max(local_c6) - min(local_c6)) / fit["c6_GHz_um6"],
        "preferred_gate_input": "direct ARC level detuning at the actual atom coordinates",
        "deprecated_default": "2–8 μm full-range C6 fit",
        "warnings": [
            "配对态权重是本征矢组成，不是原子损失率、门保真度或实验成功概率。",
            "局部 C6 是有效拟合参数；门位判断优先使用实际坐标的 ARC 直接失谐。",
            "V/Omega 是相互作用与驱动之比，不等于 CZ 门保真度。",
        ],
        "validation": "physical_validation_pending",
    }


def finalize_convergence(out, export_dir):
    payload = json.loads((out / "arc_convergence.json").read_text(encoding="utf-8"))
    save_plots(out, payload)
    assessment = build_assessment(payload)
    (out / "arc_assessment.json").write_text(json.dumps(assessment, indent=2, ensure_ascii=False), encoding="utf-8")
    export_dir.mkdir(parents=True, exist_ok=True)
    names = ["arc_convergence.json", "arc_convergence.csv", "arc_local_fit_ranges.png",
             "arc_basis_convergence.png", "arc_assessment.json"]
    for record in payload["records"]:
        if record["status"] == "computed":
            names.extend(["arc_convergence_%s_fit.csv" % record["label"],
                          "arc_convergence_%s.json" % record["label"]])
    for name in names:
        shutil.copy2(out / name, export_dir / name)
    return assessment


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--run-id", default="week1-a-arc-convergence-" + time.strftime("%Y%m%dT%H%M%S"))
    parser.add_argument("--finalize-from", type=Path)
    args = parser.parse_args()
    if args.finalize_from:
        assessment = finalize_convergence(args.finalize_from,
                                          ROOT / "results" / "week1" / "l2_preparation")
        print("wrote assessment with status " + assessment["c6_status"], flush=True)
        return
    start = time.time()
    out = ROOT / "runs" / args.run_id / "l2_preparation"
    out.mkdir(parents=True, exist_ok=False)
    payload = {
        "schema": "neutral_atom/arc-convergence-v1",
        "run_id": args.run_id,
        "theta": np.pi / 2,
        "r_grid_um": R_GRID_UM,
        "local_fit_min_um": LOCAL_FIT_MIN_UM,
        "direct_R_um": DIRECT_R_UM,
        "omega_Hz": OMEGA_HZ,
        "records": [],
        "convergence": {"status": "running", "variants": []},
        "validation": "physical_validation_pending",
    }

    def checkpoint():
        (out / "arc_convergence.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")

    checkpoint()
    for config in CONFIGS:
        label = config["label"]
        print("start " + label, flush=True)
        started = time.time()
        try:
            c6, full_config, diagnostics = rydberg.c6_from_arc_with_diagnostics(
                theta=np.pi / 2, n_range=config["n_range"], l_range=config["l_range"],
                energy_delta_Hz=config["energy_delta_Hz"], r_min_um=3.5, r_max_um=8.0,
                n_eigenvectors=config["n_eigenvectors"],
                export_base=out / ("arc_convergence_" + label), r_grid_um=R_GRID_UM)
            record = {
                "label": label,
                "status": "computed",
                "c6_arc_3p5_to_8_GHz_um6": c6,
                "config": full_config,
                "fit_all_3p5_to_8": diagnostics["fit"],
                "direct": direct_observables(diagnostics["rows"]),
                "local_fits": local_fits(diagnostics["rows"]),
                "elapsed_s": time.time() - started,
            }
            fit_path = out / ("arc_convergence_%s_fit.csv" % label)
            with open(fit_path, "w", newline="", encoding="utf-8") as f:
                writer = csv.DictWriter(f, fieldnames=list(diagnostics["rows"][0]))
                writer.writeheader()
                writer.writerows(diagnostics["rows"])
            (out / ("arc_convergence_%s.json" % label)).write_text(json.dumps(record, indent=2, ensure_ascii=False), encoding="utf-8")
            print("%s done %.1f s; C6(6-8)=%.6f; direct V/Omega(3.6)=%.3f"
                  % (label, record["elapsed_s"],
                     next(fit["c6_GHz_um6"] for fit in record["local_fits"] if fit["fit_min_um"] == 6.0),
                     next(item["v_over_omega"] for item in record["direct"] if item["R_um"] == 3.6)), flush=True)
        except Exception as error:
            record = {"label": label, "status": "failed", "elapsed_s": time.time() - started,
                      "error": str(error), "traceback": traceback.format_exc()}
            print(label + " FAILED: " + str(error), flush=True)
        payload["records"].append(record)
        checkpoint()

    payload["convergence"] = add_convergence_comparison(payload["records"])
    payload["elapsed_s"] = time.time() - start
    checkpoint()
    table = [row for record in payload["records"] if record["status"] == "computed" for row in flatten_summary(record)]
    with open(out / "arc_convergence.csv", "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(table[0]))
        writer.writeheader()
        writer.writerows(table)
    assessment = finalize_convergence(out, ROOT / "results" / "week1" / "l2_preparation")
    print("convergence status: " + payload["convergence"]["status"], flush=True)
    print("assessment status: " + assessment["c6_status"], flush=True)
    print("wrote " + str(out), flush=True)


if __name__ == "__main__":
    main()
