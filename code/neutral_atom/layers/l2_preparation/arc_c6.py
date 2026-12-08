"""重算 ARC C6，保存原始能级、权重、独立拟合诊断和拟合图。"""
import argparse
import csv
import json
import platform
import shutil
import sys
import time
from pathlib import Path

from . import common, rydberg

ROOT = Path(__file__).resolve().parents[4]


def write_fit_csv(path, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def save_fit_plot(out, tag):
    common.use_headless_backend()
    import matplotlib.pyplot as plt

    record = json.loads((out / ("arc_fit_%s.json" % tag)).read_text(encoding="utf-8"))
    with open(out / ("arc_fit_%s.csv" % tag), encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    c6 = record["c6_GHz_um6"]
    fit = record["fit"]
    r = [float(row["R_um"]) for row in rows]
    measured = [float(row["detuning_GHz"]) for row in rows]
    fitted = [float(row["fitted_detuning_GHz"]) for row in rows]
    weights = [float(row["pair_state_weight"]) for row in rows]
    residuals = [float(row["residual_GHz"]) for row in rows]
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 3.9))
    axes[0].loglog(r, measured, "o", ms=4, label="ARC 配对态能级")
    axes[0].loglog(r, fitted, "--", lw=1.8, label="独立 $C_6/R^6+A$ 拟合")
    axes[0].set(xlabel="原子间距 R (μm)", ylabel="|失谐| (GHz)", title="%s：C$_6$=%.3f GHz·μm$^6$" % (tag, c6))
    axes[0].legend(fontsize=8)
    axes[0].grid(alpha=0.3, which="both")
    axes[1].plot(r, weights, "o-", lw=1.4)
    axes[1].set(xlabel="原子间距 R (μm)", ylabel="原初配对态权重", title="最小权重 %.6f" % fit["min_pair_state_weight"])
    axes[1].grid(alpha=0.3)
    axes[2].plot(r, residuals, "o-", lw=1.4)
    axes[2].axhline(0.0, color="grey", ls="--", lw=1)
    axes[2].set(xlabel="原子间距 R (μm)", ylabel="拟合残差 (GHz)", title="最大绝对残差 %.3e GHz" % fit["max_abs_residual_GHz"])
    axes[2].grid(alpha=0.3)
    fig.suptitle("ARC 能级跟踪与独立拟合留痕（基组收敛性仍待检查）")
    common.savefig(fig, out / ("arc_fit_%s.png" % tag))
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--run-id", default="week1-a-arc-" + time.strftime("%Y%m%dT%H%M%S"))
    parser.add_argument("--output", type=Path,
                        default=ROOT / "results" / "week1" / "l2_preparation" / "rydberg_c6.json")
    args = parser.parse_args()
    start = time.time()
    common.use_headless_backend()
    out = ROOT / "runs" / args.run_id / "l2_preparation"
    out.mkdir(parents=True, exist_ok=False)
    records = []
    elapsed = {}
    for theta, tag in [(0.0, "theta0"), (1.5707963267948966, "theta90")]:
        angle_start = time.time()
        print("start " + tag, flush=True)
        c6, config, diagnostics = rydberg.c6_from_arc_with_diagnostics(
            theta=theta, export_base=out / ("arc_" + tag))
        elapsed[tag] = time.time() - angle_start
        fit_name = "arc_fit_%s.csv" % tag
        plot_name = "arc_fit_%s.png" % tag
        write_fit_csv(out / fit_name, diagnostics["rows"])
        artifacts = [fit_name, plot_name] + diagnostics["raw_files"]
        record = {"tag": tag, "c6_GHz_um6": c6, "config": config,
                  "fit": diagnostics["fit"], "artifacts": artifacts}
        (out / ("arc_fit_%s.json" % tag)).write_text(json.dumps(record, indent=2, ensure_ascii=False),
                                                       encoding="utf-8")
        save_fit_plot(out, tag)
        records.append(record)
        print("%s C6/h = %.9f GHz um^6 (%.1f s)" % (tag, c6, elapsed[tag]), flush=True)
        print("  offset = %.9e GHz; RMS residual = %.3e GHz; min weight = %.6f"
              % (diagnostics["fit"]["offset_GHz"], diagnostics["fit"]["rms_residual_GHz"],
                 diagnostics["fit"]["min_pair_state_weight"]), flush=True)
    payload = {
        "schema": "neutral_atom/arc-c6-v2",
        "run_id": args.run_id,
        "anchor_implied_c6_GHz_um6": rydberg.implied_c6_GHz_um6(),
        "arc": records,
        "elapsed_s": time.time() - start,
        "per_angle_elapsed_s": elapsed,
        "validation": "physical_validation_pending",
        "basis_convergence": "pending",
    }
    (out / "rydberg_c6.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    run_record = {
        "run_id": args.run_id,
        "started_at_epoch_s": start,
        "finished_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "platform": platform.platform(),
        "python": sys.version.split()[0],
        "arc_version": records[0]["config"]["arc_version"],
        "elapsed_s": time.time() - start,
        "validation": "physical_validation_pending",
    }
    (out / "arc_run.json").write_text(json.dumps(run_record, indent=2, ensure_ascii=False), encoding="utf-8")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    for source in out.iterdir():
        destination = args.output.parent / (args.output.name if source.name == "rydberg_c6.json" else source.name)
        shutil.copy2(source, destination)
    print("wrote " + str(args.output), flush=True)


if __name__ == "__main__":
    main()
