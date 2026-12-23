"""Audit both D100 runs, then produce an offline figure and comparison CSV."""
import argparse
import csv
import json
from pathlib import Path
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib import font_manager

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"code"))
from neutral_atom.layers.l3_rearrangement.array_transport import grids, plan
from neutral_atom.layers.l3_rearrangement.hundred_atom_batch import summarize


def check(ok, where):
    if not ok:
        raise ValueError(f"data mismatch at {where}")


def audit(folder, config, summary):
    sc = summary["scenario"]
    res, dest = grids(config, sc)
    k = len(dest)
    with (folder/"trials.csv").open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    check(len(rows) == summary["trials"] == config["trials"], folder)
    with np.load(folder/"layouts.npz") as archive:
        data = dict(archive)
    check(np.array_equal(res, data["reservoir_um"]) and np.array_equal(dest, data["targets_um"]), folder)
    for i, row in enumerate(rows):
        tag = f"{folder} trial {i}"
        for key in ("trial", "stream", "loaded", "filled", "initial_bound", "lost_after_pickup", "retained"):
            row[key] = int(row[key]) if row[key] else None
        for key in ("serial_time_s","distance_um"):
            row[key] = float(row[key]) if row[key] else None
        occ = data["occupied"][i]
        check(row["trial"] == i and row["stream"] == sc["stream"] and row["loaded"] == occ.sum(), tag)
        stage, ids, path = plan(config, res, dest, occ)
        check(data["transport_executed"][i] == (path is not None), tag)
        if path is None:
            check(stage == row["status"] and row["filled"] == 0 and row["retained"] is None, tag)
            continue
        check(len(np.unique(ids)) == row["filled"] == k and np.all(occ[ids]), tag)
        check(np.array_equal(data["source_index"][i], ids), tag)
        check(np.isclose(row["distance_um"], np.linalg.norm(np.diff(path,axis=1),axis=2).sum()), tag)
        initial, kept = data["initially_bound"][i], data["retained"][i]
        check(not np.any(kept & ~initial), tag)
        check(row["initial_bound"] == initial.sum() and row["retained"] == kept.sum(), tag)
        check(row["lost_after_pickup"] == initial.sum()-kept.sum(), tag)
        check(row["status"] == ("initially_unbound" if not initial.all() else
                                "transport_loss" if not kept.all() else "all_retained"), tag)
    for key, val in summarize(rows,k).items():
        check(summary[key] == val, f"{folder} {key}")
    return data


def main(root):
    rows, values, previous = [], [], {}
    for us in (205, 500):
        run = root/f"{us}us"
        report = json.loads((run/"report.json").read_text(encoding="utf-8"))
        check(np.isclose(report["config"]["move_duration_s"],us*1e-6), run)
        for s in report["scenarios"]:
            sc = s["scenario"]
            folder = run/sc["name"]
            check(s == json.loads((folder/"summary.json").read_text(encoding="utf-8")), folder)
            d = audit(folder,report["config"],s)
            if us == 205:
                previous[sc["name"]] = d
            else:
                for key in ("occupied","source_index","initially_bound","transport_executed","targets_um","reservoir_um"):
                    check(np.array_equal(previous[sc["name"]][key],d[key]), key)
            counts = d["retained"][d["transport_executed"]].sum(axis=1)
            values.append(counts)
            rows.append(dict(move_us=us, sites=sc["sites"], p=sc["probability"], trials=s["trials"],
                             **s["terminal_counts"], filled=len(counts),
                             any_pickup_loss=s["any_loss_after_pickup_given_filled"]["successes"],
                             avg_retained=counts.mean(), mean_path_um=s["distance_um"]["mean"]/s["target_sites"],
                             full_rate=s["kept_all_overall"]["rate"]))
    with (root/"comparison.csv").open("w",newline="",encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)
    fine = root/"500us_160"
    if (fine/"report.json").exists():
        refined = json.loads((fine/"report.json").read_text(encoding="utf-8"))
        check(report["config"] == refined["config"], "refinement config")
        changes = []
        for s in refined["scenarios"]:
            name = s["scenario"]["name"]
            new = audit(fine/name,refined["config"],s)
            with np.load(root/"500us"/name/"layouts.npz") as old:
                for key in ("occupied", "source_index", "initially_bound", "transport_executed"):
                    check(np.array_equal(old[key], new[key]), key)
                valid = new["transport_executed"]
                old_count = old["retained"].sum(axis=1)
                new_count = new["retained"].sum(axis=1)
                changes.append(dict(name=name, old_mean=float(old_count[valid].mean()),
                                    new_mean=float(new_count[valid].mean()),
                                    changed_atoms=int((old["retained"] != new["retained"]).sum()),
                                    old_full=np.flatnonzero(old["retained"].all(axis=1)).tolist(),
                                    new_full=np.flatnonzero(new["retained"].all(axis=1)).tolist()))
        (root/"precision.json").write_text(json.dumps(changes,indent=2)+"\n",encoding="utf-8")
    cn = any(font.name == "Microsoft YaHei" for font in font_manager.fontManager.ttflist)
    if cn:
        plt.rcParams["font.family"] = "Microsoft YaHei"
    def tr(ch, en):
        return ch if cn else en
    fig, ax = plt.subplots(1,2,figsize=(12,5))
    fig.subplots_adjust(left=.08,right=.975,top=.72,bottom=.22,wspace=.42)
    fig.suptitle(tr("百原子重排后，搬运时长如何影响留存？","100-site arrays | retention by transfer duration"),
                 x=.045, ha="left", fontsize=19, weight="bold", y=.96)
    fig.text(.047,.83,tr("每种装载假设各 1,000 批，同一布局配对比较。颜色表示每颗原子的搬运时长。",
                          "1,000 paired layouts per loading assumption. Duration per atom."),color="#495871",fontsize=11)
    colors = ("#41668d","#008477")
    for j, title in enumerate((tr("平均留存数 / 颗","Mean atoms retained"),tr("100 颗全部留存 / 批","All 100 retained (trials)"))):
        a = ax[j]
        a.set_title(title,loc="left",fontsize=13,pad=12,weight="bold")
        a.set_yticks([1,0],["50%","6.728%"])
        a.set_xlim(0,110 if j==0 else 40)
        a.set_ylim(-.45,1.45)
        a.spines[:].set_visible(False)
        a.grid(axis="x",color="#dae1e8")
        a.set_axisbelow(True)
        a.tick_params(length=0,pad=7)
        for slot, us in enumerate((205,500)):
            for i in range(2):
                data = values[slot*2+i]
                y = 1-i+.17-slot*.34
                v = data.mean() if j==0 else int((data==100).sum())
                a.barh(y,v,height=.26,color=colors[slot],label=f"{us} μs" if i==0 else None)
                a.text(v+(1.2 if j==0 else .55),y,f"{v:.2f}" if j==0 else str(v),va="center",fontsize=11)
    ax[1].legend(loc="lower right",frameon=False,fontsize=10)
    fig.text(.047,.045,tr("左图仅计排满的 990 / 994 批，右图各 1,000 批。每周期 80 步，稀有成功对步长敏感。二维模型，未标定。",
                           "Left: filled layouts only (990 / 994). Right: all 1,000 per group. Uncalibrated 2D model."),fontsize=10,color="#495871")
    fig.savefig(root/"comparison.png",dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("root",type=Path)
    main(args.parse_args().root)
