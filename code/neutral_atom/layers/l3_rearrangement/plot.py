"""只读取已落盘的 report.json 出图，不重算搬运计划。"""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def plot_report(report_path, output_path):
    report = json.loads(Path(report_path).read_text(encoding="utf-8"))
    sites = {site["site_id"]: site["position_um"] for site in report["sites"]}
    xs, ys = zip(*sites.values())
    tall = max(ys) - min(ys) > 1.4 * max(max(xs) - min(xs), 1e-9)
    center_x = (max(xs) + min(xs)) / 2
    fig, axes = plt.subplots(1, 2, figsize=(10, 8) if tall else (11, 5), sharex=True, sharey=True)
    for axis, key, title in zip(axes, ["occupancy_initial", "occupancy_final"], ["Before", "After"]):
        positions = list(sites.values())
        axis.scatter(*zip(*positions), s=70, facecolors="none", edgecolors="gray", label="Site")
        target_positions = [sites[target] for target in report["target_sites"]]
        axis.scatter(*zip(*target_positions), s=240, marker="s", facecolors="none",
                     edgecolors="#d68b17", linewidths=2, label="Target")
        atoms = report[key]
        if atoms:
            axis.scatter(*zip(*(atom["position_um"] for atom in atoms)), s=75, color="#1876b8", label="Atom")
        for atom in atoms:
            left = tall and atom["position_um"][0] < center_x
            axis.annotate(atom["atom_id"], atom["position_um"], xytext=(-6 if left else 6, 6),
                          ha="right" if left else "left", textcoords="offset points", fontsize=8)
        axis.set(title=title, xlabel="x (um)", ylabel="y (um)")
        axis.set_aspect("equal", adjustable="box")
        axis.grid(alpha=0.2)
        axis.margins(0.18)
    for move in report["moves"]:
        start, end = move["start_um"], move["end_um"]
        route = [start, *move.get("waypoints_um", []), end]
        for a, b in zip(route, route[1:]):
            axes[0].annotate("", xy=b, xytext=a,
                             arrowprops={"arrowstyle": "->", "color": "#13876b", "lw": 1.8})
        middle = len(route) // 2
        midpoint = [(a + b) / 2 for a, b in zip(route[middle - 1], route[middle])]
        axes[0].annotate(str(move["move_index"] + 1), midpoint, color="#09654e")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, 0.065), ncol=3, fontsize=9)
    result = "GEOMETRY SUCCESS" if report["success"] else f"FAILED: {report['failure_reason']}"
    metrics = report["metrics"]
    fig.suptitle(f"{result}\nTargets {metrics['filled_target_count']}/{metrics['target_count']} | "
                 f"Moves {metrics['move_count']} | Distance {metrics['total_distance_um']:.2f} um", fontsize=12)
    fig.text(0.5, 0.025, "Development fixture | physical validation pending", ha="center", fontsize=9)
    fig.tight_layout(rect=(0, 0.14, 1, 0.88))
    fig.savefig(output_path, dpi=160)
    plt.close(fig)
