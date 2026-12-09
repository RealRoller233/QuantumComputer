"""从仓库根目录运行：python code/neutral_atom/layers/l3_rearrangement/demo.py"""

import argparse
import csv
import json
from datetime import datetime, timezone
from pathlib import Path
from uuid import uuid4

if __package__:
    from .planner import plan_rearrangement
    from .plot import plot_report
else:
    from planner import plan_rearrangement
    from plot import plot_report

ROOT = Path(__file__).resolve().parents[4]


def _write_csv(path, fields, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def save_report(report, directory):
    directory.mkdir(parents=True, exist_ok=False)
    report_path = directory / "report.json"
    report_path.write_text(json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for key in ["occupancy_initial", "occupancy_final"]:
        rows = [{"atom_id": atom["atom_id"], "site_id": atom["site_id"],
                 "x_um": atom["position_um"][0], "y_um": atom["position_um"][1]} for atom in report[key]]
        _write_csv(directory / f"{key}.csv", ["atom_id", "site_id", "x_um", "y_um"], rows)
    fields = ["move_index", "atom_id", "from_site", "to_site", "start_x_um", "start_y_um", "end_x_um", "end_y_um", "distance_um"]
    rows = [{"move_index": move["move_index"], "atom_id": move["atom_id"],
             "from_site": move["from_site"], "to_site": move["to_site"],
             "start_x_um": move["start_um"][0], "start_y_um": move["start_um"][1],
             "end_x_um": move["end_um"][0], "end_y_um": move["end_um"][1],
             "distance_um": move["distance_um"]} for move in report["moves"]]
    _write_csv(directory / "moves.csv", fields, rows)
    plot_report(report_path, directory / "rearrangement.png")


def main():
    parser = argparse.ArgumentParser(description="D 的二维重排开发样例（非物理性能仿真）")
    parser.add_argument("--config", type=Path, default=ROOT / "configs/machine/rearrangement_demo.json")
    parser.add_argument("--case", default="all", help="all 或配置中的样例名称")
    parser.add_argument("--output-root", type=Path, default=ROOT / "runs")
    args = parser.parse_args()
    config = json.loads(args.config.read_text(encoding="utf-8"))
    if args.case != "all" and args.case not in config["cases"]:
        parser.error(f"未知样例 {args.case}；可选：{', '.join(config['cases'])}")
    cases = config["cases"] if args.case == "all" else {args.case: config["cases"][args.case]}
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "_d_demo_" + uuid4().hex[:8]
    run_directory = args.output_root / run_id
    for case_name, case in cases.items():
        scenario = {key: value for key, value in config.items() if key != "cases"}
        scenario.update(case)
        report = plan_rearrangement(scenario)
        report.update({"case_name": case_name, "run_id": run_id,
                       "input_config": str(args.config.resolve()), "input_scenario": scenario})
        save_report(report, run_directory / "l3_rearrangement" / case_name)
        metrics = report["metrics"]
        state = "SUCCESS (geometry only)" if report["success"] else f"FAILED ({report['failure_reason']})"
        print(f"{case_name}: {state}; targets={metrics['filled_target_count']}/{metrics['target_count']}; "
              f"moves={metrics['move_count']}; distance={metrics['total_distance_um']:.2f} um")
    print(f"Output: {run_directory}")


if __name__ == "__main__":
    main()
