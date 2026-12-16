"""运行：python code/neutral_atom/layers/l3_rearrangement/a_demo.py"""

import argparse
import csv
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import shutil
from uuid import uuid4

if __package__:
    from .a_adapter import FIELDS, INPUT_FILES, adapt_a_inputs, load_a_inputs, make_handoff, occupancy_records
    from .demo import save_report
    from .planner import plan_rearrangement
    from .json_interface import build_output_json, create_input_json, load_input_json, read_output_json
else:
    from a_adapter import FIELDS, INPUT_FILES, adapt_a_inputs, load_a_inputs, make_handoff, occupancy_records
    from demo import save_report
    from planner import plan_rearrangement
    from json_interface import build_output_json, create_input_json, load_input_json, read_output_json

ROOT = Path(__file__).resolve().parents[4]


def plan_input(input_dir, min_separation_um=1.5, max_search_states=10000, input_json=None, *, allow_detours=False, strategy=None):
    if input_json is not None and input_dir is not None:
        raise ValueError("只能选择 JSON 输入或旧目录导入之一")
    if input_json is not None:
        records, machine, preparation, upstream_report, provenance = load_input_json(input_json)
    else:
        records, machine, preparation, upstream_report, provenance = load_a_inputs(input_dir)
    scenario, metadata = adapt_a_inputs(records, machine, preparation, upstream_report, min_separation_um)
    if strategy is None:
        strategy = "greedy_then_detour" if allow_detours else "greedy_then_backtracking"
    report = plan_rearrangement(scenario, strategy=strategy, max_search_states=max_search_states)
    report.update(input_kind="upstream_development_fixture" if metadata["demo_input"] else "upstream_unvalidated_input",
                  demo_input=metadata["demo_input"], upstream=metadata, provenance=provenance, input_scenario=scenario)
    report["assumptions"][0] = "Geometry and occupancy read from A's file contract; physical validation remains pending."
    handoff = make_handoff(report, metadata)
    report["selected_pair"] = handoff["selected_pair"]
    return report, metadata, handoff


def run(input_dir, output_root, min_separation_um=1.5, max_search_states=10000, input_json=None, *, allow_detours=False):
    report, metadata, handoff = plan_input(input_dir, min_separation_um, max_search_states, input_json,
                                           allow_detours=allow_detours)
    provenance = report["provenance"]
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "_d_a_rearrangement_" + uuid4().hex[:8]
    report["run_id"] = run_id
    report["module_interface"] = {"input_format": "json" if input_json is not None else "legacy_csv_import",
                                  "output_file": "rearrangement.json",
                                  "status": "proposed_pending_team_review"}
    directory = Path(output_root) / run_id / "l3_rearrangement"
    save_report(report, directory)
    for name, final in [("occupancy_initial.csv", False), ("occupancy_final.csv", True)]:
        with (directory / name).open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=FIELDS)
            writer.writeheader()
            writer.writerows(occupancy_records(report, metadata, final))
    (directory / "e_handoff_candidate.json").write_text(
        json.dumps(handoff, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    output_path = directory / "rearrangement.json"
    output_path.write_text(json.dumps(build_output_json(report, metadata), ensure_ascii=False,
                                     indent=2, allow_nan=False) + "\n", encoding="utf-8")
    read_output_json(output_path)
    inputs = directory / "inputs"
    inputs.mkdir()
    if input_json is not None:
        shutil.copyfile(input_json, inputs / "l3_input.json")
        if hashlib.sha256((inputs / "l3_input.json").read_bytes()).hexdigest() != provenance["json_input"]["sha256"]:
            raise ValueError("JSON 输入在运行中发生改变")
    else:
        for name in INPUT_FILES:
            shutil.copyfile(Path(input_dir) / name, inputs / name)
            if hashlib.sha256((inputs / name).read_bytes()).hexdigest() != provenance["files"][name]["sha256"]:
                raise ValueError(f"输入在运行中发生改变：{name}")
        manifest = Path(input_dir) / "manifest.json"
        if manifest.exists():
            shutil.copyfile(manifest, inputs / "manifest.json")
        (inputs / "l3_input.json").write_text(json.dumps(create_input_json(input_dir), ensure_ascii=False,
                                                       indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return report, directory


def main():
    parser = argparse.ArgumentParser(description="上游 JSON → D 的四门位几何重排 → 下游 JSON")
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--input-json", type=Path, help="自包含上游 JSON（默认入口）")
    source.add_argument("--input-dir", type=Path, help="显式导入 A 的旧 CSV/JSON 目录")
    parser.add_argument("--export-input-json", type=Path, help="只将 --input-dir 转换为 JSON，不计算重排")
    parser.add_argument("--output-root", type=Path, default=ROOT / "runs")
    parser.add_argument("--min-separation-um", type=float, default=1.5)
    parser.add_argument("--max-search-states", type=int, default=10000)
    parser.add_argument("--allow-detours", action="store_true", help="直线规划受阻时允许折线路径")
    args = parser.parse_args()
    if args.export_input_json is not None:
        if args.input_dir is None:
            parser.error("导出需提供 --input-dir")
        data = create_input_json(args.input_dir)
        args.export_input_json.parent.mkdir(parents=True, exist_ok=True)
        with args.export_input_json.open("x", encoding="utf-8") as handle:
            handle.write(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False) + "\n")
        print(f"Derived JSON input exported: {args.export_input_json}")
        return
    input_json = args.input_json if args.input_dir is None else None
    if input_json is None and args.input_dir is None:
        input_json = ROOT / "examples/contracts/d_rearrangement_input_v1.json"
    report, directory = run(args.input_dir, args.output_root, args.min_separation_um, args.max_search_states,
                            input_json=input_json, allow_detours=args.allow_detours)
    metrics = report["metrics"]
    print(f"Geometry success: {report['success']}; reason: {report['failure_reason']}")
    print(f"Atoms: {metrics['atom_count_initial']} -> {metrics['atom_count_final']}; "
          f"targets: {metrics['filled_target_count']}/{metrics['target_count']}")
    print(f"Moves: {metrics['move_count']}; distance: {metrics['total_distance_um']:.6f} um; "
          f"search states: {report['search']['visited_states']}")
    if report["selected_pair"]:
        print(f"Bell pair q0,q1: {report['selected_pair']['atom_ids']}; "
              f"distance: {report['selected_pair']['distance_m'] * 1e6:.6f} um")
    print(f"Output: {directory}")
    print(f"Downstream JSON: {directory / 'rearrangement.json'} (proposal; pending team review)")
    print("Physical gate readiness: false (transport state and E integration pending)")


if __name__ == "__main__":
    main()
