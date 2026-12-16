"""D 模块的版本化 JSON 文件接口（提案，待 A/B/C/E 联调确认）。

输入保留 A 的微米字段，输出统一为 SI 米制；CSV 仅在显式兼容导入时读取。
本地校验只证明文件契约自洽，不代表 E 的执行器已接入。
"""

import argparse
import copy
import hashlib
import math
from pathlib import Path

if __package__:
    from .a_adapter import adapt_a_inputs, load_a_inputs, make_handoff, occupancy_records, read_json
else:
    from a_adapter import adapt_a_inputs, load_a_inputs, make_handoff, occupancy_records, read_json

INPUT_VERSION = "neutral_atom/d-rearrangement-input-v1"
OUTPUT_VERSION = "neutral_atom/rearrangement-v1"
STATUS = "proposed_pending_team_review"


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _number(value):
    return type(value) in (int, float) and math.isfinite(value)


def _xyz(value):
    return isinstance(value, list) and len(value) == 3 and all(_number(v) for v in value)


def create_input_json(directory):
    """一次性把 A 的旧文件转换成自包含 JSON，不修改 A 的原始快照。"""
    records, machine, preparation, upstream_report, provenance = load_a_inputs(directory)
    _, metadata = adapt_a_inputs(records, machine, preparation, upstream_report)
    provenance = copy.deepcopy(provenance)
    for name, record in provenance["files"].items():
        record["path"] = name  # 仅描述原始文件；运行不再解析这些路径。
    return {"schema_version": INPUT_VERSION, "interface_status": STATUS,
            "producer": "D compatibility converter; derived from A files, not a new A export",
            "coordinate_unit": "um", "coordinate_frame": "lab_xyz",
            "occupancy": [row for row in metadata["site_records"] if row["zone"] == "reservoir"],
            "machine": machine, "preparation": preparation, "upstream_report": upstream_report,
            "provenance": provenance}


def load_input_json(path):
    """只读这一份 JSON；其 provenance 不会触发 CSV 或网络访问。"""
    path = Path(path)
    data = read_json(path)
    _require(isinstance(data, dict) and data.get("schema_version") == INPUT_VERSION, "未知 D 输入 JSON 版本")
    _require(data.get("coordinate_unit") == "um" and data.get("coordinate_frame") == "lab_xyz",
             "输入坐标约定必须为 lab_xyz / um")
    _require(data.get("interface_status") == STATUS, "输入接口状态必须明确标记为待团队确认")
    for key in ("machine", "preparation", "upstream_report", "provenance"):
        _require(isinstance(data.get(key), dict), f"缺少对象字段 {key}")
    rows = data.get("occupancy")
    _require(isinstance(rows, list) and bool(rows), "occupancy 必须是包含空位的非空站点数组")
    for row in rows:
        _require(isinstance(row, dict), "站点记录必须为对象")
        for key in ("site_id", "zone", "atom_id"):
            _require(isinstance(row.get(key), str), f"{key} 必须是字符串")
        for key in ("occupied", "demo_input"):
            _require(type(row.get(key)) is int and row[key] in (0, 1), f"{key} 必须为整数 0/1")
        _require(all(_number(row.get(key)) for key in ("x_um", "y_um", "z_um")), "坐标必须为有限 JSON 数值")
    # 与旧入口复用语义校验，避免两套几何规则。
    adapt_a_inputs(rows, data["machine"], data["preparation"], data["upstream_report"])
    provenance = {"json_input": {"path": str(path.resolve()),
                                "sha256": hashlib.sha256(path.read_bytes()).hexdigest()},
                  "embedded_upstream": data["provenance"]}
    return rows, data["machine"], data["preparation"], data["upstream_report"], provenance


def build_output_json(report, metadata):
    """D 每次计算生成的新 JSON；下游无需再读 report 或 CSV。"""
    output = make_handoff(report, metadata)
    output.update(schema_version=OUTPUT_VERSION, interface_status=STATUS,
                  producer="D/L3", run_id=report["run_id"], coordinate_frame="lab_xyz", coordinate_unit="m",
                  source_input=report["provenance"], success_scope="geometry_only",
                  upstream_status=metadata["upstream_status"],
                  upstream_report_validation=metadata["upstream_report_validation"])
    for key, final in (("occupancy_initial", False), ("occupancy_final", True)):
        output[key] = [{"site_id": row["site_id"], "zone": row["zone"],
                        "xyz_m": [row["x_um"] * 1e-6, row["y_um"] * 1e-6, row["z_um"] * 1e-6],
                        "occupied": row["occupied"], "atom_id": row["atom_id"], "demo_input": row["demo_input"]}
                       for row in occupancy_records(report, metadata, final)]
    output["moves"] = [{"move_index": move["move_index"], "atom_id": move["atom_id"],
                        "from_site": move["from_site"], "to_site": move["to_site"],
                        "start_xyz_m": [*[v * 1e-6 for v in move["start_um"]], metadata["plane_z_um"] * 1e-6],
                        "end_xyz_m": [*[v * 1e-6 for v in move["end_um"]], metadata["plane_z_um"] * 1e-6],
                        "distance_m": move["distance_um"] * 1e-6,
                        "event_ref": None, "duration_s": None} for move in report["moves"]]
    for record, move in zip(output["moves"], report["moves"]):
        if "waypoints_um" in move:
            record["waypoints_xyz_m"] = [[x * 1e-6, y * 1e-6, metadata["plane_z_um"] * 1e-6]
                                         for x, y in move["waypoints_um"]]
    output["metrics"] = {"atom_count_initial": report["metrics"]["atom_count_initial"],
                         "atom_count_final": report["metrics"]["atom_count_final"],
                         "filled_target_count": report["metrics"]["filled_target_count"],
                         "target_count": report["metrics"]["target_count"],
                         "total_distance_m": report["metrics"]["total_distance_um"] * 1e-6,
                         "transport_duration_s": None, "loss_probability": None}
    return output


def read_output_json(path):
    """下游最小读取器：不 import 求解器、不重算物理，仅检查并消费 JSON。"""
    data = read_json(path)
    if isinstance(data, dict) and data.get("schema_version") == "neutral_atom/d-transport-v1":
        if __package__:
            from .transport import validate_transport_result
        else:
            from transport import validate_transport_result
        return validate_transport_result(data)
    _require(isinstance(data, dict) and data.get("schema_version") == OUTPUT_VERSION, "未知 D 输出 JSON 版本")
    _require(data.get("coordinate_unit") == "m" and data.get("coordinate_frame") == "lab_xyz", "下游坐标必须为 lab_xyz / m")
    _require(data.get("interface_status") == STATUS and data.get("success_scope") == "geometry_only", "缺少接口提案/几何限定")
    _require(data.get("validation") == "physical_validation_pending" and isinstance(data.get("missing_sources"), list)
             and isinstance(data.get("warnings"), list), "缺少验证状态、未知项或警告")
    _require(type(data.get("geometry_success")) is bool, "geometry_success 必须是布尔值")
    _require(data.get("ready_for_physical_gate") is False and data.get("e_arrival_schema_compatible") is False,
             "当前几何契约不能标记为物理门就绪或 E arrival 兼容")
    initial, final = {}, {}
    occupied_maps = []
    for key, site_map in (("occupancy_initial", initial), ("occupancy_final", final)):
        rows = data.get(key)
        _require(isinstance(rows, list) and bool(rows), f"缺少 {key}")
        occupied = {}
        for row in rows:
            _require(isinstance(row, dict), "占据记录必须为对象")
            site = row.get("site_id")
            _require(isinstance(site, str) and site and site not in site_map and _xyz(row.get("xyz_m")), "站点编号/坐标无效")
            _require(type(row.get("occupied")) is int and row["occupied"] in (0, 1), "占据标记无效")
            _require(type(row.get("demo_input")) is int and row["demo_input"] in (0, 1), "演示标记无效")
            atom_id = row.get("atom_id")
            _require(isinstance(atom_id, str) and bool(atom_id) == bool(row["occupied"]), "空位与原子编号矛盾")
            site_map[site] = row["xyz_m"]
            if row["occupied"]:
                _require(atom_id not in occupied, "重复原子编号")
                occupied[atom_id] = site
        occupied_maps.append(occupied)
    _require(initial == final, "几何站点在初末记录中不一致")
    replay, expected = occupied_maps
    _require(replay.keys() == expected.keys(), "原子不守恒")
    moves = data.get("moves")
    _require(isinstance(moves, list), "缺少 moves")
    for index, move in enumerate(moves):
        _require(isinstance(move, dict), "搬运记录必须为对象")
        atom_id, source, target = move.get("atom_id"), move.get("from_site"), move.get("to_site")
        _require(move.get("move_index") == index and atom_id in replay and replay[atom_id] == source,
                 "搬运编号或起点不一致")
        _require(target in initial and target not in replay.values(), "搬运终点不存在或已占据")
        _require(move.get("start_xyz_m") == initial[source] and move.get("end_xyz_m") == initial[target], "搬运坐标与站点不一致")
        waypoints = move.get("waypoints_xyz_m", [])
        _require(isinstance(waypoints, list) and all(_xyz(p) and p[2] == initial[source][2] for p in waypoints),
                 "绕行路点无效")
        route = [initial[source], *waypoints, initial[target]]
        legs = [math.dist(a, b) for a, b in zip(route, route[1:])]
        _require(all(leg > 0 for leg in legs) and _number(move.get("distance_m"))
                 and math.isclose(move["distance_m"], sum(legs), rel_tol=1e-9, abs_tol=1e-15), "搬运距离无效")
        _require(move.get("event_ref") is None and move.get("duration_s") is None, "时序尚未定义")
        replay[atom_id] = target
    _require(replay == expected, "搬运列表回放与最终占据不同")
    metrics = data.get("metrics")
    _require(isinstance(metrics, dict) and metrics.get("atom_count_initial") == len(replay)
             and metrics.get("atom_count_final") == len(expected), "原子数统计不一致")
    _require(metrics.get("transport_duration_s") is None and metrics.get("loss_probability") is None,
             "未知耗时与损失不能填零")
    _require(_number(metrics.get("total_distance_m")) and math.isclose(metrics["total_distance_m"],
             sum(move["distance_m"] for move in moves), rel_tol=1e-9, abs_tol=1e-15), "总路程统计不一致")
    atoms = data.get("atoms")
    _require(isinstance(atoms, list) and len(atoms) == len(expected), "完整原子列表缺失")
    by_id = {}
    for atom in atoms:
        _require(isinstance(atom, dict), "原子记录必须为对象")
        atom_id = atom.get("atom_id")
        _require(atom_id in expected and atom_id not in by_id and atom.get("site_id") == expected[atom_id]
                 and atom.get("xyz_m") == final[expected[atom_id]], "原子位置与最终占据不同")
        _require(atom.get("velocity_m_s") is None and atom.get("residual_phase_rad") is None, "未知速度或相位不能填零")
        by_id[atom_id] = atom
    pair = data.get("selected_pair")
    if data["geometry_success"]:
        _require(all(site in expected.values() for site in ["gate:r0c0", "gate:r0c1", "gate:r1c0", "gate:r1c1"]),
                 "几何成功需要四个门位全部填满")
        _require(data.get("failure_reason") is None and isinstance(pair, dict), "成功状态缺少原子对或含失败原因")
        ids = pair.get("atom_ids")
        _require(isinstance(ids, list) and len(ids) == 2 and len(set(ids)) == 2 and all(i in by_id for i in ids), "Bell 原子对无效")
        _require(pair.get("atoms") == [by_id[i] for i in ids] and pair.get("basis_order") == ["00", "01", "10", "11"], "原子对顺序或基序不一致")
        _require([by_id[i]["site_id"] for i in ids] == ["gate:r0c0", "gate:r0c1"], "q0/q1 门位不一致")
        _require(_number(pair.get("distance_m")) and math.isclose(pair["distance_m"], math.dist(*(by_id[i]["xyz_m"] for i in ids)), rel_tol=1e-9), "原子对距离无效")
    else:
        _require(isinstance(data.get("failure_reason"), str) and bool(data["failure_reason"]) and pair is None and not moves,
                 "失败状态不能交付可执行计划或 Bell 原子对")
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="下游只读 JSON 契约联调检查")
    parser.add_argument("path", type=Path)
    args = parser.parse_args()
    record = read_output_json(args.path)
    print(f"JSON contract OK: geometry_success={record['geometry_success']}; physical_gate_ready=false")
