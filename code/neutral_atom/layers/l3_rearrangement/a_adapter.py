"""读取 A 的公开文件契约；不 import A 的内部实现。"""

import csv
import hashlib
import json
from math import dist, isfinite
from pathlib import Path

FIELDS = ["site_id", "zone", "x_um", "y_um", "z_um", "occupied", "atom_id", "demo_input"]
INPUT_FILES = ["occupancy_initial.csv", "machine.json", "preparation.json", "report.json"]


def read_json(path):
    def invalid(value):
        raise ValueError(f"非法 JSON 数值：{value}")
    return json.loads(Path(path).read_text(encoding="utf-8-sig"), parse_constant=invalid)


def load_a_inputs(directory):
    """固定快照有 manifest 时检查哈希；自定义目录记录哈希但不冒认来源。"""
    directory = Path(directory)
    manifest_path = directory / "manifest.json"
    manifest = read_json(manifest_path) if manifest_path.exists() else None
    provenance = {"files": {}, "source_manifest": manifest}
    for name in INPUT_FILES:
        path = directory / name
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        if manifest is not None and manifest.get("files", {}).get(name, {}).get("sha256") != digest:
            raise ValueError(f"输入快照哈希不匹配：{name}；自定义输入请使用独立目录和对应来源记录")
        provenance["files"][name] = {"path": str(path.resolve()), "sha256": digest}
    with (directory / "occupancy_initial.csv").open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None or set(FIELDS) - set(reader.fieldnames):
            raise ValueError("占据 CSV 缺少必需字段")
        records = list(reader)
    return (records, read_json(directory / "machine.json"),
            read_json(directory / "preparation.json"), read_json(directory / "report.json"), provenance)


def adapt_a_inputs(records, machine, preparation, upstream_report, min_separation_um=1.5):
    """将同一 xy 平面的储备占据转换成规划器输入，保留上游元数据。"""
    normalized, sites, atoms = [], [], []
    seen_sites, seen_atoms = set(), set()
    plane_z = None
    for raw in records:
        if set(FIELDS) - raw.keys():
            raise ValueError("占据记录缺少必需字段")
        row = {key: str(raw[key]).strip() for key in FIELDS}
        if row["zone"] != "reservoir":
            raise ValueError("本入口只接受储备区 CSV，不能拼接门原子 stub")
        if row["occupied"] not in ("0", "1") or row["demo_input"] not in ("0", "1"):
            raise ValueError("occupied 和 demo_input 只能为 0 或 1")
        if not row["site_id"] or row["site_id"] in seen_sites:
            raise ValueError("site_id 必须非空且唯一")
        seen_sites.add(row["site_id"])
        for coordinate in ("x_um", "y_um", "z_um"):
            row[coordinate] = float(row[coordinate])
            if not isfinite(row[coordinate]):
                raise ValueError("坐标必须为有限数值")
        if plane_z is None:
            plane_z = row["z_um"]
        if abs(row["z_um"] - plane_z) > 1e-9:
            raise ValueError("二维规划仅接受同一 xy 平面的输入")
        row["occupied"], row["demo_input"] = int(row["occupied"]), int(row["demo_input"])
        atom_id = row["atom_id"]
        if row["occupied"]:
            if not atom_id or atom_id in seen_atoms:
                raise ValueError("已占据原子的 atom_id 必须非空且唯一")
            seen_atoms.add(atom_id)
            atoms.append({"atom_id": atom_id, "site_id": row["site_id"]})
        elif atom_id:
            raise ValueError("空站点不能带 atom_id")
        sites.append({"site_id": row["site_id"], "position_um": [row["x_um"], row["y_um"]]})
        normalized.append(row)
    if not normalized:
        raise ValueError("CSV 必须包含储备站点；空阵列请将 occupied 全部设为 0")
    if preparation.get("loading", {}).get("n_atoms", len(atoms)) != len(atoms):
        raise ValueError("制备摘要原子数与占据 CSV 不一致")
    zones = [zone for zone in machine["zones"] if zone["name"] == "gate"]
    if len(zones) != 1 or (zones[0]["rows"], zones[0]["cols"]) != (2, 2):
        raise ValueError("本次交付要求唯一的 2×2 gate 分区")
    gate = zones[0]
    spacing = gate["spacing_um"]
    origin = gate["origin_um"]
    if (isinstance(spacing, bool) or not isinstance(spacing, (int, float))
            or not isfinite(spacing) or spacing <= 0
            or len(origin) != 2 or not all(isinstance(v, (int, float)) and isfinite(v) for v in origin)):
        raise ValueError("门区间距必须为有限正数，中心必须为二维有限坐标")
    demo = max(row["demo_input"] for row in normalized)
    targets = []
    for r in range(2):
        for c in range(2):
            site_id = f"gate:r{r}c{c}"
            if site_id in seen_sites:
                raise ValueError("储备站点编号与门区编号冲突")
            x, y = round(origin[0] + (c - 0.5) * spacing, 6), round(origin[1] + (r - 0.5) * spacing, 6)
            sites.append({"site_id": site_id, "position_um": [x, y]})
            targets.append(site_id)
            normalized.append(dict(site_id=site_id, zone="gate", x_um=x, y_um=y,
                                   z_um=plane_z, occupied=0, atom_id="", demo_input=demo))
    scenario = {"coordinate_unit": "um", "min_separation_um": min_separation_um,
                "sites": sites, "atoms": atoms, "target_sites": targets}
    metadata = {"plane_z_um": plane_z, "site_records": normalized, "demo_input": demo,
                "upstream_validation": preparation.get("validation", "unknown"),
                "upstream_status": upstream_report.get("status", "unknown"),
                "upstream_report_validation": upstream_report.get("validation", "unknown"),
                "warnings": upstream_report.get("warnings", []),
                "missing_sources": preparation.get("missing_sources", [])}
    return scenario, metadata


def occupancy_records(report, metadata, final=True):
    key = "occupancy_final" if final else "occupancy_initial"
    occupied = {atom["site_id"]: atom["atom_id"] for atom in report[key]}
    return [dict(row, occupied=int(row["site_id"] in occupied), atom_id=occupied.get(row["site_id"], ""))
            for row in metadata["site_records"]]


def make_handoff(report, metadata):
    """只导出几何候选；未知速度和相位不伪造为 0，不声称兼容 E 的 arrival。"""
    atoms = [{"atom_id": atom["atom_id"], "site_id": atom["site_id"],
              "xyz_m": [*[(value * 1e-6) for value in atom["position_um"]], metadata["plane_z_um"] * 1e-6],
              "velocity_m_s": None, "residual_phase_rad": None}
             for atom in report["occupancy_final"]]
    selected_pair = None
    if report["success"]:
        by_site = {atom["site_id"]: atom for atom in atoms}
        pair = [by_site[site] for site in ["gate:r0c0", "gate:r0c1"]]
        selected_pair = {"basis_order": ["00", "01", "10", "11"],
                         "qubit_order": "first atom is q0, second atom is q1",
                         "atoms": pair, "atom_ids": [atom["atom_id"] for atom in pair],
                         "distance_m": dist(*(atom["xyz_m"] for atom in pair))}
    return {"schema_version": "d_e_geometry_handoff_v0.1", "geometry_success": report["success"],
            "failure_reason": report["failure_reason"], "atoms": atoms, "selected_pair": selected_pair,
            "ready_for_physical_gate": False, "e_arrival_schema_compatible": False,
            "validation": "physical_validation_pending", "demo_input": metadata["demo_input"],
            "upstream_validation": metadata["upstream_validation"],
            "warnings": metadata["warnings"], "upstream_missing_sources": metadata["missing_sources"],
            "missing_sources": report["missing_sources"],
            "pending_integration": ["per-move timing and shared control event IDs",
                                    "transport dynamics, velocities, phase and loss",
                                    "E runner multi-move and selected-pair contract",
                                    "C/B geometry and actual gate distance agreement"]}
