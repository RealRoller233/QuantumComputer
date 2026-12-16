"""光镊阵列的站点生成与随机装载。

装载模型：各站点独立 Bernoulli 抽样，装载概率 p_load 为**演示假设**。
不声称 p_load 由冷却/温度模型推导而来；碰撞阻塞导致的 ~50% 占据仅作机制说明。

坐标约定：阵列在 xy 平面，法向为 z；坐标单位 um，原点为储备区中心。
门区与储备区允许不同间距，下游（B）必须用原子实际坐标计算阻塞距离。
"""
import csv
from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Zone:
    name: str
    rows: int
    cols: int
    spacing_um: float
    origin_um: tuple = (0.0, 0.0)

    def sites(self):
        """返回 [(site_id, x_um, y_um)]，site_id 形如 'reservoir:r0c0'。"""
        out = []
        for i in range(self.rows):
            for j in range(self.cols):
                x = self.origin_um[0] + (j - (self.cols - 1) / 2) * self.spacing_um
                y = self.origin_um[1] + (i - (self.rows - 1) / 2) * self.spacing_um
                out.append((f"{self.name}:r{i}c{j}", x, y))
        return out


def load_zone(zone: Zone, p_load: float, seed: int):
    """对单个分区做 Bernoulli 装载，返回占据记录列表。"""
    rng = np.random.default_rng(seed)
    records = []
    atom_counter = 0
    for site_id, x, y in zone.sites():
        occupied = bool(rng.random() < p_load)
        atom_id = None
        if occupied:
            atom_id = f"A{atom_counter:04d}"
            atom_counter += 1
        records.append({
            "site_id": site_id,
            "zone": zone.name,
            "x_um": round(x, 6),
            "y_um": round(y, 6),
            "z_um": 0.0,
            "occupied": int(occupied),
            "atom_id": atom_id or "",
            "demo_input": 0,
        })
    return records


def load_config(zones, p_load: float, seed: int):
    """对多个分区用同一个种子序列装载（各分区派生独立子种子，保证可复现）。"""
    seed_seq = np.random.SeedSequence(seed)
    children = seed_seq.spawn(len(zones))
    records = []
    for zone, child in zip(zones, children):
        sub_seed = int(child.generate_state(1)[0])
        records.extend(load_zone(zone, p_load, sub_seed))
    atom_counter = 0
    for record in records:
        if record["occupied"]:
            record["atom_id"] = f"A{atom_counter:04d}"
            atom_counter += 1
    return records


def write_occupancy_csv(records, path):
    fields = ["site_id", "zone", "x_um", "y_um", "z_um", "occupied", "atom_id", "demo_input"]
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def occupancy_stats(records, target_zone=None, target_needed=None, source_zones=None):
    """逐次检查源区资源；默认排除目标区，不用平均原子数代替单次判断。"""
    n_sites = len(records)
    n_atoms = sum(r["occupied"] for r in records)
    out = {
        "n_sites": n_sites,
        "n_atoms": n_atoms,
        "occupancy_fraction": n_atoms / n_sites if n_sites else 0.0,
    }
    if target_zone is not None and target_needed is not None:
        if source_zones is None:
            source_zones = sorted({r["zone"] for r in records if r["zone"] != target_zone})
        source_zones = tuple(source_zones)
        n_available = sum(1 for r in records if r["occupied"] and r["zone"] in source_zones)
        out["target_zone"] = target_zone
        out["source_zones"] = list(source_zones)
        out["target_needed_atoms"] = target_needed
        out["n_available_atoms"] = n_available
        out["resource_sufficient"] = bool(n_available >= target_needed)
    return out


def hardcoded_pair(zone: Zone):
    """从门区同一套站点坐标取相邻两原子，供第一周门接口联调。"""
    sites = zone.sites()
    if len(sites) < 2:
        raise ValueError("门区至少需要两个站点")
    records = []
    for atom_index, (site_id, x, y) in enumerate(sites[:2]):
        records.append({
            "site_id": site_id,
            "zone": zone.name,
            "x_um": round(x, 6),
            "y_um": round(y, 6),
            "z_um": 0.0,
            "occupied": 1,
            "atom_id": f"A{atom_index:04d}",
            "demo_input": 1,
        })
    return records


def pair_distance_um(records):
    """两原子实际间距，供 B 计算阻塞强度。"""
    if len(records) != 2:
        raise ValueError("pair_distance_um 只接受两个原子")
    a, b = records
    return float(np.hypot(a["x_um"] - b["x_um"], a["y_um"] - b["y_um"]))
