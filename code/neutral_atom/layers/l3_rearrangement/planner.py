"""二维串行重排，支持直线和采样可见图折线。"""

from heapq import heappop, heappush
from math import isfinite

import numpy as np


def _point_segment_distance(point, start, end):
    """点到闭线段的最短距离，与坐标使用同一长度单位。"""
    direction = end - start
    fraction = np.clip(np.dot(point - start, direction) / np.dot(direction, direction), 0, 1)
    return float(np.linalg.norm(point - (start + fraction * direction)))


def _clear_route(start, end, obstacles, clearance, allow_detours):
    if not obstacles:
        return [start, end]
    obstacles = np.asarray(obstacles)
    clearance2 = clearance**2

    def clear(a, b):
        delta = b - a
        offset = obstacles - a
        fraction = np.clip(offset @ delta / (delta @ delta), 0, 1)
        residual = offset - fraction[:, None] * delta
        return bool(np.all(np.sum(residual**2, axis=1) >= clearance2))

    if clear(start, end):
        return [start, end]
    if not allow_detours:
        return None
    if any(np.any(np.sum((obstacles - point)**2, axis=1) < clearance2) for point in (start, end)):
        return None

    # Inflate the sampled ring so a chord between adjacent points clears the circle.
    angles = np.arange(16) * (2 * np.pi / 16)
    ring = clearance * 1.01 / np.cos(np.pi / 16) * np.column_stack((np.cos(angles), np.sin(angles)))
    samples = (obstacles[:, None] + ring).reshape(-1, 2)
    valid = np.all(np.sum((samples[:, None] - obstacles)**2, axis=2) >= clearance2, axis=1)
    unique = dict.fromkeys(map(tuple, [start, end, *samples[valid]]))
    points = np.asarray(list(unique))
    best = np.full(len(points), np.inf)
    best[0] = 0.
    parent = np.full(len(points), -1)
    queue = [(0., 0)]
    while queue:
        distance, index = heappop(queue)
        if distance > best[index]:
            continue
        if index == 1:
            path = [1]
            while path[-1] != 0:
                path.append(parent[path[-1]])
            path.reverse()
            return [points[i] for i in path]
        deltas = points - points[index]
        lengths2 = np.sum(deltas**2, axis=1)
        candidates = distance + np.sqrt(lengths2)
        improving = np.flatnonzero(candidates < best)
        if not len(improving):
            continue
        edges = deltas[improving]
        offsets = obstacles - points[index]
        fractions = np.clip((edges @ offsets.T) / lengths2[improving, None], 0, 1)
        residuals = offsets - fractions[:, :, None] * edges[:, None]
        visible = np.all(np.sum(residuals**2, axis=2) >= clearance2, axis=1)
        for neighbor in improving[visible]:
            best[neighbor] = candidates[neighbor]
            parent[neighbor] = index
            heappush(queue, (best[neighbor], neighbor))
    return None


def _validate(scenario):
    if scenario.get("coordinate_unit") != "um":
        raise ValueError("coordinate_unit 必须明确为 um（微米）")
    clearance = scenario.get("min_separation_um")
    if isinstance(clearance, bool) or not isinstance(clearance, (int, float)):
        raise ValueError("min_separation_um 必须为有限正数")
    if not isfinite(clearance) or clearance <= 0:
        raise ValueError("min_separation_um 必须为有限正数")

    sites = {}
    for site in scenario["sites"]:
        site_id = site["site_id"]
        if not isinstance(site_id, str) or not site_id or site_id in sites:
            raise ValueError("site_id 必须是非空且唯一的字符串")
        position = np.asarray(site["position_um"], dtype=float)
        if position.shape != (2,) or not np.all(np.isfinite(position)):
            raise ValueError(f"站点 {site_id} 必须有两个有限坐标")
        if any(np.array_equal(position, other) for other in sites.values()):
            raise ValueError("不同站点不能使用相同坐标")
        sites[site_id] = position

    targets = list(scenario["target_sites"])
    if not targets or len(set(targets)) != len(targets):
        raise ValueError("target_sites 必须非空且没有重复")
    if any(target not in sites for target in targets):
        raise ValueError("目标引用了不存在的站点")

    occupied = {}
    for atom in scenario["atoms"]:
        atom_id, site_id = atom["atom_id"], atom["site_id"]
        if not isinstance(atom_id, str) or not atom_id or atom_id in occupied:
            raise ValueError("atom_id 必须是非空且唯一的字符串")
        if site_id not in sites:
            raise ValueError(f"原子 {atom_id} 引用了不存在的站点")
        if site_id in occupied.values():
            raise ValueError("同一个站点不能放两个原子")
        occupied[atom_id] = site_id
    return sites, targets, occupied, float(clearance)


def _plan_greedy(scenario):
    """返回纯数据结果，不读写文件，不创建正式控制事件或物理时序。

    每轮枚举可移动原子与空目标的配对，按直线距离排序，执行其中第一条
    满足避让距离的路径。目标上的原子固定不动，搬运严格串行。
    """
    sites, targets, occupied, clearance = _validate(scenario)
    initial = dict(occupied)
    moves = []
    rejected_paths = []
    reason = None

    # 初始状态也必须满足该开发样例定义的原子间距约束。
    atom_ids = list(occupied)
    for index, atom_id in enumerate(atom_ids):
        for other_id in atom_ids[index + 1:]:
            distance = float(np.linalg.norm(sites[occupied[atom_id]] - sites[occupied[other_id]]))
            if distance < clearance:
                reason = "initial_separation_violation"
                break
        if reason:
            break
    if reason is None and len(occupied) < len(targets):
        reason = "insufficient_atoms"

    while reason is None:
        empty_targets = [target for target in targets if target not in occupied.values()]
        if not empty_targets:
            break
        candidates = []
        for target_order, target in enumerate(empty_targets):
            for atom_id, source in occupied.items():
                if source not in targets:
                    distance = float(np.linalg.norm(sites[target] - sites[source]))
                    candidates.append((distance, target_order, atom_id, source, target))
        selected = None
        for distance, _, atom_id, source, target in sorted(candidates):
            blockers = [
                other_id for other_id, other_site in occupied.items()
                if other_id != atom_id
                and _point_segment_distance(sites[other_site], sites[source], sites[target]) < clearance
            ]
            if blockers:
                rejected_paths.append({
                    "before_move_index": len(moves), "atom_id": atom_id,
                    "from_site": source, "to_site": target, "blocking_atoms": blockers,
                })
            else:
                selected = (distance, atom_id, source, target)
                break
        if selected is None:
            reason = "no_clear_straight_path"
            break
        distance, atom_id, source, target = selected
        moves.append({
            "move_index": len(moves), "atom_id": atom_id,
            "from_site": source, "to_site": target,
            "start_um": sites[source].tolist(), "end_um": sites[target].tolist(),
            "distance_um": distance,
        })
        occupied[atom_id] = target

    def atom_records(mapping):
        return [{"atom_id": atom_id, "site_id": site_id,
                 "position_um": sites[site_id].tolist()} for atom_id, site_id in mapping.items()]

    filled = sum(target in occupied.values() for target in targets)
    return {
        "schema_version": "d_rearrangement_prototype_v0.1",
        "input_kind": "development_fixture",
        "validation": "physical_validation_pending",
        "coordinate_unit": "um",
        "strategy": "greedy_nearest_clear_straight_segment_serial",
        "success": reason is None,
        "success_scope": "geometry_only",
        "failure_reason": reason,
        "ready_for_physical_gate": False,
        "min_separation_um": clearance,
        "sites": scenario["sites"], "target_sites": targets,
        "occupancy_initial": atom_records(initial),
        "occupancy_final": atom_records(occupied),
        "moves": moves, "rejected_paths": rejected_paths,
        "metrics": {
            "atom_count_initial": len(initial), "atom_count_final": len(occupied),
            "target_count": len(targets), "filled_target_count": filled,
            "target_filling_fraction": filled / len(targets),
            "move_count": len(moves),
            "total_distance_um": sum(move["distance_um"] for move in moves),
            "transport_duration_us": None, "loss_probability": None,
        },
        "arrival_state": {"velocity_um_per_us": None, "residual_phase_rad": None},
        "missing_sources": ["transport_dynamics", "transport_loss", "arrival_velocity", "residual_phase"],
        "assumptions": [
            "Handwritten development geometry, not a validated device layout or gate spacing.",
            "One moving atom at a time; all other atoms remain stationary.",
            "Occupied targets stay fixed; only straight paths are attempted, without detours.",
            "Clearance is a demo assumption, not a measured transport constraint.",
            "No dynamical model; unchanged atom count is a geometric invariant, not loss evidence.",
        ],
    }


def plan_rearrangement(scenario, strategy="greedy", max_search_states=10000):
    """默认保持旧贪心行为；可选从初始占据回溯寻找完整的直线搬运计划。

    新策略中的搜索动作均为候选，不会作为已经执行的搬运输出。
    搜索失败返回初始占据和空 moves，不保留贪心失败的部分结果。
    """
    if strategy not in ("greedy", "greedy_then_backtracking", "greedy_then_detour"):
        raise ValueError("未知重排策略")
    if isinstance(max_search_states, bool) or not isinstance(max_search_states, int) or max_search_states < 1:
        raise ValueError("max_search_states 必须是正整数")
    result = _plan_greedy(scenario)
    if strategy == "greedy":
        return result
    result["schema_version"] = "d_rearrangement_prototype_v0.2"
    result["strategy"] = strategy
    result["search"] = {"used_backtracking": False, "visited_states": 0,
                        "max_search_states": max_search_states,
                        "greedy_failure_reason": result["failure_reason"],
                        "greedy_filled_targets": result["metrics"]["filled_target_count"]}
    if result["failure_reason"] != "no_clear_straight_path":
        return result
    sites, targets, initial, clearance = _validate(scenario)
    seen = set()
    result["search"]["used_backtracking"] = True

    class SearchLimitReached(Exception):
        pass

    def search(occupied):
        key = tuple(sorted(occupied.items()))
        if key in seen:
            return None
        if len(seen) >= max_search_states:
            raise SearchLimitReached
        seen.add(key)
        empty = [target for target in targets if target not in occupied.values()]
        if not empty:
            return []
        candidates = sorted(
            (float(np.linalg.norm(sites[target] - sites[source])), order, atom_id, source, target)
            for order, target in enumerate(empty)
            for atom_id, source in occupied.items() if source not in targets
        )
        for _, _, atom_id, source, target in candidates:
            obstacles = [sites[site] for other_id, site in occupied.items() if other_id != atom_id]
            route = _clear_route(sites[source], sites[target], obstacles, clearance,
                                 allow_detours=strategy == "greedy_then_detour")
            if route is None:
                continue
            next_state = dict(occupied)
            next_state[atom_id] = target
            tail = search(next_state)
            if tail is not None:
                return [(route, atom_id, source, target)] + tail
        return None

    failure = "no_clear_detour_plan" if strategy == "greedy_then_detour" else "no_clear_straight_plan"
    try:
        path = search(initial)
    except SearchLimitReached:
        path = None
        failure = "search_limit_reached"
    result["search"]["visited_states"] = len(seen)
    final = dict(initial)
    moves = []
    for index, (route, atom_id, source, target) in enumerate(path or []):
        distance = sum(float(np.linalg.norm(b - a)) for a, b in zip(route, route[1:]))
        moves.append({"move_index": index, "atom_id": atom_id, "from_site": source,
                      "to_site": target, "start_um": sites[source].tolist(),
                      "end_um": sites[target].tolist(), "distance_um": distance})
        if len(route) > 2:
            moves[-1]["waypoints_um"] = [point.tolist() for point in route[1:-1]]
        final[atom_id] = target
    result.update(success=path is not None, failure_reason=None if path is not None else failure,
                  moves=moves, rejected_paths=[], occupancy_final=[
                      {"atom_id": atom_id, "site_id": site_id, "position_um": sites[site_id].tolist()}
                      for atom_id, site_id in final.items()])
    filled = sum(target in final.values() for target in targets)
    result["metrics"].update(filled_target_count=filled, target_filling_fraction=filled / len(targets),
                             move_count=len(moves), total_distance_um=sum(m["distance_um"] for m in moves))
    result["assumptions"][2] = ("Occupied targets stay fixed; blocked segments can detour through sampled waypoints."
                                if strategy == "greedy_then_detour" else
                                "Occupied targets stay fixed; search considers straight paths only, without detours.")
    return result
