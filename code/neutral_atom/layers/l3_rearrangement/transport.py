"""连续多步搬运的二维经典有限深高斯阱模型；相位不计算。

V(r)=-kB*depth_K*exp(-2*r²/w²)。独立原子、独立移动阱，忽略轴向运动、
阱间串扰和抓取/释放。所有原子从 t=0 积分至同一门开始时间。
存活定义为初始束缚样本在门前仍低于阱深，不代表真实装置全部损失。
"""

import copy
import math

import numpy as np

KB = 1.380649e-23
VERSION = "neutral_atom/d-transport-v1"


def validate_config(config):
    if config.get("schema_version") != "neutral_atom/d-transport-config-v1" or config.get("model") != "classical_2d_independent_gaussian_traps":
        raise ValueError("未知运动配置版本或模型")
    for key in ("mass_kg", "trap_depth_k", "waist_m", "temperature_k"):
        value = config["physical_parameters"][key]
        if type(value) not in (int, float) or not math.isfinite(value) or value < 0 or (key != "temperature_k" and value == 0):
            raise ValueError(f"非法物理参数 {key}")
    for key in ("move_duration_s", "gate_hold_s"):
        value = config["schedule"][key]
        if type(value) not in (int, float) or not math.isfinite(value) or value < 0 or (key == "move_duration_s" and value == 0):
            raise ValueError(f"非法时序 {key}")
    for key in ("reference_distance_m", "settle_per_move_s"):
        if key in config["schedule"]:
            value = config["schedule"][key]
            if type(value) not in (int, float) or not math.isfinite(value) or value < 0 or (key == "reference_distance_m" and value == 0):
                raise ValueError(f"非法时序 {key}")
    for key, minimum, maximum in (("samples", 1, 8192), ("steps_per_period", 20, 1000), ("max_steps", 1, 1000000), ("seed", 0, 2**63-1)):
        value = config["precision"][key]
        if type(value) is not int or not minimum <= value <= maximum:
            raise ValueError(f"非法精度参数 {key}")


def interval(successes, total):
    """Wilson 95% 边际区间；零分母保持未知，不伪造为零。"""
    if total == 0:
        return {"successes": 0, "total": 0, "rate": None, "wilson95": None}
    z = 1.959963984540054
    p = successes / total
    denominator = 1 + z*z/total
    center = (p + z*z/(2*total)) / denominator
    half = z * math.sqrt(p*(1-p)/total + z*z/(4*total*total)) / denominator
    return {"successes": int(successes), "total": int(total), "rate": p,
            "wilson95": [min(p, max(0., center-half)), max(p, min(1., center+half))]}


def energy_above_bottom(position, velocity, center, physical):
    offset = position - center
    r2 = np.sum(offset*offset, axis=-1)
    return physical["mass_kg"] * np.sum(velocity*velocity, axis=-1) / 2 - KB * physical["trap_depth_k"] * np.expm1(-2*r2/physical["waist_m"]**2)


def force_acceleration(position, center, physical):
    offset = position - center
    r2 = np.sum(offset*offset, axis=-1, keepdims=True)
    omega2 = 4*KB*physical["trap_depth_k"]/(physical["mass_kg"]*physical["waist_m"]**2)
    return -omega2 * offset * np.exp(-2*r2/physical["waist_m"]**2)


def evaluate_transport(geometry, config, include_samples=True, *, slm_frames_per_move=None,
                       include_trace=True, pulse_leads_s=()):
    """消费已保存的几何 JSON，返回新的物理有效模型 JSON，不改写上游。"""
    validate_config(config)
    if slm_frames_per_move is not None and (
        type(slm_frames_per_move) is not int or slm_frames_per_move < 1
    ):
        raise ValueError("slm_frames_per_move 必须是正整数")
    result = {"schema_version": VERSION, "interface_status": "proposed_pending_team_review",
              "validation": "physical_validation_pending", "model": config["model"],
              "geometry_run_id": geometry["run_id"], "geometry_success": geometry["geometry_success"],
              "demo_input": geometry["demo_input"], "coordinate_frame": "lab_xyz", "coordinate_unit": "m",
              "ready_for_physical_gate": False, "e_arrival_schema_compatible": False,
              "config": copy.deepcopy(config), "phase_model": "not_computed",
              "upstream_warnings": geometry["warnings"],
              "upstream_missing_sources": geometry["upstream_missing_sources"],
              "missing_sources": ["residual_phase", "axial_motion", "trap_handoff_and_crosstalk", "photon_scattering_loss", "experimental_calibration"],
              "assumptions": ["Independent 2D transverse Gaussian traps; z is constrained and vz=0 is a model constraint.",
                              "Harmonic thermal initial draws; below-depth masks are explicit, never silently resampled.",
                              "All atoms evolve continuously during every move and hold, including atoms already placed.",
                              "Representative atoms start at rest at trap centers; ensemble statistics are reported separately.",
                              "Retention means bound at gate among initially bound draws, not measured total loss.",
                              "Geometric clearance checks trap-center paths only; thermal collision/crosstalk is not modeled."]}
    if slm_frames_per_move is not None:
        result["trap_drive"] = {"kind": "ideal_frame_stepped_slm", "frames_per_move": slm_frames_per_move}
        result["assumptions"].append(
            "SLM frames instantly shift one trap center at fixed depth; diffraction and switching transients are not modeled."
        )
    if not geometry["geometry_success"]:
        result.update(status="skipped_geometry_failed", reason=geometry["failure_reason"], atoms=[], schedule=[], metrics=None,
                      retention=None, thermal_samples=None)
        return result
    physical = config["physical_parameters"]
    precision = config["precision"]
    base_move_time = config["schedule"]["move_duration_s"]
    reference_distance = config["schedule"].get("reference_distance_m")
    settle = config["schedule"].get("settle_per_move_s", 0.)
    hold_time = config["schedule"]["gate_hold_s"]
    ids = [atom["atom_id"] for atom in geometry["atoms"]]
    index = {atom_id: i for i, atom_id in enumerate(ids)}
    initial_by_id = {row["atom_id"]: row["xyz_m"] for row in geometry["occupancy_initial"] if row["occupied"]}
    center = np.asarray([initial_by_id[i][:2] for i in ids], dtype=float)
    z_values = {i: initial_by_id[i][2] for i in ids}
    omega = math.sqrt(4*KB*physical["trap_depth_k"]/(physical["mass_kg"]*physical["waist_m"]**2))
    period = 2*math.pi/omega
    count = precision["samples"]
    rng = np.random.default_rng(precision["seed"])
    sigma_v = math.sqrt(KB*physical["temperature_k"]/physical["mass_kg"])
    position = np.broadcast_to(center, (count+1, len(ids), 2)).copy()
    velocity = np.zeros_like(position)
    position[1:] += rng.normal(size=(count, len(ids), 2)) * sigma_v/omega
    velocity[1:] = rng.normal(size=(count, len(ids), 2)) * sigma_v
    depth = KB*physical["trap_depth_k"]
    initial_energy = energy_above_bottom(position, velocity, center, physical)
    initially_bound = initial_energy[1:] < depth
    schedule, trace = [], []
    current_time = 0.
    total_steps = 0

    def advance(duration, moving_index=None, destination=None, pulse_leads=()):
        nonlocal position, velocity, center, total_steps, current_time
        if duration == 0:
            return
        steps = max(1, math.ceil(duration/period * precision["steps_per_period"]))
        total_steps += steps
        if total_steps > precision["max_steps"]:
            raise ValueError("运动积分超过 max_steps；明确增加限制或缩短扫描，不跳过积分")
        dt = duration/steps
        targets = {}
        for lead in pulse_leads:
            if not 0 < lead <= duration:
                raise ValueError("pre-CZ pulse starts outside the final hold")
            t = (duration-lead)/dt
            index_step = min(int(t), steps-1)
            targets.setdefault(index_step, []).append((lead, t-index_step))
        origin = center.copy()
        displacement = np.zeros_like(center)
        if moving_index is not None:
            displacement[moving_index] = destination-origin[moving_index]
        for step in range(steps):
            u0, u1 = step/steps, (step+1)/steps
            c0 = origin + (10*u0**3-15*u0**4+6*u0**5)*displacement
            c1 = origin + (10*u1**3-15*u1**4+6*u1**5)*displacement
            velocity += .5*dt*force_acceleration(position, c0, physical)
            for lead, fraction in targets.get(step, ()):
                # Interpolate along this Verlet drift without changing the CZ trajectory.
                at_pulse = position + (fraction*dt)*velocity
                result.setdefault("pre_cz_positions", []).append(dict(
                    lead_s=lead, atom_order=ids, xy_m=at_pulse.tolist()))
            position += dt*velocity
            velocity += .5*dt*force_acceleration(position, c1, physical)
            if include_trace and (step % max(1, steps//40) == 0 or step == steps-1):
                trace.append({"t_s": current_time+(step+1)*dt,
                              "cold_xyz_m": [[*p, z_values[i]] for i, p in zip(ids, position[0])],
                              "trap_xy_m": c1.tolist()})
        center = origin + displacement
        current_time += duration

    completion = {i: 0. for i in ids}
    for move in geometry["moves"]:
        atom_id = move["atom_id"]
        slot = index[atom_id]
        if not np.allclose(center[slot], move["start_xyz_m"][:2], atol=1e-15, rtol=0):
            raise ValueError("搬运起点与连续时序不一致")
        waypoints = move.get("waypoints_xyz_m", [])
        route = np.asarray([move["start_xyz_m"], *waypoints, move["end_xyz_m"]])[:, :2]
        weights = np.sqrt(np.linalg.norm(np.diff(route, axis=0), axis=1))
        move_time = base_move_time
        if reference_distance is not None:
            move_time *= float(weights.sum()) / math.sqrt(reference_distance)
        schedule.append({"event_id": f"D-local-move-{move['move_index']:03d}", "event_namespace": "D_local_provisional",
                         "move_index": move["move_index"], "atom_id": atom_id,
                         "start_s": current_time, "duration_s": move_time + settle,
                         "start_xyz_m": move["start_xyz_m"], "end_xyz_m": move["end_xyz_m"]})
        if waypoints:
            schedule[-1]["waypoints_xyz_m"] = waypoints
        segment_times = move_time * weights / weights.sum()
        if reference_distance is not None or settle:
            schedule[-1].update(segment_durations_s=segment_times.tolist(), settle_s=settle)
        if slm_frames_per_move is None:
            for point, duration in zip(route[1:], segment_times):
                advance(float(duration), slot, point)
        else:
            if slm_frames_per_move < len(segment_times):
                raise ValueError("SLM requires at least one frame per segment")
            # Preserve both the total frame count and every clearance waypoint.
            extra = (slm_frames_per_move - len(segment_times)) * weights / weights.sum()
            frames = 1 + np.floor(extra).astype(int)
            frames[np.argsort(-(extra % 1))[:slm_frames_per_move - frames.sum()]] += 1
            schedule[-1]["segment_frames"] = frames.tolist()
            schedule[-1]["segment_durations_s"] = (frames * move_time / slm_frames_per_move).tolist()
            for origin, end, count_frames in zip(route, route[1:], frames):
                for frame in range(1, count_frames + 1):
                    u = frame / int(count_frames)
                    fraction = u**3 * (10 - 15*u + 6*u*u)
                    center[slot] = origin + fraction * (end - origin)
                    advance(move_time / slm_frames_per_move)
        advance(settle)
        completion[atom_id] = current_time
    schedule.append({"event_id": "D-local-gate-hold", "event_namespace": "D_local_provisional",
                     "kind": "hold", "start_s": current_time, "duration_s": hold_time})
    advance(hold_time, pulse_leads=pulse_leads_s)
    energy = energy_above_bottom(position, velocity, center, physical)
    gate_bound = energy[1:] < depth
    retained = gate_bound & initially_bound
    target_ids = [row["atom_id"] for row in geometry["occupancy_final"] if row["zone"] == "gate" and row["occupied"]]
    target_indices = [index[i] for i in target_ids]
    pair_indices = [index[i] for i in geometry["selected_pair"]["atom_ids"]]

    def joint(indices):
        initial_mask = initially_bound[:, indices].all(axis=1)
        kept_mask = retained[:, indices].all(axis=1)
        return {"initially_bound": int(initial_mask.sum()), "initially_unbound": int((~initial_mask).sum()),
                "retained": int(kept_mask.sum()), "draws": count,
                "conditional_retention": interval(int(kept_mask.sum()), int(initial_mask.sum())),
                "unconditional_bound_and_retained": interval(int(kept_mask.sum()), count)}

    atoms = []
    for atom_id, slot in index.items():
        mask = retained[:, slot]
        offsets = position[1:, slot] - center[slot]
        stats = {"initially_bound": int(initially_bound[:, slot].sum()), "retained": int(mask.sum()),
                 "conditional_retention": interval(int(mask.sum()), int(initially_bound[:, slot].sum())),
                 "offset_rms_m": float(np.sqrt(np.mean(np.sum(offsets[mask]**2, axis=1)))) if mask.any() else None,
                 "speed_rms_m_s": float(np.sqrt(np.mean(np.sum(velocity[1:, slot][mask]**2, axis=1)))) if mask.any() else None,
                 "mean_energy_k": float(np.mean(energy[1:, slot][mask])/KB) if mask.any() else None}
        atoms.append({"atom_id": atom_id, "xyz_m": [*position[0, slot].tolist(), z_values[atom_id]],
                      "velocity_m_s": [*velocity[0, slot].tolist(), 0.], "residual_phase_rad": None,
                      "representative_state": "cold_center_reference",
                      "trap_center_xyz_m": [*center[slot].tolist(), z_values[atom_id]],
                      "position_error_m": float(np.linalg.norm(position[0, slot]-center[slot])),
                      "speed_m_s": float(np.linalg.norm(velocity[0, slot])),
                      "energy_above_bottom_k": float(energy[0, slot]/KB),
                      "representative_bound_at_gate": bool(energy[0, slot] < depth),
                      "move_completed_s": completion[atom_id], "wait_until_gate_s": current_time-completion[atom_id],
                      "thermal": stats})
    target_joint = joint(target_indices)
    rate = target_joint["conditional_retention"]["rate"]
    result.update(status="modelled", reason=None, atoms=atoms, atom_order=ids, schedule=schedule,
                  gate_start_s=current_time, trace=trace, retention={"targets": target_joint, "pair": joint(pair_indices)},
                  metrics={"transport_duration_s": current_time,
                           "total_move_duration_s": sum(e["duration_s"] for e in schedule[:-1]),
                           "gate_hold_s": hold_time, "integration_steps": total_steps,
                           "target_cold_offset_max_m": max(atoms[i]["position_error_m"] for i in target_indices),
                           "target_cold_speed_max_m_s": max(atoms[i]["speed_m_s"] for i in target_indices),
                           "target_cold_energy_max_k": max(atoms[i]["energy_above_bottom_k"] for i in target_indices),
                           "model_target_transport_loss_probability": 1-rate if rate is not None else None,
                           "total_physical_loss_probability": None})
    pair_atoms = [atoms[i] for i in pair_indices]
    result["selected_pair"] = {"atom_ids": geometry["selected_pair"]["atom_ids"],
                               "basis_order": ["00", "01", "10", "11"], "atoms": pair_atoms,
                               "distance_m": math.dist(*(a["xyz_m"] for a in pair_atoms)),
                               "state_kind": "cold_center_reference_at_common_gate_time"}
    result["thermal_samples"] = {"sample_axis": "same draw index across atoms and duration candidates", "atom_order": ids,
                                  "initially_bound": initially_bound.tolist(), "gate_bound": gate_bound.tolist(),
                                  "retained": retained.tolist(), "gate_xy_m": position[1:].tolist(),
                                  "gate_velocity_xy_m_s": velocity[1:].tolist(),
                                  "gate_energy_k": (energy[1:]/KB).tolist()} if include_samples else None
    return result


def meets_constraints(result, constraints):
    if result["status"] != "modelled":
        return False
    bounds = result["retention"]["targets"]["conditional_retention"]["wilson95"]
    metrics = result["metrics"]
    return (bounds is not None and bounds[0] >= constraints["minimum_target_retention_wilson_lower95"]
            and metrics["target_cold_offset_max_m"] <= constraints["maximum_target_cold_offset_m"]
            and metrics["target_cold_speed_max_m_s"] <= constraints["maximum_target_cold_speed_m_s"])


def validate_transport_result(data):
    """只读下游校验；不执行积分，不把几何成功或束缚保留等同物理门就绪。"""
    def require(condition, message):
        if not condition:
            raise ValueError(message)
    def finite(value):
        return type(value) in (int, float) and math.isfinite(value)
    def xyz(value):
        return isinstance(value, list) and len(value) == 3 and all(finite(v) for v in value)
    require(data.get("schema_version") == VERSION and data.get("coordinate_unit") == "m"
            and data.get("coordinate_frame") == "lab_xyz", "运动结果版本或坐标单位错误")
    require(data.get("phase_model") == "not_computed" and data.get("ready_for_physical_gate") is False
            and data.get("e_arrival_schema_compatible") is False, "相位和物理就绪状态错误")
    require(data.get("validation") == "physical_validation_pending", "物理验证状态不能升级")
    validate_config(data["config"])
    if data.get("status") == "skipped_geometry_failed":
        require(data.get("geometry_success") is False and data.get("metrics") is None and not data.get("atoms"), "失败规划不能生成物理结果")
        return data
    require(data.get("status") == "modelled" and data.get("geometry_success") is True, "运动状态错误")
    metrics = data["metrics"]
    require(finite(metrics.get("transport_duration_s")) and metrics["transport_duration_s"] >= 0, "非法总时长")
    require(metrics.get("total_physical_loss_probability") is None, "总物理损失尚未建模")
    end = 0.
    for event in data["schedule"]:
        require(event["event_namespace"] == "D_local_provisional" and math.isclose(event["start_s"], end, abs_tol=1e-15), "事件必须是连续的本地候选时序")
        require(finite(event["duration_s"]) and event["duration_s"] >= 0, "非法事件时长")
        end += event["duration_s"]
    require(math.isclose(end, metrics["transport_duration_s"], abs_tol=1e-15) and math.isclose(end, data["gate_start_s"], abs_tol=1e-15), "门开始时间与时序不一致")
    seen = set()
    for atom in data["atoms"]:
        require(atom["atom_id"] not in seen and xyz(atom.get("xyz_m")) and xyz(atom.get("velocity_m_s")), "实际到达记录无效")
        seen.add(atom["atom_id"])
        require(atom.get("residual_phase_rad") is None, "相位必须保持未知")
        require(math.isclose(atom["wait_until_gate_s"] + atom["move_completed_s"], end, abs_tol=1e-15), "未计入完整等待时间")
    for record in data["retention"].values():
        rate = record["conditional_retention"]
        require(0 <= rate["successes"] <= rate["total"] <= record["draws"] and rate["total"] == record["initially_bound"], "保留率分母错误")
        expected = interval(rate["successes"], rate["total"])
        require(rate == expected, "保留率或区间与原始计数不一致")
    rate = data["retention"]["targets"]["conditional_retention"]["rate"]
    loss = metrics["model_target_transport_loss_probability"]
    require((rate is None and loss is None) or (finite(loss) and math.isclose(loss, 1-rate, abs_tol=1e-15)), "模型损失率不一致")
    pair = data["selected_pair"]
    by_id = {a["atom_id"]: a for a in data["atoms"]}
    require(pair["atoms"] == [by_id[i] for i in pair["atom_ids"]] and len(set(pair["atom_ids"])) == 2, "原子对未引用本次实际到达状态")
    require(math.isclose(pair["distance_m"], math.dist(*(a["xyz_m"] for a in pair["atoms"])), rel_tol=1e-9), "实际门距不一致")
    return data
