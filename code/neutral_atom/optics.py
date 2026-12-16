"""Event-resolved optical controls for the two-site bench (SI units)."""
import numpy as np

from .fields import irradiance, ray
from .io import index_atoms
from .relay import trace_relay


def bind_emitters(geometry, relay=False):
    """C bench places output ports at the component centers."""
    ports = {"local_raman": "Local Raman AOD", "static_slm": "SLM"}
    if relay:
        del ports["local_raman"]
    beams = [dict(b, launch_component=ports[b["id"]]) if b["id"] in ports else b
             for b in geometry["beams"]]
    return dict(geometry, beams=beams)


def optical_schedule(config, geometry, schedule, nominal, actual, ids, pulse_positions=None, samples=None, draws=None, sampled=None):
    """Use an RF-traced relay or the baseline nominal displacement, without feedback."""
    beams = {b["id"]: b for b in geometry["beams"]}
    if not {"local_raman", "global_raman"} <= beams.keys():
        raise ValueError("optics requires both Raman beams")
    relay = config.get("relay")
    if relay and set(relay["offsets_hz"]) != set(ids):
        raise ValueError("Raman RF commands must match gate atoms")
    paths = {name: ray(beams[name]) for name in ("global_raman", "local_raman")
             if not (relay and name == "local_raman")}
    commands = index_atoms(nominal)
    sites = index_atoms(actual)
    points = np.asarray([sites[i]["xyz_m"] for i in ids]) if actual["success"] else None
    records = []
    for event in schedule:
        kind = event["kind"]
        roles = {"load": ["mot"], "move": ["tweezer_demo"], "h": ["raman"],
                 "cz": ["rydberg_demo"], "readout": ["imaging"]}[kind]
        row = dict(event, active_beams=[k for k,b in beams.items() if b["role"] in roles])
        records.append(row)
        if kind != "h":
            continue
        if pulse_positions:
            points = np.asarray([pulse_positions[event["event_id"]][i] for i in ids])
        if samples is not None and draws:
            batch = np.stack([samples[event["event_id"]][i][draws] for i in ids], axis=1)
            points = np.vstack([points[:len(ids)], batch.reshape(-1,3)])
        target = event["atom_ids"][0]
        power = {}
        if relay:
            path = trace_relay(geometry, relay, relay["offsets_hz"][target])
            row.update(relay=path, waist_xyz_m=path["waist_xyz_m"])
            power["local_raman"] = irradiance(points, np.asarray(path["surfaces"][-1]["xyz_m"]),
                                                np.asarray(path["final_direction"]), path)
        else:
            offset = np.array(commands[target]["xyz_m"], dtype=float) - config["address_origin_m"]
            local_axis = paths["local_raman"][1]
            offset -= (offset @ local_axis) * local_axis
        for name, (vertices, axis) in paths.items():
            b = beams[name]
            origin = vertices[-1]
            if name == "local_raman":
                origin = origin + offset
                row["waist_xyz_m"] = (origin + b["waist_distance_m"] * axis).tolist()
            power[name] = irradiance(points, origin, axis, b)
        scale = np.sqrt((power["global_raman"] / config["global_ref_w_m2"]) *
                        (power["local_raman"] / config["local_ref_w_m2"]))
        omega = np.pi / (2 * config["pi_half_time_s"]) * scale
        row["sites"] = {
            atom: dict(xyz_m=points[j].tolist(), global_w_m2=float(power["global_raman"][j]),
                       local_w_m2=float(power["local_raman"][j]), omega_rad_s=float(omega[j]),
                       angle_rad=float(omega[j] * event["duration_s"]))
            for j, atom in enumerate(ids)}
        if samples is not None and draws:
            angles = omega[len(ids):].reshape(-1,len(ids))*event["duration_s"]
            sampled[event["event_id"]] = (batch, angles)
            for j, atom in enumerate(ids):
                row["sites"][atom].update(mean_angle_rad=float(angles[:,j].mean()),
                                          std_angle_rad=float(angles[:,j].std()))
    return dict(model="resonant Raman Ry with virtual target Z",
                positions="pulse onset, frozen after CZ start" if pulse_positions else "fixed CZ positions",
                validation="physical_validation_pending", events=records)


def raman_operators(record, ids, thermal_angles=None):
    """H = Ry(pi/2) Z. Spectators see only the residual drive."""
    operators = {}
    for event in record["events"]:
        if event["kind"] != "h":
            continue
        factors = []
        for j,atom in enumerate(ids):
            half = (event["sites"][atom]["angle_rad"] if thermal_angles is None else
                    thermal_angles[event["event_id"]][:,j]) / 2
            c, s = np.cos(half), np.sin(half)
            rotation = np.moveaxis(np.array([[c, -s], [s, c]]), (0,1), (-2,-1))
            if atom in event["atom_ids"]:
                rotation = rotation @ np.diag([1., -1.])
            factors.append(rotation)
        operators[event["event_id"]] = (np.kron(*factors) if thermal_angles is None else
            np.einsum("nij,nkl->nikjl", *factors).reshape(-1,4,4))
    return operators
