"""Optional C/E #13 interface. Keep D's layout, trajectory, masks and B's fitted CZ."""
import math

import numpy as np

from ...io import load, read, write


def freeze(source, target):
    if not source.is_file():
        raise FileNotFoundError(f"C/E #13 bundle missing: {source}. Use d_70s_thermal.json without C/E.")
    data = load(source)
    for name, value in data.items():
        write(target/f"{name}.json", value)
    write(target/"bundle.json", {k: k+".json" for k in data})


def prepare(root, reference):
    from ...experiment import resolve
    from ...fields import resolve_geometry
    from ...optics import bind_emitters
    from ...relay import prepare_relay

    data = load(root/"inputs/ce/bundle.json")
    power = resolve(data)
    cfg = data["experiment"]
    if not cfg["control"]["thermal_raman"]:
        raise ValueError("D C/E mode requires thermal_raman")
    duration = cfg["control"]["raman_pulse_ns"] * 1e-9
    exposure = cfg["camera"]["exposure_us"] * 1e-6
    for event in reference["control"]:
        if event["kind"] in ("h", "readout"):
            event.update(duration_s=duration if event["kind"] == "h" else exposure, source="C/E experiment")
    lifetime = cfg["camera"]["survival_lifetime_s"]
    reference["bell"]["readout_survival_per_atom"] = math.exp(-exposure/lifetime)
    geometry = resolve_geometry(bind_emitters(data["geometry"], True))
    data["geometry"] = prepare_relay(geometry, data["optics"]["relay"])
    # C/E bench powers are independent of the A trap and B two-photon pulse calibration.
    write(root/"L1/ce/power_budget.json", dict(lasers=power["lasers"], scope="C/E Raman and imaging only"))
    write(root/"L1/ce/geometry.json", data["geometry"])
    return data, (2*duration, duration)


def optical_run(root, data, physical, transport, handoff, draws, schedules, seed):
    from ...camera import Camera
    from ...fields import evaluate
    from ...optics import optical_schedule, raman_operators

    gate = read(root/"L4/gate.json")
    arrival = read(root/"L3/gate_arrival.json")
    ids = handoff["atom_ids"]
    offset = np.array(read(root/"L4/gate_channel.json")["reference_position_offset_m"])
    geometry = data["geometry"]
    fields = evaluate(root, geometry, arrival, gate, subdir="L1/ce")
    relay = data["optics"]["relay"]
    # Preserve C's fixed RF commands. Do not re-aim at the realized thermal positions.
    relay["offsets_hz"] = {i: relay["offsets_hz"][j] for i,j in zip(ids, data["gate"]["atom_ids"], strict=True)}
    cfg = data["experiment"]["camera"]
    depths = dict.fromkeys(ids, physical["trap_depth_k"])
    results = []
    for name, schedule in schedules:
        first_cz = next(e["start_s"] for e in schedule if e["kind"] == "cz")
        samples, representative, sampled = {}, {}, {}
        for event in schedule:
            if event["kind"] != "h":
                continue
            lead = first_cz - event["start_s"]
            saved = None
            if lead > 0:
                saved = next(row for row in transport["pre_cz_positions"]
                             if math.isclose(row["lead_s"], lead, abs_tol=1e-15))
            key = event["event_id"]
            samples[key], representative[key] = {}, {}
            for index, atom in enumerate(ids):
                rep = handoff["representative_atoms"][index]
                if saved is not None:
                    xy = np.asarray(saved["xy_m"])[:, saved["atom_order"].index(atom)]
                    xyz = np.column_stack((xy, np.full(len(xy), rep["xyz_m"][2]))) + offset
                    center, thermal = xyz[0], xyz[1:]
                else:
                    center = np.asarray(rep["xyz_m"]) + offset
                    thermal = np.asarray([d["atoms"][index]["xyz_m"] for d in handoff["draws"]]) + offset
                representative[key][atom] = center.tolist()
                samples[key][atom] = thermal
        events = [e for e in schedule if e["kind"] == "h"]
        optics = optical_schedule(data["optics"], geometry, events, arrival, arrival, ids,
                                  representative, samples, draws, sampled)
        angles = {k: v[1] for k,v in sampled.items()}
        directory = root/"L4" if name == "bell" else root/"L4/grover"
        write(directory/"raman_schedule.json", optics)
        np.savez_compressed(directory/"raman_thermal.npz", draw_indices=draws, atom_ids=ids,
                            event_ids=list(angles), xyz_m=np.stack([v[0] for v in sampled.values()]),
                            angle_rad=np.stack(list(angles.values())))
        # Keep Bell camera seed backwards-compatible; derive an independent deterministic seed for Grover.
        camera_seed = seed if name == "bell" else int(np.random.SeedSequence([seed, 2]).generate_state(1)[0])
        camera = Camera(cfg, geometry, fields, ids, camera_seed, depths, physical["temperature_k"])
        results.append(dict(pulses=raman_operators(optics, ids, angles), camera=camera))
    return results
