from datetime import datetime, timezone
from importlib.metadata import PackageNotFoundError, version
from math import dist
from pathlib import Path
import os
import platform
import subprocess
import tempfile
import time

import numpy as np

from .bell import measure
from .experiment import resolve as resolve_experiment
from .relay import prepare_relay
from .collection import capture_response, photon_readout
from .optics import bind_emitters, optical_schedule, raman_operators
from .fields import evaluate, resolve_geometry, ray
from .io import check, check_geometry, index_atoms, load, read, table, write
from .plot import render
from .qec import compare
from .qec_mapping import build_mapping
from .rydberg import model_gate, thermal_gate, gate_channel_record, error_budget_record
from .transport import evaluate_transport
from .source import evaluate_source


def events(data):
    schedule = data["control"]
    kinds = [event["kind"] for event in schedule]
    if "bell" in data:
        if (kinds[:2] != ["load", "move"] or kinds[-1:] != ["readout"]
                or kinds.count("cz") != 1 or set(kinds[2:-1]) - {"h", "cz"}):
            raise ValueError("Bell program requires load, move, H/CZ gates and readout")
        pair = data["gate"]["atom_ids"]
        for event in schedule:
            targets = event["atom_ids"]
            if event["kind"] == "h":
                if len(targets) != 1 or targets[0] not in pair:
                    raise ValueError("invalid single-qubit target")
            elif targets != pair:
                raise ValueError("Bell reference expects the configured ordered atom pair")
    elif kinds != ["load", "move", "cz", "readout"]:
        raise ValueError("expected load, move, cz, readout in time order")
    if len({event["event_id"] for event in schedule}) != len(schedule):
        raise ValueError("duplicate event_id")
    known = {a["atom_id"] for a in data["preparation"]["atoms"]}
    end = 0.
    for event in schedule:
        targets = event["atom_ids"]
        if event["start_s"] < end or len(targets) != len(set(targets)):
            raise ValueError("overlap or duplicate event operand")
        end = event["start_s"] + event["duration_s"]
    if data["arrival"]["success"]:
        if any(set(e["atom_ids"]) - known for e in schedule):
            raise ValueError("control references unknown atom")
        gate = data["gate"]
        cz = next(event for event in schedule if event["kind"] == "cz")
        if (cz["atom_ids"] != gate["atom_ids"] or cz["duration_s"] != gate["duration_s"]
                or cz["event_id"] != gate["event_ref"]):
            raise ValueError("gate does not match control event")
        return schedule
    return schedule[:2]


def map_noise(gate):
    mapped, missing = [], []
    for term in gate["terms"]:
        p = term["probability"]
        if term["status"] in ("unknown", "unreliable") or term["channel"] != "depolarize2":
            missing.append(term)
        elif p is None:
            raise ValueError("mapped probability is missing")
        else:
            mapped.append(term)
    if len(mapped) != 1:
        raise ValueError("expected one explicit two-qubit depolarizing probability")
    return dict(event_ref=gate["event_ref"], method=gate["method"], mapped=mapped,
                excluded=missing, validated=False,
                rule="Independent DEPOLARIZE2 after each CX, equivalent to CZ under ideal local H")


def occupancy(path, atoms):
    fields = ["atom_id","x_m","y_m","z_m"]
    table(path, fields, [dict(zip(fields, [a["atom_id"], *a["xyz_m"]])) for a in atoms])


def write_run_metadata(root, start, seed):
    def git(*args):
        cmd = subprocess.run(["git", *args], capture_output=True, text=True)
        return cmd.stdout.strip() if cmd.returncode == 0 else None

    def pkg_version(name):
        try:
            return version(name)
        except PackageNotFoundError:
            return None

    status = git("status", "--porcelain")
    deps = {k: pkg_version(k) for k in [
        "stim", "pymatching", "numpy", "matplotlib", "jsonschema", "scipy",
        "ARC-Alkali-Rydberg-Calculator",
    ]}
    write(root / "run.json", dict(
        commit=git("rev-parse", "HEAD"),
        dirty=bool(status) if status is not None else None,
        finished_utc=datetime.now(timezone.utc).isoformat(),
        elapsed_s=time.monotonic() - start,
        platform=platform.platform(),
        python=platform.python_version(),
        seed=seed,
        dependencies=deps,
    ))


def atomic_publish(root, out):
    # Windows scanners can briefly hold newly written run directories open.
    for attempt in range(20):
        try:
            root.rename(out)
            break
        except PermissionError:
            if os.name != "nt" or attempt == 19:
                raise
            time.sleep(0.05)


def execute(config, out, validate=False):
    if "d_bell" in read(config):
        from .layers.l5_circuit.d_bell_run import execute as execute_d_bell

        return execute_d_bell(config, out, validate=validate)
    data = load(config)
    check_geometry(data)
    if "optics" in data and not {"bell", "geometry", "rydberg"} <= data.keys():
        raise ValueError("optics requires a physical Bell scenario")
    if "traps" in data.get("optics", {}) and "transport" not in data:
        raise ValueError("trap bindings require transport")
    if "mot_response" in data.get("optics", {}) and "source" not in data:
        raise ValueError("MOT response requires a source")
    if "rydberg" in data and not {"geometry","bell"} <= data.keys():
        raise ValueError("physical gate requires geometry and Bell inputs")
    if "transport" in data and "rydberg" not in data:
        raise ValueError("transport reference requires the physical gate scenario")
    if "source" in data and ("bell" not in data or "table" not in data.get("geometry",{})):
        raise ValueError("cold source model requires the bench and Bell scenario")
    if (data.get("transport",{}).get("thermal",{}).get("use_for_bell")
            and "global_pulse" not in data.get("rydberg",{})):
        raise ValueError("per-attempt thermal transport requires the global physical gate")
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    if out.exists():
        raise FileExistsError(f"choose a fresh run directory: {out}")
    start = time.monotonic()
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        root = Path(tmp)/"run"
        for key, value in data.items():
            write(root/"inputs"/(key+".json"),value)
        write(root/"inputs"/"bundle.json",{key:key+".json" for key in data})
        experiment = None
        if "experiment" in data:
            experiment = resolve_experiment(data)
            write(root/"L1"/"power_budget.json",experiment)
        if "geometry" in data:
            if "optics" in data:
                data["geometry"] = bind_emitters(data["geometry"], "relay" in data["optics"])
            data["geometry"] = resolve_geometry(data["geometry"])
            if "relay" in data.get("optics", {}):
                data["geometry"] = prepare_relay(data["geometry"], data["optics"]["relay"])
            write(root/"L1"/"resolved_geometry.json",data["geometry"])
        write(root/"L1"/"field.json",data["field"])
        write(root/"L2"/"preparation.json",data["preparation"])
        prepared = read(root/"L2"/"preparation.json")["atoms"]
        occupancy(root/"L2"/"occupancy_initial.csv", prepared)
        schedule = events(data)
        write(root/"control_table.json", schedule)
        arrival = data["arrival"]
        write(root/"L3"/"arrival.json",arrival)
        occupancy(root/"L3"/"occupancy_final.csv", arrival["atoms"])
        initial = {a["atom_id"]: a["xyz_m"] for a in prepared}
        moves = [dict(event_ref=schedule[1]["event_id"],atom_id=a["atom_id"],
                      start_xyz_m=initial[a["atom_id"]],end_xyz_m=a["xyz_m"]) for a in arrival["atoms"]]
        table(root/"L3"/"moves.csv", ["event_ref","atom_id","start_xyz_m","end_xyz_m"], moves)
        report = dict(run_id=out.name, validation="physical_validation_pending",
                      scope="demo_inputs", full_process_success_rate=None,
                      readout=dict(state=None,loss=None,status="unknown"))
        if experiment:
            report["experiment"] = experiment
        gate = data["gate"]
        thermal_states = {}
        thermal_raman = experiment and data["experiment"]["control"].get("thermal_raman", False)
        pulse_samples = {} if thermal_raman else None
        if "transport" in data and arrival["success"]:
            arrival, report["transport"], thermal_states = evaluate_transport(root,data,schedule,pulse_samples)
            actual = index_atoms(arrival)
            gate = dict(gate,nominal_distance_m=gate["distance_m"],
                        distance_m=dist(*(actual[i]["xyz_m"] for i in gate["atom_ids"])))
            write(root/"L3"/"gate_arrival.json",arrival)
            occupancy(root/"L3"/"occupancy_gate.csv",arrival["atoms"])
        if "geometry" in data:
            geometry = data["geometry"]
            aod = report.get("transport",{}).get("aod")
            if aod is not None:
                active = [site for site in aod["endpoints"].values() if any(site["offsets_hz"])]
                if active:
                    geometry = geometry_at_aod_endpoint(geometry,data["transport"]["beam_id"],active[0])
                    write(root/"L1"/"gate_geometry.json",geometry)
            report["fields"] = evaluate(root, geometry, arrival, gate)
        p = None
        block = None
        transport_draws = None
        if arrival["success"] and "rydberg" in data:
            write(root/"L4"/"gate.json",gate)
            block, nominal_channel, physics_gate = model_gate(data["rydberg"], report["fields"], gate, arrival)
            write(root/"L4"/"rydberg_gate.json",physics_gate)
            averaged = None
            thermal_channels = None
            thermal_draws = None
            if "global_pulse" in data["rydberg"] and thermal_states:
                block, thermal_channels, averaged = thermal_gate(data["rydberg"],geometry,
                                               report["fields"],gate,thermal_states)
                retained_mask = np.logical_and.reduce([thermal_states[i][2] for i in gate["atom_ids"]])
                thermal_draws = np.flatnonzero(retained_mask).tolist()
                write(root/"L4"/"thermal_gate.json",averaged)
                report["thermal_gate"] = averaged
                if data["transport"]["thermal"].get("use_for_bell"):
                    ids = gate["atom_ids"]
                    retained = np.column_stack([thermal_states[i][2] for i in ids])
                    initial_bound = np.column_stack([thermal_states[i][3] for i in ids])
                    transport_draws = dict(retained=retained,initially_bound=initial_bound)
                    report["transport_for_bell"] = dict(
                        initially_bound_pairs=int(initial_bound.all(axis=1).sum()),
                        gate_bound_pairs=int(retained.all(axis=1).sum()),
                        method="resample bound initial pairs; propagate each retained pair's own gate")
                elif not len(block):
                    raise ValueError("no bound thermal pair available for gate averaging")
            budget = error_budget_record(physics_gate,averaged)
            gate = dict(gate,terms=[{key:term[key] for key in ("label","channel","status","probability")}
                                    for term in budget["terms"]])
            write(root/"L4"/"gate.json",gate)
            write(root/"L4"/"error_budget.json",budget)
            channels = gate_channel_record(gate["event_ref"],nominal_channel,thermal_channels,thermal_draws)
            write(root/"L4"/"gate_channel.json",channels)
            if thermal_channels is not None:
                np.savez_compressed(root/"L4"/"thermal_channels.npz",kraus=thermal_channels,
                                    draw_indices=np.asarray(thermal_draws,dtype=int))
            mapping = build_mapping(gate["event_ref"],nominal_channel,thermal_channels,budget)
            budget["channel_mapping"] = dict(target="stim",status=mapping["status"],
                                             validated=mapping["validated"],
                                             conditional_on_no_leakage=True)
            write(root/"L4"/"error_budget.json",budget)
            write(root/"L4"/"mapping.json",mapping)
            l5 = root/"L5"
            l5.mkdir(exist_ok=True)
            gate_noise = {"pauli2":mapping["cx_pauli_channel_2"]}
            comparison = compare(l5,data["physics"],data["machine"],data["precision"],gate_noise)
            write(l5/"comparison.json",comparison)
            if validate:
                zero = root/"validation"
                zero.mkdir()
                idle_zero = dict(data["physics"],idle_flip_rate_hz=0)
                ideal = compare(zero,idle_zero,data["machine"],data["precision"],{"pauli2":[0.]*15})
                if any(r["errors"] for b in ideal["bases"].values() for r in b.values()):
                    raise ValueError("zero noise validation failed")
                write(zero/"zero_noise.json",ideal)
            report.update(status="completed",scope="configured_physics_reference",
                          error_budget=budget,comparison=comparison,excluded=mapping["excluded"],
                          qec_mapping={key:mapping[key] for key in
                                       ("status","validated","conditional_on_no_leakage",
                                        "survival_probability","leakage_probability_excluded",
                                        "full_process_qec_status","integration_review")},
                          gate_channel_completeness_max_error=channels["nominal"]["completeness_max_error"],
                          qec_status=mapping["status"])
        elif arrival["success"]:
            write(root/"L4"/"gate.json",data["gate"])
            mapping = map_noise(read(root/"L4"/"gate.json"))
            write(root/"L4"/"mapping.json", mapping)
            l5 = root/"L5"
            l5.mkdir()
            p = read(root/"L4"/"mapping.json")["mapped"][0]["probability"]
            result = compare(l5,data["physics"],data["machine"],data["precision"],p)
            write(l5/"comparison.json",result)
            report.update(status="completed",comparison=read(l5/"comparison.json"),
                          excluded=mapping["excluded"])
            if validate:
                zero = root/"validation"
                zero.mkdir()
                model = dict(data["physics"], idle_flip_rate_hz=0)
                ideal = compare(zero,model,data["machine"],data["precision"],0)
                if any(r["errors"] for b in ideal["bases"].values() for r in b.values()):
                    raise ValueError("zero noise validation failed")
                write(zero/"zero_noise.json", ideal)
        else:
            report.update(status="rearrangement_failed",reason=arrival["reason"])
        if "source" in data:
            source = data["source"]
            if "mot_response" in data.get("optics", {}):
                response = capture_response(data["optics"]["mot_response"], report["fields"], source)
                report["mot_response"] = response
                write(root/"L2"/"mot_response.json",response)
                source = dict(source,capture_speed_m_s=response["capture_speed_m_s"])
            loading = evaluate_source(root,source,data["geometry"],schedule,data["precision"]["seed"])
            if experiment:
                from scipy.special import gammainc
                temp = data["experiment"]["traps"]["capture_temperature_uk"]*1e-6
                # 3D Maxwell kinetic energy CDF at the trap center, conditional on supply.
                supply = loading["applied_load_per_atom"]
                capture = {a:float(gammainc(1.5,data["trap_models"][b]["depth_k"]/temp))
                           for a,b in data["optics"]["traps"].items()}
                loading.update(source_probability=supply, capture_given_supply=capture,
                               applied_load_per_atom=[supply*capture[i] for i in gate["atom_ids"]],
                               atom_ids=gate["atom_ids"])
                write(root/"L2"/"source_loading.json",loading)
            report["source_loading"] = loading
            data = dict(data,bell=dict(data["bell"],load_per_atom=loading["applied_load_per_atom"]))
        if "bell" in data:
            pulses = None
            if "optics" in data:
                draws = thermal_draws if transport_draws is not None and pulse_samples else None
                sampled = {}
                optics = optical_schedule(data["optics"], geometry, schedule, data["arrival"],
                                          arrival, gate["atom_ids"],
                                          report.get("transport", {}).get("pulse_positions_m"), pulse_samples, draws, sampled)
                angles = None
                if draws:
                    angles = {key: value[1] for key,value in sampled.items()}
                    optics["thermal_pairs"] = len(draws)
                    np.savez_compressed(root/"L4"/"raman_thermal.npz", draw_indices=draws,
                                        atom_ids=gate["atom_ids"], event_ids=list(angles),
                                        xyz_m=np.stack([v[0] for v in sampled.values()]),
                                        angle_rad=np.stack(list(angles.values())))
                write(root/"L1"/"optical_schedule.json", optics)
                report["optics"] = optics
                pulses = raman_operators(optics, gate["atom_ids"], angles)
            if arrival["success"] and "detection" in data.get("optics", {}):
                detector = photon_readout(data["optics"]["detection"],geometry,report["fields"],
                                          schedule[-1],gate["atom_ids"])
                write(root/"L5"/"detector.json",detector)
                report["detector"] = detector
                data["detector"] = detector
            camera = None
            if experiment and arrival["success"]:
                from .camera import Camera
                cfg = data["experiment"]["camera"]
                depths = {i:site["depth_k"] for i,site in report["transport"]["atoms"].items()}
                camera = Camera(cfg, geometry, report["fields"], gate["atom_ids"],
                                data["precision"]["seed"], depths,data["transport"]["thermal"]["temperature_k"])
                data["bell"]["readout_survival_per_atom"] = float(np.exp(
                    -schedule[-1]["duration_s"]/cfg["survival_lifetime_s"]))
                data["bell"]["source"] = "pixel readout with exponential retention"
            bell = measure(root, data, schedule, p, block, transport_draws, pulses, camera)
            if camera is not None:
                camera.save(root/"L5")
                report["camera"] = camera.report
            write(root/"L5"/"bell.json", bell)
            report.update(bell=bell, full_process_success_rate=bell["full_process_success_rate"],
                          readout=dict(model={k:v for k,v in data["bell"].items()
                                               if (transport_draws is None or k != "transport_survival_per_atom")
                                               and (("detector" not in data and camera is None) or k != "readout_flip_per_atom")},
                                       observed_z=bell["observed_z"],
                                       loss_count=bell["terminal_counts"]["readout_loss"]))
        write(root/"report.json", report)
        if data["output"]["plot"]:
            render(root)
        write_run_metadata(root, start, data["precision"]["seed"])
        atomic_publish(root, out)
    return report


def geometry_at_aod_endpoint(geometry, beam_id, endpoint):
    """Translate the paraxial sample axis through the commanded focal point."""
    updated = []
    for beam in geometry["beams"]:
        if beam["id"] == beam_id:
            if beam["mirrors"]:
                raise ValueError("endpoint field reference requires an unfolded moving beam")
            vertices,direction = ray(beam)
            waist = vertices[-1]+direction*beam["waist_distance_m"]
            offset = np.asarray(endpoint["commanded_xyz_m"])-waist
            if abs(offset @ direction)>1e-10:
                raise ValueError("AOD endpoint is outside the nominal focal plane")
            beam = dict(beam,launch_m=(np.asarray(beam["launch_m"])+offset).tolist())
        updated.append(beam)
    return dict(geometry,beams=updated)
