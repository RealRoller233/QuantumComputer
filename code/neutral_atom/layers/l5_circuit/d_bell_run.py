"""Run the A occupancy fixture through D transport and E's Bell measurement."""

import hashlib
import math
import tempfile
import time
from pathlib import Path

import numpy as np

from .d_measure import measure
from ...io import check, check_geometry, load, read, table, write
from ...qec import compare
from ...qec_mapping import build_mapping
from ...rydberg import error_budget_record
from .grover import control_sequence, ideal_report
from .d_candidate import bind_candidate, snapshot_candidate
from ..l3_rearrangement.a_demo import plan_input
from ..l3_rearrangement.a_adapter import FIELDS
from ..l3_rearrangement.d_to_b import export
from ..l3_rearrangement.demo import save_report
from ..l3_rearrangement.json_interface import build_output_json, create_input_json
from ..l3_rearrangement.transport import evaluate_transport
from .bell_replay import LOGICAL_ROWS, make_channels, read_channels


def map_and_decode(root, reference, channels, event, validate=False):
    directory = root / "L4"
    physics = read(directory / "rydberg_gate.json")
    if "candidate" in reference and not reference.get("thermal_70s"):
        budget = error_budget_record(physics)
        mapping = build_mapping(event, reference["candidate"]["operator"], None, budget)
        mapping["assumptions"] = [s for s in mapping["assumptions"] if "thermal" not in s]
        mapping["excluded"].append("motion dependence of the nominal 70S gate")
    else:
        budget = error_budget_record(physics, read(directory / "thermal_gate.json"))
        mapping = build_mapping(event, None, np.stack(list(channels.values())), budget)
    if not mapping["validated"]:
        raise ValueError("Pauli mapping self-check failed")
    budget["channel_mapping"] = dict(target="stim", status=mapping["status"], validated=True,
                                     conditional_on_no_leakage=True)
    write(directory / "error_budget.json", budget)
    gate = read(directory / "gate.json")
    gate["terms"] = [{k: item[k] for k in ("label", "channel", "status", "probability")}
                     for item in budget["terms"]]
    write(directory / "gate.json", gate)
    check("mapping", mapping)
    write(directory / "mapping.json", mapping)
    record = read(directory / "gate_channel.json")
    record["qec_status"] = mapping["status"]
    write(directory / "gate_channel.json", record)
    output = root / "L5"
    output.mkdir(exist_ok=True)
    noise = {"pauli2": read(directory / "mapping.json")["cx_pauli_channel_2"]}
    comparison = compare(output, reference["physics"], reference["machine"], reference["precision"], noise)
    write(output / "comparison.json", comparison)
    if validate:
        zero = root / "validation"
        zero.mkdir(exist_ok=True)
        idle_zero = dict(reference["physics"], idle_flip_rate_hz=0)
        ideal = compare(zero, idle_zero, reference["machine"], reference["precision"], {"pauli2": [0.] * 15})
        if any(r["errors"] for b in ideal["bases"].values() for r in b.values()):
            raise ValueError("zero noise validation failed")
        write(zero / "zero_noise.json", ideal)
    return mapping, comparison


def control_table(reference, source_ids, handoff):
    ref = reference["control"]
    load_event = next(event for event in ref if event["kind"] == "load")
    schedule = [dict(load_event, atom_ids=source_ids)]
    if handoff is None:
        return schedule

    load_end = load_event["start_s"] + load_event["duration_s"]
    start = load_end
    for event in handoff["schedule"]:
        if "move_index" not in event:
            continue
        if not math.isclose(start, load_end + event["start_s"], abs_tol=1e-12, rel_tol=0):
            raise ValueError("non-contiguous D movement schedule")
        schedule.append(dict(event_id=event["event_id"], kind="move", start_s=start,
                             duration_s=event["duration_s"], atom_ids=[event["atom_id"]],
                             start_xyz_m=event["start_xyz_m"], end_xyz_m=event["end_xyz_m"],
                             source="D serial transport"))
        for key in ("waypoints_xyz_m", "segment_durations_s", "segment_frames", "settle_s"):
            if key in event:
                schedule[-1][key] = event[key]
        start += event["duration_s"]

    gate_events = [event for event in ref if event["kind"] in ("h", "cz", "readout")]
    cz = next(event for event in gate_events if event["kind"] == "cz")
    if [event["kind"] for event in gate_events] != ["h", "h", "cz", "h", "readout"]:
        raise ValueError("D Bell requires the foundation H, H, CZ, H, readout schedule")
    pair = handoff["atom_ids"]
    reference_pair = reference["gate"]["atom_ids"]
    operands = dict(zip(reference_pair, pair, strict=True))
    cz_start = load_end + handoff["sample_time_s"]
    first_h_start = cz_start - sum(event["duration_s"] for event in gate_events[:2])
    if first_h_start < start:
        raise ValueError("transport hold is too short for the two pre-CZ H events")
    if first_h_start > start:
        schedule.append(dict(event_id="d-bell-hold", kind="hold", start_s=start,
                             duration_s=first_h_start - start, atom_ids=pair, source="D gate hold"))
    start = first_h_start
    for event in gate_events:
        if event is cz:
            start = cz_start
        schedule.append(dict(event, start_s=start, atom_ids=[operands[i] for i in event["atom_ids"]]))
        start += event["duration_s"]
    if len({event["event_id"] for event in schedule}) != len(schedule):
        raise ValueError("duplicate control event ID")
    return schedule


def save_inputs(root, config):
    wrapper = read(config)
    if set(wrapper) != {"d_bell"}:
        raise ValueError("D Bell bundle must contain only the d_bell block")
    options = wrapper["d_bell"]
    optional = {"allow_detours", "strategy", "device", "frames", "loading_mode", "devices", "nominal_70s",
                "thermal_70s", "temperature_override_uK", "ce_experiment", "shor21"}
    if set(options) - optional != {"reference", "occupancy", "transport", "move_duration_s"}:
        raise ValueError("D Bell requires reference, occupancy, transport and move_duration_s")
    allow_detours = options.get("allow_detours", False)
    if type(allow_detours) is not bool:
        raise ValueError("allow_detours must be a boolean")
    if "strategy" in options and "allow_detours" in options:
        raise ValueError("choose strategy or legacy allow_detours")
    if "frames" in options and options.get("device") != "SLM":
        raise ValueError("frames requires SLM")
    check("d_bell", options)
    inputs = root / "inputs"
    reference = load(config.parent / options["reference"])
    for name, record in reference.items():
        write(inputs / "reference" / f"{name}.json", record)
    write(inputs / "reference" / "bundle.json", {name: f"{name}.json" for name in reference})
    occupancy = inputs / "occupancy.json"
    source = config.parent / options["occupancy"]
    if source.is_dir():
        write(occupancy, create_input_json(source))
    else:
        occupancy.write_bytes(source.read_bytes())
    transport = read(config.parent / options["transport"])
    check("d_transport", transport)
    if "thermal_70s" in options:
        from .d_thermal import snapshot
        if "nominal_70s" in options:
            raise ValueError("choose one 70S gate model")
        options["thermal_70s"] = snapshot(config.parent, options["thermal_70s"], inputs/"thermal")
    if "ce_experiment" in options:
        from .d_optics import freeze
        freeze(config.parent / options["ce_experiment"], inputs/"ce")
        options["ce_experiment"] = "ce/bundle.json"
    if "nominal_70s" in options:
        snapshot_candidate(config.parent / options["nominal_70s"], inputs / "nominal_70s")
        options["nominal_70s"] = "nominal_70s"
    if "devices" in options:
        settings = read(config.parent / options.pop("devices"))
        name = options.get("device")
        if name not in ("AOM", "EOM"):
            raise ValueError("settling model requires AOM or EOM")
        transport["schedule"].update(
            settle_per_move_s=settings["devices"][name]["settle_us_per_move"] / 1e6,
            reference_distance_m=settings["continuous_reference_distance_um"] / 1e6)
    write(inputs / "transport.json", transport)
    write(inputs / "bundle.json", {"d_bell": dict(options, reference="reference/bundle.json",
                                                 occupancy="occupancy.json", transport="transport.json")})
    transport["schedule"]["move_duration_s"] = options["move_duration_s"]
    transport["precision"].update(transport["independent_validation"])
    return occupancy, transport, reference, options


def apply_preparation(transport, preparation):
    for target, section, name, scale in [
        ("temperature_k", "cooling", "temperature_final_uK", 1e6),
        ("trap_depth_k", "tweezer", "depth_mK", 1e3),
        ("waist_m", "tweezer", "waist_um", 1e6),
    ]:
        value = preparation[section][name]
        if type(value) not in (float, int) or not math.isfinite(value) or value <= 0:
            raise ValueError(f"invalid A parameter {section}.{name}")
        transport["physical_parameters"][target] = value / scale
        transport["parameter_sources"][target] = f"inputs/occupancy.json preparation.{section}.{name} / {scale}"


def check_selection(upstream):
    prep = upstream["preparation"]
    selected = prep.get("optimization", {}).get("selected")
    if selected is None:
        return
    machine = upstream["machine"]
    for name in ("depth_mK", "waist_um", "wavelength_nm"):
        if not (selected["tweezer_" + name] == machine["tweezer"][name] == prep["tweezer"][name]):
            raise ValueError("inconsistent A tweezer selection: " + name)
    gate = next(zone for zone in machine["zones"] if zone["name"] == "gate")
    if gate["spacing_um"] != selected["gate_spacing_um"]:
        raise ValueError("inconsistent A gate spacing")


def run(root, config, validate):
    occupancy, transport_config, reference, options = save_inputs(root, config)
    upstream = read(occupancy)
    preparation = upstream["preparation"]
    check_selection(upstream)
    apply_preparation(transport_config, preparation)
    if "temperature_override_uK" in options:
        temp = options["temperature_override_uK"]
        if type(temp) not in (int, float) or not math.isfinite(temp) or temp <= 0:
            raise ValueError("temperature_override_uK must be positive")
        transport_config["physical_parameters"]["temperature_k"] = temp / 1e6
        transport_config["parameter_sources"]["temperature_k"] = "D sensitivity run: temperature_override_uK / 1e6"
    nominal = "nominal_70s" in options
    thermal = "thermal_70s" in options
    if thermal:
        beams = reference["rydberg"]["beams"]
        bind_candidate(root/"inputs/thermal/candidate", upstream, reference)
        reference["rydberg"]["beams"] = beams
        reference["thermal_70s"] = True
    if nominal:
        bind_candidate(root / "inputs" / "nominal_70s", upstream, reference)
    ce, leads = None, ()
    if "ce_experiment" in options:
        from .d_optics import prepare
        ce, leads = prepare(root, reference)
    mode = options.get("loading_mode", "fixture")
    if mode not in ("fixture", "preloaded"):
        raise ValueError("unknown loading mode")
    if mode == "fixture" and (preparation.get("week") == 2 or not any(r["demo_input"] for r in upstream["occupancy"])):
        raise ValueError("A week 2 inputs already include loading. Use loading_mode=preloaded")
    if mode == "preloaded":
        reference["bell"] = dict(reference["bell"], load_per_atom=1.)
    device = options.get("device", "continuous")
    if device not in ("continuous", "AOM", "EOM", "SLM"):
        raise ValueError("unknown device")
    if device in ("AOM", "EOM") and "settle_per_move_s" not in transport_config["schedule"]:
        raise ValueError("device requires settling time")
    frames = options.get("frames", 128) if device == "SLM" else None
    if not {"arrival", "bell", "control", "gate", "geometry", "precision", "rydberg"} <= reference.keys():
        raise ValueError("D Bell requires a physical foundation Bell bundle")
    cz = next(e for e in reference["control"] if e["kind"] == "cz")
    if ("global_pulse" not in reference["rydberg"]
            or reference["gate"]["event_ref"] != cz["event_id"]
            or reference["gate"]["atom_ids"] != cz["atom_ids"]
            or not math.isclose(2 * reference["rydberg"]["global_pulse"]["duration_s"], cz["duration_s"], rel_tol=1e-10)
            or reference["gate"]["duration_s"] != cz["duration_s"]):
        raise ValueError("D Bell requires a global physical CZ matching the reference control table")

    geometry_report, metadata, _ = plan_input(None, input_json=occupancy,
        allow_detours=options.get("allow_detours", False), strategy=options.get("strategy"))
    if not geometry_report["success"] and geometry_report["moves"]:
        # A failed greedy search can retain candidate moves. No partial plan is executed.
        geometry_report["discarded_moves"] = geometry_report["moves"]
        geometry_report.update(moves=[], occupancy_final=geometry_report["occupancy_initial"])
        geometry_report["metrics"].update(move_count=0, total_distance_um=0., filled_target_count=0,
                                          target_filling_fraction=0.)
    geometry_report["run_id"] = "d-rearrangement"
    geometry_report["provenance"]["json_input"]["path"] = "../inputs/occupancy.json"
    directory = root / "L3"
    save_report(geometry_report, directory)
    geometry = build_output_json(geometry_report, metadata)
    write(directory / "rearrangement.json", geometry)
    write(directory / "b_geometry.json", export(directory / "rearrangement.json"))
    transport = evaluate_transport(read(directory / "rearrangement.json"), transport_config,
                                   slm_frames_per_move=frames, pulse_leads_s=leads)
    transport_path = directory / "transport.json"
    write(transport_path, transport)
    source_ids = [row["atom_id"] for row in geometry["occupancy_initial"] if row["occupied"]]
    handoff = export(transport_path) if geometry["geometry_success"] else None
    schedule = control_table(reference, source_ids, handoff)
    check("control", schedule)
    write(root / "control_table.json", schedule)
    write(root / "L2" / "preparation.json", dict(preparation, occupied_atom_ids=source_ids))
    table(root / "L2" / "occupancy_initial.csv", FIELDS, upstream["occupancy"])
    e_input = dict(source="A reservoir coordinates, um to m", atoms=[
        dict(atom_id=row["atom_id"], xyz_m=row["xyz_m"]) for row in geometry["occupancy_initial"] if row["occupied"]])
    check("preparation", e_input)
    write(root / "L2" / "e_preparation.json", e_input)
    mapping, comparison = {}, None

    pair, block, masks, gate_event = [], None, None, None
    distance, counts = None, None
    insufficient = geometry["failure_reason"] == "insufficient_atoms"
    status = "insufficient_atoms" if insufficient else "rearrangement_failed"
    if handoff is not None:
        handoff_path = directory / "bell_handoff.json"
        write(handoff_path, handoff)
        digest = hashlib.sha256(handoff_path.read_bytes()).hexdigest()
        pair, counts = handoff["atom_ids"], handoff["counts"]
        distance = transport["selected_pair"]["distance_m"]
        masks = {key: np.array([[atom[key] for atom in draw["atoms"]] for draw in handoff["draws"]])
                 for key in ("initially_bound", "retained")}
        gate_event = make_channels(root, read(handoff_path), reference, digest)
        channels = read_channels(root, handoff, digest) if gate_event else {}
        if channels:
            gate = read(root / "L4" / "gate.json")
            check_geometry(dict(preparation=e_input, arrival=read(directory / "gate_arrival.json"),
                                gate=gate, machine=reference["machine"]))
            if not math.isclose(gate["distance_m"], distance, rel_tol=1e-10):
                raise ValueError("L3 and L4 distances disagree")
            if list(channels) != np.flatnonzero(masks["retained"].all(axis=1)).tolist():
                raise ValueError("retained channel order mismatch")
            mapping, comparison = map_and_decode(root, reference, channels, gate_event, validate=validate)
        block = (np.stack([channel[LOGICAL_ROWS] for channel in channels.values()])
                 if channels else np.empty((0, 4, 4), dtype=complex))
        status = "completed" if gate_event else "skipped_no_retained_pair"

    if not gate_event:
        failed = dict(source="D selected pair", success=False, reason=geometry["failure_reason"] or status, atoms=[])
        check("arrival", failed)
        write(directory / "gate_arrival.json", failed)
    bell_data = dict(reference, gate={"atom_ids": pair}, arrival={"success": handoff is not None,
                                                                "insufficient_atoms": insufficient})
    sequence = control_sequence(schedule)
    check("control", sequence)
    write(root / "grover_control_table.json", sequence)
    bell_optics, grover_optics = {}, {}
    if ce and gate_event:
        from .d_optics import optical_run
        bell_optics, grover_optics = optical_run(
            root, ce, transport_config["physical_parameters"], transport, handoff, list(channels),
            [("bell", schedule), ("grover", sequence)], reference["precision"]["seed"])
    bell = measure(root, bell_data, read(root / "control_table.json"), None, block, masks,
                   source_atom_ids=source_ids, **bell_optics)
    grover = measure(root, bell_data, read(root / "grover_control_table.json"), None, block, masks,
                     source_atom_ids=source_ids, grover=True, **grover_optics)
    if mode == "preloaded":
        for result in (bell, grover):
            result["given_layout_success"] = result["full_success"]
            result["full_success"] = result["full_process_success_rate"] = None
    write(root / "L5" / "bell.json", bell)
    write(root / "L5" / "grover" / "ideal.json", ideal_report())
    write(root / "L5" / "grover" / "result.json", grover)
    shor21_report = None
    shor_cfg = options.get("shor21")
    if isinstance(shor_cfg, dict) and shor_cfg.get("enabled", True) and mapping:
        from .shor.apparatus_bridge import run_70s_ce_encoded_shor21

        shor21_report = run_70s_ce_encoded_shor21(
            root,
            shots=int(shor_cfg.get("shots", 200)),
            seed=int(shor_cfg.get("seed", reference["precision"]["seed"])),
            syndrome_rounds=int(shor_cfg.get("syndrome_rounds", 3)),
            loss_handling=str(shor_cfg.get("loss_handling", "depolarize_bound")),
            non_clifford_logical_error_per_round=float(
                shor_cfg.get("non_clifford_logical_error_per_round", 0.0)
            ),
        )
        write(root / "L5" / "shor" / "apparatus_encoded_shor21.json", shor21_report)
    if validate:
        if (sum(grover["terminal_counts"].values()) != grover["attempts"]
                or grover["observed_z"]["11"] != grover["terminal_counts"]["marked"]
                or (not gate_event and sum(grover["observed_z"].values()))):
            raise ValueError("inconsistent Grover accounting")
        terminals = bell["terminal_counts"]
        valid = terminals["correct_parity"] + terminals["wrong_parity"]
        if (sum(terminals.values()) != bell["attempts"] or sum(bell["observed_z"].values()) != valid
                or (not valid) != (bell["conditional_success"] is None)
                or (not gate_event and (valid or terminals["gate_leakage"] or terminals["readout_loss"]))):
            raise ValueError("D Bell terminal counts or downstream failure handling are inconsistent")

    return dict(status=status, validation="physical_validation_pending",
                **({"camera": bell_optics["camera"].report,
                    "grover_camera": grover_optics["camera"].report} if bell_optics else {}),
                **({"shor21_encoded_6logical": dict(
                    artifact="L5/shor/apparatus_encoded_shor21.json",
                    verdict=shor21_report["verdict"],
                    model_conditional_gain=shor21_report["model_conditional_gain"],
                    apparatus_can_physically_host_102_atoms=shor21_report["apparatus_can_physically_host_102_atoms"],
                    hardware_placement_status=shor21_report["hardware_placement_status"],
                    physical_qubits_bare_floor=shor21_report["resource_accounting"]["physical_qubits_bare_floor"],
                    encoded_102q_direct=shor21_report["encoded_102q"]["direct_factor_success_given_placement"],
                    bare_6q_direct=shor21_report["bare_6q"]["direct_factor_success_given_placement"],
                    shots=shor21_report["shots"],
                    seed=shor21_report["seed"],
                )} if shor21_report is not None else {}),
                scope="fixed_A_occupancy_model" if mode == "fixture" else "given_A_layout",
                device=device, strategy=geometry_report["strategy"], grover=grover,
                pulse_reference_distance_m=reference["gate"]["distance_m"],
                gate_model_source=reference["rydberg"]["source"],
                gate_mode="70S_thermal" if thermal else "70S_nominal_control" if nominal else "53S_thermal",
                reference_scope=("B thermal 70S per retained D draw, signed A rank-1 ARC interpolation." if thermal else
                                 "B nominal 70S channel reused after D retention. No motion-dependent gate or V(R)."
                                 if nominal else "B optical geometry and 53S pulse only. A candidate state and C6 not substituted."),
                temperature_to_depth_ratio=transport_config["physical_parameters"]["temperature_k"] /
                                           transport_config["physical_parameters"]["trap_depth_k"],
                transport_parameters=transport_config["physical_parameters"],
                temperature_source=transport_config["parameter_sources"]["temperature_k"],
                resource_sufficient=not insufficient,
                load_duration_source="reference control placeholder, excludes A MOT and cooling",
                qec_status=mapping.get("status", "skipped_no_gate"), comparison=comparison,
                excluded=mapping.get("excluded", []), candidate_state=upstream["machine"]["rydberg"]["state"],
                geometry_success=geometry["geometry_success"], failure_reason=geometry["failure_reason"],
                source_atom_ids=source_ids, atom_ids=pair, representative_distance_m=distance,
                gate_event_ref=gate_event, thermal_counts=counts, bell=bell,
                full_process_success_rate=bell["full_process_success_rate"],
                rydberg_state=reference["rydberg"]["states"]["rydberg"],
                loading=(dict(model="independent preparation of sites occupied in the A fixture",
                              per_source_atom=reference["bell"]["load_per_atom"],
                              acceptance="all occupied source sites in the fixed fixture must load")
                         if mode == "fixture" else dict(model="conditioned on supplied occupancy, no second loading draw",
                                                        upstream=preparation["loading"])),
                readout=(dict(source="C/E pixel camera with A depth and D transport initial temperature",
                              survival_before_imaging_heat=reference["bell"]["readout_survival_per_atom"],
                              active=bool(bell_optics)) if ce else
                         dict(survival_per_atom=reference["bell"]["readout_survival_per_atom"],
                             flip_per_atom=reference["bell"]["readout_flip_per_atom"],
                             source=reference["bell"]["source"])),
                assumptions=["The fixture geometry is planned once and reused after successful loading.",
                             "The transport gate condition is retention of the selected pair.",
                             "Each accepted load draws one saved thermal pair, including initially unbound draws.",
                             ("C/E Raman H at pulse onset, frozen after first CZ. Ideal X. C/E camera at representative sites. "
                              "CZ-only QEC excludes Raman and readout errors." if ce else
                              "Pre-CZ H operations are ideal and occur during the end of the transport hold.")],
                missing_sources=sorted(set(transport["missing_sources"] + preparation.get("missing_sources", [])
                                           + (["70S_thermal_gate", "70S_interaction_vs_distance"] if nominal else [])
                                           + ["unknown_gate_dissipation", "experimental_calibration"])))


def execute(config, out, validate=False):
    from ...runner import atomic_publish, write_run_metadata

    out = Path(out)
    if out.exists():
        raise FileExistsError(f"choose a fresh run directory: {out}")
    out.parent.mkdir(parents=True, exist_ok=True)
    start = time.monotonic()
    with tempfile.TemporaryDirectory(dir=out.parent) as temporary:
        root = Path(temporary) / "run"
        report = run(root, config, validate)
        write(root / "report.json", report)
        seed = read(root / "inputs" / "reference" / "precision.json")["seed"]
        write_run_metadata(root, start, seed)
        atomic_publish(root, out)
    return report
