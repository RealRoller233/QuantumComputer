"""Fit a nominal 70S global two-pulse CZ candidate and evaluate thermal handoffs."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from .fields import irradiance, ray, resolve_geometry
from .global_gate import gate_metrics, propagate_full
from .io import read
from .rydberg import LOGICAL, error_budget_record, expand_logical_correction, gate_channel_record

CZ = np.diag([1., 1., 1., -1.])


def corrected_global(blockade_ratio, area, detuning_ratio, phase_jump):
    full = propagate_full(np.ones(2), blockade_ratio, np.full(2, detuning_ratio), area, phase_jump)
    raw = full[np.ix_(LOGICAL, LOGICAL)]
    phi = -np.angle(raw[1, 1])
    phases = np.array([0., phi, phi, 2*phi])
    correction = np.diag(np.exp(1j*phases))
    return expand_logical_correction(correction)@full, phases


def propagate_candidate(fit, interaction_multiplier=1.):
    pulse = fit["pulse"]
    full = propagate_full(np.ones(2), fit["interaction"]["v_over_omega"]*interaction_multiplier,
                          np.full(2, pulse["detuning_over_omega"]), pulse["area_rad"],
                          pulse["phase_jump_rad"])
    correction = np.diag(np.exp(1j*np.asarray(pulse["local_phase_correction_rad"])))
    return expand_logical_correction(correction)@full


def candidate_records(fit):
    full = propagate_candidate(fit)
    strong = propagate_candidate(fit, 1e6)
    block = full[np.ix_(LOGICAL, LOGICAL)]
    isometry = full[:, LOGICAL]
    omega = 2*np.pi*fit["omega_rabi_Hz"]
    pulse = fit["pulse"]
    physics = dict(
        model="coherent 70S direct-detuning numerical candidate",
        source="ARC direct detuning at 3.6 um; symmetric global square pulses",
        validation="physical_validation_pending",
        states=fit["states"],
        event_ref="cz-70s-candidate",
        distance_m=fit["distance_m"],
        rabi_rad_s=[omega, omega],
        effective_detuning_rad_s=[pulse["detuning_rad_s"]]*2,
        interaction_rad_s=2*np.pi*fit["interaction"]["detuning_GHz"]*1e9,
        pulse_durations_s=[pulse["duration_s"]]*2,
        metrics=gate_metrics(block),
        leakage_by_logical_input=np.clip(1-np.sum(abs(block)**2, axis=0), 0, 1).tolist(),
        channel_completeness_max_error=float(np.max(abs(isometry.conj().T@isometry-np.eye(4)))),
        finite_blockade_counterfactual=dict(
            method="same candidate pulse with interaction multiplied by 1e6; not reoptimized",
            metrics=gate_metrics(strong[np.ix_(LOGICAL, LOGICAL)])),
        logical_block_real=block.real.tolist(),
        logical_block_imag=block.imag.tolist(),
        addressing=dict(model="simultaneous global drive", **pulse))
    channel = gate_channel_record(physics["event_ref"], isometry)
    budget = error_budget_record(physics)
    return physics, channel, budget


def fit_candidate(arc, preparation, reference):
    direct = next(row for row in arc["direct_blockade"] if row["R_um"] == 3.6)
    omega_hz = preparation["rydberg"]["omega_rabi_Hz"]
    reference_omega = reference["reference_omega_rad_s"]
    reference_pulse = reference["global_pulse"]
    initial = np.array([reference_omega*reference_pulse["duration_s"],
                        reference["detuning_rad_s"]/reference_omega,
                        reference_pulse["phase_jump_rad"]])

    def residual(parameters):
        area, detuning_ratio, phase_jump = parameters
        full, _ = corrected_global(direct["v_over_omega"], area, detuning_ratio, phase_jump)
        delta = full[np.ix_(LOGICAL, LOGICAL)]-CZ
        return np.concatenate([delta.real.ravel(), delta.imag.ravel()])

    result = least_squares(residual, initial, bounds=([.01, -5., -2*np.pi], [10., 5., 2*np.pi]),
                           xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=5000,
                           x_scale=np.array([4., 1., 2.]))
    if not result.success:
        raise RuntimeError(f"70S pulse fit failed: {result.message}")
    area, detuning_ratio, phase_jump = result.x
    _, phases = corrected_global(direct["v_over_omega"], area, detuning_ratio, phase_jump)
    omega = 2*np.pi*omega_hz
    duration = area/omega
    fit = dict(
        schema="neutral_atom/rydberg-70s-candidate-fit-v1",
        validation="physical_validation_pending",
        states=dict(zero="5S1/2 F=1 mF=0", one="5S1/2 F=2 mF=0",
                    intermediate="6P3/2 effective eliminated manifold", rydberg="70S1/2"),
        distance_m=direct["R_um"]*1e-6,
        omega_rabi_Hz=omega_hz,
        interaction=dict(detuning_GHz=direct["detuning_GHz"],
                         v_over_omega=direct["v_over_omega"],
                         pair_state_weight=direct["pair_state_weight"],
                         sign_assumption="positive effective interaction in the nine-state Hamiltonian"),
        pulse=dict(area_rad=float(area), detuning_over_omega=float(detuning_ratio),
                   detuning_rad_s=float(detuning_ratio*omega), duration_s=float(duration),
                   total_duration_s=float(2*duration), phase_jump_rad=float(phase_jump),
                   local_phase_correction_rad=phases.tolist()),
        optimizer=dict(method="scipy least_squares on the phase-corrected 4x4 logical block",
                       initial=initial.tolist(), cost=float(result.cost),
                       optimality=float(result.optimality), nfev=result.nfev),
        limitations=["nominal direct ARC point only; no thermal ensemble or multichannel potential",
                     "pair-state weight is not a loss probability or gate error",
                     "no intermediate-state scattering, spontaneous decay or laser noise",
                     "numerical candidate only; experimental and independent physical validation remain pending"])
    return fit, *candidate_records(fit)


def propagate_sample(fit, rabi, interaction, detuning):
    pulse = fit["pulse"]
    full = propagate_full(np.asarray(rabi, dtype=float), float(interaction),
                          np.asarray(detuning, dtype=float), pulse["duration_s"],
                          pulse["phase_jump_rad"])
    correction = np.diag(np.exp(1j*np.asarray(pulse["local_phase_correction_rad"])))
    return expand_logical_correction(correction)@full


def read_rows(path):
    with Path(path).open(encoding="utf-8", newline="") as file:
        return list(csv.DictReader(file))


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False)+"\n",
                    encoding="utf-8", newline="\n")


def xyz(value, label):
    array = np.asarray(value, dtype=float)
    if array.shape != (3,) or not np.isfinite(array).all():
        raise ValueError(f"{label} must be a finite three-vector")
    return array


def thermal_candidate(fit, handoff, interaction_rows, direct_rows, reference,
                      geometry, reference_arrival):
    if (handoff.get("schema_version") != "neutral_atom/d-bell-handoff-v1"
            or handoff.get("basis_order") != ["00", "01", "10", "11"]
            or handoff.get("coordinate_unit") != "m"
            or handoff.get("phase_model") != "not_computed"):
        raise ValueError("unsupported 70S thermal handoff")
    ids = handoff["atom_ids"]
    draws = handoff["draws"]
    if len(ids) != 2 or len(set(ids)) != 2:
        raise ValueError("70S thermal gate requires two ordered atom IDs")
    rows_by_id = {}
    for row in interaction_rows:
        draw_id = int(row["draw_id"])
        if draw_id in rows_by_id:
            raise ValueError("duplicate interaction draw_id")
        rows_by_id[draw_id] = row
    if set(rows_by_id) != {draw["draw_id"] for draw in draws}:
        raise ValueError("interaction table and handoff draw IDs differ")
    nominal_radius = fit["distance_m"]*1e6
    nominal_interaction = 2*np.pi*fit["interaction"]["detuning_GHz"]*1e9
    nominal_rows = [row for row in direct_rows
                    if math.isclose(float(row["R_um"]), nominal_radius, abs_tol=1e-12)]
    if (len(nominal_rows) != 1
            or not math.isclose(float(nominal_rows[0]["V1_over_hbar_rad_s"]),
                                nominal_interaction, rel_tol=1e-10)):
        raise ValueError("direct ARC table does not match the fitted nominal interaction")

    positions = []
    velocities = []
    interactions = []
    draw_ids = []
    initially_bound_pairs = 0
    for expected_id, draw in enumerate(draws):
        if draw["draw_id"] != expected_id:
            raise ValueError("handoff draw IDs must be contiguous and ordered")
        atoms = draw["atoms"]
        if [atom["atom_id"] for atom in atoms] != ids:
            raise ValueError("handoff atom order differs from atom_ids")
        for atom in atoms:
            xyz(atom["xyz_m"], "atom position")
            xyz(atom["velocity_m_s"], "atom velocity")
            if atom.get("residual_phase_rad") is not None:
                raise ValueError("70S thermal gate cannot consume an unknown residual phase")
            if type(atom["initially_bound"]) is not bool or type(atom["retained"]) is not bool:
                raise ValueError("thermal masks must be JSON booleans")
        bound = all(atom["initially_bound"] for atom in atoms)
        retained = all(atom["retained"] for atom in atoms)
        if retained and not bound:
            raise ValueError("a retained pair must be initially bound")
        initially_bound_pairs += int(bound)
        row = rows_by_id[expected_id]
        if ([row["atom_0"], row["atom_1"]] != ids
                or bool(int(row["both_initially_bound"])) != bound
                or bool(int(row["both_retained"])) != retained):
            raise ValueError("interaction table does not match handoff masks or atom order")
        if not retained:
            continue
        pair_positions = np.array([xyz(atom["xyz_m"], "atom position") for atom in atoms])
        radius = float(np.linalg.norm(pair_positions[1]-pair_positions[0]))*1e6
        interaction = float(row["V1_over_hbar_rad_s"])
        if (not math.isclose(radius, float(row["R_um"]), rel_tol=1e-10, abs_tol=1e-12)
                or not math.isfinite(interaction) or interaction <= 0):
            raise ValueError("invalid retained ARC interaction row")
        positions.append(pair_positions)
        velocities.append(np.array([xyz(atom["velocity_m_s"], "atom velocity") for atom in atoms]))
        interactions.append(interaction)
        draw_ids.append(expected_id)
    counts = dict(draws=len(draws), initially_bound_pairs=initially_bound_pairs,
                  retained_pairs=len(draw_ids))
    if handoff["counts"] != counts:
        raise ValueError("handoff counts do not match its thermal masks")
    if not draw_ids:
        raise ValueError("no retained pair available for 70S thermal gate")

    representative = {atom["atom_id"]: atom for atom in handoff["representative_atoms"]}
    if set(representative) != set(ids):
        raise ValueError("representative atoms do not match the gate operands")
    centers = np.array([xyz(representative[atom_id]["trap_center_xyz_m"], "trap center")
                        for atom_id in ids])
    reference_atoms = reference_arrival["atoms"]
    if len(reference_atoms) != 2:
        raise ValueError("reference arrival must contain the two optical-frame reference atoms")
    reference_midpoint = np.mean([xyz(atom["xyz_m"], "reference position")
                                  for atom in reference_atoms], axis=0)
    offset = reference_midpoint-np.mean(centers, axis=0)
    aligned_centers = centers+offset
    positions = np.asarray(positions)
    aligned_positions = positions+offset
    velocities = np.asarray(velocities)
    interactions = np.asarray(interactions)

    geometry = resolve_geometry(geometry)
    beam_names = reference["beams"]
    if len(beam_names) != 2:
        raise ValueError("70S two-photon drive requires exactly two beams")
    beams = {beam["id"]: beam for beam in geometry["beams"]}
    intensity_ratio = np.ones(positions.shape[:2])
    sampled_irradiance = np.empty((*positions.shape[:2], 2))
    center_irradiance = np.empty((2, 2))
    wavevector = np.zeros(3)
    for beam_index, name in enumerate(beam_names):
        vertices, direction = ray(beams[name])
        origin = vertices[-1]
        center_values = irradiance(aligned_centers, origin, direction, beams[name])
        if np.any(~np.isfinite(center_values)) or np.any(center_values <= 0):
            raise ValueError("nominal trap center lies outside a Rydberg beam")
        sample_values = irradiance(aligned_positions.reshape(-1, 3), origin, direction,
                                   beams[name]).reshape(positions.shape[:2])
        if np.any(~np.isfinite(sample_values)) or np.any(sample_values < 0):
            raise ValueError("invalid thermal beam irradiance")
        intensity_ratio *= sample_values/center_values[None, :]
        sampled_irradiance[:, :, beam_index] = sample_values
        center_irradiance[:, beam_index] = center_values
        wavevector += 2*np.pi*direction/beams[name]["wavelength_m"]

    omega = 2*np.pi*fit["omega_rabi_Hz"]
    rabi = omega*np.sqrt(intensity_ratio)
    doppler = velocities@wavevector
    detuning = fit["pulse"]["detuning_rad_s"]-doppler
    nominal_sample = propagate_sample(fit, np.full(2, omega), nominal_interaction,
                                      np.full(2, fit["pulse"]["detuning_rad_s"]))[:, LOGICAL]
    nominal_regression = float(np.max(abs(nominal_sample-propagate_candidate(fit)[:, LOGICAL])))
    if nominal_regression > 1e-12:
        raise ValueError("dimensionful 70S propagation fails nominal regression")

    channels = []
    per_sample = []
    per_draw = []
    for index, draw_id in enumerate(draw_ids):
        full = propagate_sample(fit, rabi[index], interactions[index], detuning[index])
        channel = full[:, LOGICAL]
        block = full[np.ix_(LOGICAL, LOGICAL)]
        metrics = gate_metrics(block)
        completeness = float(np.max(abs(channel.conj().T@channel-np.eye(4))))
        channels.append(channel)
        per_sample.append(metrics)
        per_draw.append(dict(
            draw_id=draw_id,
            R_um=float(rows_by_id[draw_id]["R_um"]),
            interaction_rad_s=float(interactions[index]),
            rabi_0_rad_s=float(rabi[index, 0]),
            rabi_1_rad_s=float(rabi[index, 1]),
            doppler_0_rad_s=float(doppler[index, 0]),
            doppler_1_rad_s=float(doppler[index, 1]),
            effective_detuning_0_rad_s=float(detuning[index, 0]),
            effective_detuning_1_rad_s=float(detuning[index, 1]),
            irradiance_0_blue_w_m2=float(sampled_irradiance[index, 0, 0]),
            irradiance_0_infrared_w_m2=float(sampled_irradiance[index, 0, 1]),
            irradiance_1_blue_w_m2=float(sampled_irradiance[index, 1, 0]),
            irradiance_1_infrared_w_m2=float(sampled_irradiance[index, 1, 1]),
            channel_completeness_max_error=completeness,
            **{key: float(value) for key, value in metrics.items()},
        ))
    channels = np.asarray(channels)
    averages = {key: float(np.mean([sample[key] for sample in per_sample]))
                for key in per_sample[0]}
    infidelities = np.array([sample["cz_average_state_infidelity_including_leakage"]
                             for sample in per_sample])
    leakage = np.array([sample["mean_leakage_probability"] for sample in per_sample])
    distances = np.linalg.norm(positions[:, 1]-positions[:, 0], axis=1)
    completeness = max(float(np.max(abs(channel.conj().T@channel-np.eye(4))))
                       for channel in channels)
    summary = dict(
        schema="neutral_atom/b-w2-70s-thermal-gate-v1",
        event_ref="cz-70s-candidate",
        status="modelled",
        validation="physical_validation_pending",
        atom_ids=ids,
        thermal_pairs=len(draws),
        initially_bound_pairs=initially_bound_pairs,
        retained_pairs=len(draw_ids),
        initially_unbound_pairs=len(draws)-initially_bound_pairs,
        transport_loss_pairs=initially_bound_pairs-len(draw_ids),
        seed=handoff["seed"],
        sample_time_s=handoff["sample_time_s"],
        temperature_k=handoff["temperature_k"],
        metrics=averages,
        average_state_infidelity_std=float(np.std(infidelities)),
        average_state_infidelity_range=[float(np.min(infidelities)), float(np.max(infidelities))],
        mean_leakage_probability_range=[float(np.min(leakage)), float(np.max(leakage))],
        channel_completeness_max_error=completeness,
        nominal_regression_max_error=nominal_regression,
        distance_range_m=[float(np.min(distances)), float(np.max(distances))],
        distance_std_m=float(np.std(distances)),
        doppler_std_hz=(np.std(doppler, axis=0)/(2*np.pi)).tolist(),
        rabi_relative_to_nominal_range=[[float(np.min(rabi[:, index]/omega)),
                                         float(np.max(rabi[:, index]/omega))] for index in range(2)],
        method=("fixed nominal pulse; coherent nine-state propagation per retained draw, "
                "then uniform incoherent averages of per-draw metrics"),
        metrics_condition=("retained pairs only; excluded transport losses remain in the thermal "
                           "denominator and must be restored for full-process success"),
        interaction_model="rank-1 signed ARC energy shift interpolated by A; no branch sum or weighted average",
        local_intensity_model=("paraxial Gaussian irradiance relative to each atom's aligned trap center; "
                               "each center is calibrated to the fitted nominal Rabi frequency"),
        reference_alignment="translate the D trap-pair midpoint to the B reference-pair midpoint",
        reference_position_offset_m=offset.tolist(),
        nominal_center_irradiance_w_m2=center_irradiance.tolist(),
        residual_phase_consumed=False,
        limitations=[
            "scalar rank-1 potential only; no multichannel coupling, Zeeman shift or polarization validation",
            "two-dimensional thermal samples with zero axial velocity; positions and velocities frozen during CZ",
            "local intensity uses the conceptual B beam geometry and is not an experimental calibration",
            "residual transport phase remains unknown and is not set to zero",
            "no intermediate-state scattering, Rydberg decay, laser noise or experimental validation",
        ],
    )
    physics, _, _ = candidate_records(fit)
    nominal = propagate_candidate(fit)[:, LOGICAL]
    channel = gate_channel_record(physics["event_ref"], nominal, channels, draw_ids)
    channel.update(atom_ids=ids, reference_position_offset_m=offset.tolist(),
                   reference_alignment=summary["reference_alignment"],
                   sample_time_s=handoff["sample_time_s"], residual_phase_consumed=False)
    budget = error_budget_record(physics, summary)
    return dict(physics=physics, channel=channel, budget=budget, summary=summary,
                rows=per_draw, channels=channels, draw_indices=np.asarray(draw_ids, dtype=int))


def thermal_candidate_from_paths(fit, packet, reference, geometry_path, reference_arrival_path):
    packet = Path(packet)
    handoff_path = packet/"inputs/bell_handoff.json"
    interaction_path = packet/"70S_by_draw.csv"
    direct_path = packet/"70S_direct.csv"
    result = thermal_candidate(fit, read(handoff_path), read_rows(interaction_path),
                               read_rows(direct_path), reference, read(geometry_path),
                               read(reference_arrival_path))
    provenance = dict(handoff=dict(path=handoff_path.as_posix(), sha256=sha256(handoff_path)),
                      interactions=dict(path=interaction_path.as_posix(), sha256=sha256(interaction_path)),
                      direct_spectrum=dict(path=direct_path.as_posix(), sha256=sha256(direct_path)),
                      geometry=dict(path=Path(geometry_path).as_posix(), sha256=sha256(geometry_path)),
                      reference_arrival=dict(path=Path(reference_arrival_path).as_posix(),
                                             sha256=sha256(reference_arrival_path)))
    result["provenance"] = provenance
    result["channel"].update(handoff_sha256=provenance["handoff"]["sha256"],
                             interaction_table_sha256=provenance["interactions"]["sha256"],
                             direct_spectrum_sha256=provenance["direct_spectrum"]["sha256"])
    return result


def write_draws(path, rows):
    with path.open("w", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def source_record(path):
    return dict(path=Path(path).as_posix(), sha256=sha256(path))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--arc", type=Path, default=Path("results/week1/l2_preparation/arc_assessment.json"))
    parser.add_argument("--preparation", type=Path, default=Path("configs/machine/l2_preparation.json"))
    parser.add_argument("--reference", type=Path, default=Path("configs/machine/global_rydberg.json"))
    parser.add_argument("--geometry", type=Path, default=Path("configs/machine/aod_bench_geometry.json"))
    parser.add_argument("--reference-arrival", type=Path,
                        default=Path("examples/foundation/arrival.json"))
    parser.add_argument("--thermal-packet", type=Path,
                        help="A handoff directory with bell_handoff.json and the two 70S CSV tables")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    reference = read(args.reference)
    records = fit_candidate(read(args.arc), read(args.preparation), reference)
    thermal = None
    if args.thermal_packet:
        thermal = thermal_candidate_from_paths(records[0], args.thermal_packet, reference,
                                               args.geometry, args.reference_arrival)
        records = (records[0], thermal["physics"], thermal["channel"], thermal["budget"])
    args.out.mkdir(parents=True, exist_ok=False)
    for name, record in zip(("fit", "rydberg_gate", "gate_channel", "error_budget"), records):
        write(args.out/(name+".json"), record)
    print("70S candidate", "leakage", records[1]["metrics"]["mean_leakage_probability"],
          "process_overlap", records[1]["metrics"]["cz_process_overlap_including_leakage"])
    if thermal is not None:
        write(args.out/"thermal_gate.json", thermal["summary"])
        write_draws(args.out/"thermal_by_draw.csv", thermal["rows"])
        np.savez_compressed(args.out/"thermal_channels.npz", kraus=thermal["channels"],
                            draw_indices=thermal["draw_indices"])
        inputs = dict(thermal["provenance"])
        inputs.update(arc=source_record(args.arc), preparation=source_record(args.preparation),
                      reference=source_record(args.reference))
        output_names = ["fit.json", "rydberg_gate.json", "gate_channel.json", "error_budget.json",
                        "thermal_gate.json", "thermal_by_draw.csv", "thermal_channels.npz"]
        manifest = dict(schema="neutral_atom/b-w2-70s-thermal-manifest-v1",
                        validation="physical_validation_pending",
                        inputs=inputs,
                        outputs={name: sha256(args.out/name) for name in output_names},
                        counts={key: thermal["summary"][key] for key in
                                ("thermal_pairs", "initially_bound_pairs", "retained_pairs")})
        write(args.out/"manifest.json", manifest)
        print("70S thermal", "retained", thermal["summary"]["retained_pairs"],
              "leakage", thermal["summary"]["metrics"]["mean_leakage_probability"],
              "average_infidelity",
              thermal["summary"]["metrics"]["cz_average_state_infidelity_including_leakage"])


if __name__ == "__main__":
    main()
