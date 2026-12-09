"""Coherent two-atom blockade reference with piecewise square pulses."""
import numpy as np

from .global_gate import propagate_full, gate_metrics

LOGICAL = [0,1,3,4]
LEAKAGE = [2,5,6,7,8]
FULL_BASIS = ["00","01","0r","10","11","1r","r0","r1","rr"]


def expand_logical_correction(correction):
    full = np.eye(9,dtype=complex)
    full[np.ix_(LOGICAL,LOGICAL)] = correction
    return full


def blockade_propagator(omega, reference, radius, distance, detuning=0., pulse_detunings=None):
    """Return the raw nine-state three-pulse propagator."""
    excitation = np.zeros((3,3))
    excitation[1,2] = excitation[2,1] = 1.
    rydberg = np.diag([0.,0.,1.])
    identity = np.eye(3)
    drives = [np.kron(excitation,identity),np.kron(identity,excitation)]
    interaction = reference*(radius/distance)**6
    projector = [np.kron(rydberg,identity),np.kron(identity,rydberg)]
    static = interaction*np.kron(rydberg,rydberg)
    evolution = np.eye(9,dtype=complex)
    for index, (site, area) in enumerate([(0,np.pi),(1,2*np.pi),(0,np.pi)]):
        if pulse_detunings is None:
            delta = np.broadcast_to(detuning,(2,))
            drive = .5*omega[site]*drives[site]
        else:
            delta = pulse_detunings[index]
            drive = .5*(omega[0]*drives[0]+omega[1]*drives[1])
        hamiltonian = static + drive - delta[0]*projector[0] - delta[1]*projector[1]
        eigenvalues, vectors = np.linalg.eigh(hamiltonian)
        pulse = (vectors*np.exp(-1j*eigenvalues*area/reference)) @ vectors.T
        evolution = pulse @ evolution
    return evolution


def blockade_operator(omega, reference, radius, distance, detuning=0., pulse_detunings=None):
    """Return the phase-corrected logical block of the full nine-state evolution."""
    evolution = blockade_propagator(omega,reference,radius,distance,detuning,pulse_detunings)
    block = evolution[np.ix_(LOGICAL,LOGICAL)]
    return np.diag([1,-1,-1,1]) @ block


def model_gate(config, fields, gate, arrival):
    sites = fields["gate_site_fields"]
    blue, infrared = config["beams"]
    omega_ref = config["reference_omega_rad_s"]
    normalization = np.prod(config["reference_irradiance_w_m2"])
    irradiance = [[sites[i][blue],sites[i][infrared]] for i in gate["atom_ids"]]
    omega = omega_ref*np.sqrt(np.prod(irradiance,axis=1)/normalization)
    radius = config["reference_blockade_radius_m"]
    distance = gate["distance_m"]
    k_eff = sum(2*np.pi*np.asarray(fields["beam_paths"][beam]["final_direction"])
                / fields["beam_paths"][beam]["wavelength_m"] for beam in (blue,infrared))
    velocities = {atom["atom_id"]:atom["velocity_m_s"] for atom in arrival["atoms"]}
    doppler = np.array([k_eff @ velocities[i] for i in gate["atom_ids"]])
    detuning = config["detuning_rad_s"]-doppler
    addressing = None
    pulse_detunings = None
    if "addressing" in config:
        addressing = selective_detunings(config["addressing"],fields,gate,arrival,detuning)
        pulse_detunings = addressing["pulse_detunings_rad_s"]
    interaction = omega_ref*(radius/distance)**6
    if "global_pulse" in config:
        pulse = config["global_pulse"]
        durations = [pulse["duration_s"]]*2
        correction = np.diag(np.exp(1j*np.asarray(pulse["local_phase_correction_rad"])))
        expanded = expand_logical_correction(correction)
        full = expanded@propagate_full(omega,interaction,detuning,durations[0],pulse["phase_jump_rad"])
        strong = expanded@propagate_full(omega,interaction*1e6,detuning,durations[0],pulse["phase_jump_rad"])
    else:
        durations = (np.array([1,2,1])*np.pi/omega_ref).tolist()
        correction = np.diag([1,-1,-1,1])
        expanded = expand_logical_correction(correction)
        full = expanded@blockade_propagator(omega,omega_ref,radius,distance,detuning,pulse_detunings)
        strong = expanded@blockade_propagator(omega,omega_ref,radius*10,distance,detuning,pulse_detunings)
    block = full[np.ix_(LOGICAL,LOGICAL)]
    isometry = full[:,LOGICAL]
    leakage = np.clip(1-np.sum(abs(block)**2,axis=0),0,1)
    total_time = sum(durations)
    if not np.isclose(total_time,gate["duration_s"],rtol=1e-8,atol=0):
        raise ValueError("control CZ duration differs from square-pulse schedule")
    record = dict(model="coherent effective 87Rb blockade reference",
                  source=config["source"], states=config["states"],
                  event_ref=gate["event_ref"],distance_m=distance,
                  irradiance_w_m2=irradiance, reference_irradiance_w_m2=config["reference_irradiance_w_m2"],
                  rabi_rad_s=omega.tolist(), doppler_rad_s=doppler.tolist(),
                  effective_detuning_rad_s=detuning.tolist(), interaction_rad_s=interaction,
                  pulse_durations_s=durations, metrics=gate_metrics(block),
                  leakage_by_logical_input=leakage.tolist(),
                  channel_completeness_max_error=float(np.max(abs(isometry.conj().T@isometry-np.eye(4)))),
                  finite_blockade_counterfactual=dict(
                      method="same pulse with interaction multiplied by 1e6; not reoptimized",
                      metrics=gate_metrics(strong[np.ix_(LOGICAL,LOGICAL)])),
                  logical_block_real=block.real.tolist(),logical_block_imag=block.imag.tolist())
    if "global_pulse" in config:
        record["addressing"] = {"model":"simultaneous global drive", **config["global_pulse"]}
    elif addressing is not None:
        record["addressing"] = addressing
    else:
        record["addressing"] = {"model":"ideal single-site drive"}
    return block, isometry, record

def selective_detunings(config, fields, gate, arrival, base_detuning):
    """Both atoms see global drives. Steer an auxiliary spot to detune the spectator."""
    path = fields["beam_paths"][config["beam_id"]]
    direction = np.asarray(path["final_direction"])
    sites = {a["atom_id"]: np.asarray(a["xyz_m"]) for a in arrival["atoms"]}
    points = np.array([sites[i] for i in gate["atom_ids"]])
    peak_shift = config["peak_shift_rad_s"]*path["power_w"]/config["reference_power_w"]
    nominal_shift = []
    detunings = []
    for target in (0,1,0):
        spectator = 1-target
        focus = np.asarray(config["site_foci_m"][spectator])
        offset = points-focus
        longitudinal = offset @ direction
        transverse = offset-longitudinal[:,None]*direction
        waist = path["waist_m"]
        rayleigh = np.pi*waist**2/path["wavelength_m"]
        width_ratio = 1+(longitudinal/rayleigh)**2
        shift = (peak_shift/width_ratio
                 * np.exp(-2*np.sum(transverse**2,axis=1)/(waist**2*width_ratio)))
        nominal_shift.append(shift.tolist())
        detunings.append((base_detuning-shift).tolist())
    return dict(model="global two-photon drive with steered spectator light shift",
                beam_id=config["beam_id"], source=config["source"],
                target_indices=[0,1,0], light_shift_rad_s=nominal_shift,
                pulse_detunings_rad_s=detunings)


def thermal_gate(config, geometry, fields, gate, thermal_states):
    """Average trace-decreasing computational maps over retained pairs."""
    from .fields import irradiance

    ids = gate["atom_ids"]
    retained = np.logical_and.reduce([thermal_states[i][2] for i in ids])
    if not retained.any():
        return (np.empty((0,4,4),complex),np.empty((0,9,4),complex),
                dict(event_ref=gate["event_ref"],thermal_pairs=int(retained.size),retained_pairs=0,
                     metrics=None,distance_std_m=None,doppler_std_hz=None,method="no retained pair"))
    positions = np.array([thermal_states[i][0][retained] for i in ids])
    velocities = np.array([thermal_states[i][1][retained] for i in ids])
    beams = {b["id"]:b for b in geometry["beams"]}
    samples = np.ones(positions.shape[:2])
    wavevector = np.zeros(3)
    for name in config["beams"]:
        ray = fields["beam_paths"][name]
        direction = np.asarray(ray["final_direction"])
        samples *= irradiance(positions.reshape(-1,3),np.asarray(ray["vertices_m"][-1]),
                              direction,beams[name]).reshape(samples.shape)
        wavevector += 2*np.pi*direction/ray["wavelength_m"]
    ref = config["reference_omega_rad_s"]
    rabi = ref*np.sqrt(samples/np.prod(config["reference_irradiance_w_m2"]))
    delta = config["detuning_rad_s"]-velocities @ wavevector
    distances = np.linalg.norm(positions[1]-positions[0],axis=1)
    if np.any(distances <= 0):
        raise ValueError("thermal gate contains coincident atoms")
    interactions = ref*(config["reference_blockade_radius_m"]/distances)**6
    pulse = config["global_pulse"]
    correction = np.diag(np.exp(1j*np.asarray(pulse["local_phase_correction_rad"])))
    expanded = expand_logical_correction(correction)
    full_channels = []
    blocks = []
    for j,interaction in enumerate(interactions):
        full = expanded@propagate_full(rabi[:,j],interaction,delta[:,j],
                                      pulse["duration_s"],pulse["phase_jump_rad"])
        full_channels.append(full[:,LOGICAL])
        blocks.append(full[np.ix_(LOGICAL,LOGICAL)])
    full_channels = np.asarray(full_channels)
    blocks = np.asarray(blocks)
    per_sample = [gate_metrics(block) for block in blocks]
    averages = {k:float(np.mean([sample[k] for sample in per_sample])) for k in per_sample[0]}
    infidelities = [sample["cz_average_state_infidelity_including_leakage"] for sample in per_sample]
    completeness = max(float(np.max(abs(channel.conj().T@channel-np.eye(4)))) for channel in full_channels)
    return blocks, full_channels, dict(event_ref=gate["event_ref"], thermal_pairs=int(retained.size),
                        retained_pairs=int(retained.sum()), metrics=averages,
                        average_state_infidelity_std=float(np.std(infidelities)),
                        average_state_infidelity_range=[float(np.min(infidelities)),float(np.max(infidelities))],
                        channel_completeness_max_error=completeness,
                        distance_std_m=float(np.std(distances)),
                        doppler_std_hz=(np.std(velocities @ wavevector,axis=1)/(2*np.pi)).tolist(),
                        method="incoherent average over bound pairs; frozen positions and velocities during gate")


def gate_channel_record(event_ref, nominal, thermal=None, draw_indices=None):
    record = dict(schema="neutral_atom/l4-gate-channel-v1",event_ref=event_ref,
                  validation="physical_validation_pending",
                  form="leakage-resolving single-Kraus isometry; rows are output basis, columns logical input basis",
                  input_basis=["00","01","10","11"],output_basis=FULL_BASIS,
                  logical_output_indices=LOGICAL,leakage_output_indices=LEAKAGE,
                  nominal=dict(kraus_real=nominal.real.tolist(),kraus_imag=nominal.imag.tolist(),
                               completeness_max_error=float(np.max(abs(nominal.conj().T@nominal-np.eye(4))))),
                  bell_use=("apply the 9x4 Kraus coherently, or measure a leakage flag and use the logical rows "
                            "for conditional evolution; do not discard leakage before checking completeness"),
                  four_by_four_trace_preserving=False,
                  qec_status="pending_validated_noise_mapping")
    if thermal is None:
        record["thermal"] = dict(status="not_modelled",count=0)
    else:
        record["thermal"] = dict(status="modelled",file="thermal_channels.npz",key="kraus",
                                 draw_key="draw_indices",count=len(thermal),draw_indices=draw_indices,
                                 weights="uniform over retained thermal pairs",
                                 completeness_max_error=(max(
                                     float(np.max(abs(channel.conj().T@channel-np.eye(4)))) for channel in thermal)
                                     if len(thermal) else None))
    return record


def error_budget_record(physics_gate, thermal=None):
    nominal = physics_gate["metrics"]
    coherent = float(np.clip(nominal["coherent_phase_rotation_infidelity"],0,1))
    leakage = float(np.clip(nominal["mean_leakage_probability"],0,1))
    strong = physics_gate["finite_blockade_counterfactual"]["metrics"]
    terms = [
        dict(label="coherent_phase_rotation",channel="other",status="modelled",probability=coherent,
             definition="1 - |Tr(CZ^dagger W)|^2/16, where W is the closest unitary from the polar decomposition",
             limitation="closest-unitary diagnostic, not a stochastic Pauli probability"),
        dict(label="finite_blockade",channel="other",status="modelled",probability=None,
             interaction_over_mean_rabi=physics_gate["interaction_rad_s"]/np.mean(physics_gate["rabi_rad_s"]),
             counterfactual_average_infidelity_difference=(
                 nominal["cz_average_state_infidelity_including_leakage"]
                 -strong["cz_average_state_infidelity_including_leakage"]),
             limitation="included coherently in H; fixed-pulse strong-blockade counterfactual is non-additive and not reoptimized"),
        dict(label="logical_space_leakage",channel="loss",status="modelled",probability=leakage,
             by_logical_input=physics_gate["leakage_by_logical_input"],
             definition="column norms of the logical block; full leakage amplitudes remain in gate_channel.json"),
    ]
    if thermal is not None and thermal["metrics"] is not None:
        thermal_fidelity = thermal["metrics"]["cz_average_state_fidelity_including_leakage"]
        nominal_fidelity = nominal["cz_average_state_fidelity_including_leakage"]
        signed_change = thermal_fidelity-nominal_fidelity
        terms.append(dict(label="thermal_motion_excess_infidelity",channel="other",status="modelled",
                          probability=float(np.clip(-signed_change,0,1)),
                          signed_average_fidelity_change=signed_change,
                          distribution_std=thermal["average_state_infidelity_std"],
                          distribution_range=thermal["average_state_infidelity_range"],
                          limitation="thermal ensemble relative to the nominal center; non-additive and not a Pauli rate"))
    else:
        terms.append(dict(label="thermal_motion_excess_infidelity",channel="other",status="unknown",
                          probability=None,limitation="no thermal ensemble in this scenario"))
    terms.extend([
        dict(label="intermediate_state_scattering",channel="loss",status="unknown",probability=None),
        dict(label="rydberg_spontaneous_decay",channel="loss",status="unknown",probability=None),
        dict(label="laser_phase_and_intensity_noise",channel="other",status="unknown",probability=None),
    ])
    return dict(schema="neutral_atom/cz-error-budget-v1",event_ref=physics_gate["event_ref"],
                target="CZ",validation="physical_validation_pending",non_additive=True,
                nominal_metrics=nominal,thermal_metrics=thermal["metrics"] if thermal is not None else None,
                terms=terms,
                channel_mapping=dict(target="stim",status="pending_validated_noise_mapping",mapped=[]),
                notes=["Do not sum these diagnostics into a total error probability.",
                       "Average-state and closest-unitary infidelities are metrics, not Stim channel prescriptions.",
                       "Unknown dissipation and noise terms are not zero."])
