import numpy as np
import pytest

from scipy.linalg import expm

from neutral_atom.rydberg import blockade_operator
from neutral_atom.global_gate import propagate, gate_metrics
from neutral_atom.io import load, read, write
from neutral_atom.runner import execute
from test_foundation import BASE


LOGICAL = [0, 1, 3, 4]


def independent_global_propagator(omega, interaction, detuning, duration, phase_jump):
    lowering = np.zeros((3, 3), dtype=complex)
    lowering[1, 2] = 1.
    r = np.diag([0., 0., 1.])
    eye = np.eye(3)
    static = (interaction*np.kron(r, r)-detuning[0]*np.kron(r, eye)
              -detuning[1]*np.kron(eye, r))
    total = np.eye(9, dtype=complex)
    for phase in (0., phase_jump):
        transition = np.exp(-1j*phase)*lowering
        x = transition+transition.conj().T
        hamiltonian = static+.5*(omega[0]*np.kron(x, eye)+omega[1]*np.kron(eye, x))
        total = expm(-1j*hamiltonian*duration)@total
    return total


def independent_three_pulse_propagator(omega, reference, radius, distance, detuning):
    excitation = np.zeros((3, 3))
    excitation[1, 2] = excitation[2, 1] = 1.
    rydberg = np.diag([0., 0., 1.])
    identity = np.eye(3)
    drives = [np.kron(excitation, identity), np.kron(identity, excitation)]
    projectors = [np.kron(rydberg, identity), np.kron(identity, rydberg)]
    static = reference*(radius/distance)**6*np.kron(rydberg, rydberg)
    total = np.eye(9)
    for site, area in [(0, np.pi), (1, 2*np.pi), (0, np.pi)]:
        delta = np.broadcast_to(detuning, (2,))
        hamiltonian = (static+.5*omega[site]*drives[site]
                       -delta[0]*projectors[0]-delta[1]*projectors[1])
        total = expm(-1j*hamiltonian*area/reference)@total
    return total


def test_global_full_nine_state_unitary_and_matches_independent_expm():
    args = (np.array([2.1, 1.9]), 8.3, np.array([.2, -.1]), .17, .4)
    full = independent_global_propagator(*args)
    assert full.conj().T@full == pytest.approx(np.eye(9), abs=1e-12)
    assert propagate(*args) == pytest.approx(full[np.ix_(LOGICAL, LOGICAL)], abs=1e-12)


def test_three_pulse_full_nine_state_unitary_and_matches_independent_expm():
    args = (np.array([1.1, .9]), 1.3, .4, .8, np.array([.1, -.2]))
    full = independent_three_pulse_propagator(*args)
    assert full.conj().T@full == pytest.approx(np.eye(9), abs=1e-12)
    corrected = np.diag([1, -1, -1, 1])@full[np.ix_(LOGICAL, LOGICAL)]
    assert blockade_operator(*args) == pytest.approx(corrected, abs=1e-12)


def test_nominal_global_pulse_is_cz_after_local_phase_correction():
    config = read(BASE.parent/"machine/global_rydberg.json")
    omega = config["reference_omega_rad_s"]
    pulse = config["global_pulse"]
    phases = np.asarray(pulse["local_phase_correction_rad"])
    assert phases == pytest.approx([0, phases[1], phases[1], 2*phases[1]], abs=2e-15)
    interaction = omega*(config["reference_blockade_radius_m"]/3.4e-6)**6
    block = propagate(np.array([omega, omega]), interaction,
                      np.array([config["detuning_rad_s"]]*2),
                      pulse["duration_s"], pulse["phase_jump_rad"])
    block = np.diag(np.exp(1j*phases))@block
    target_phases = np.array([1, 1, 1, -1])
    target = np.diag(target_phases)
    overlap = abs(target_phases@np.diag(block))**2/16
    assert overlap > .9999
    assert block == pytest.approx(target, abs=3e-4)


def write_scenario(tmp_path, data):
    for key, value in data.items():
        write(tmp_path/(key+".json"), value)
    config = tmp_path/"bundle.json"
    write(config, {key: key+".json" for key in data})
    return config


def test_l4_uses_actual_arrival_distance_velocity_and_duration(tmp_path):
    data = load(BASE.with_name("aod_bench.json"))
    data["precision"]["shots"] = 32
    data["transport"]["thermal"]["samples"] = 32
    data["output"]["plot"] = False
    config = write_scenario(tmp_path, data)
    out = tmp_path/"run"
    execute(config, out)
    arrival = read(out/"L3/gate_arrival.json")
    gate = read(out/"L4/gate.json")
    record = read(out/"L4/rydberg_gate.json")
    atoms = {atom["atom_id"]: atom for atom in arrival["atoms"]}
    ids = gate["atom_ids"]
    distance = np.linalg.norm(np.asarray(atoms[ids[0]]["xyz_m"])-np.asarray(atoms[ids[1]]["xyz_m"]))
    assert gate["distance_m"] == pytest.approx(distance, rel=1e-12)
    assert record["distance_m"] == pytest.approx(distance, rel=1e-12)
    assert gate["distance_m"] != pytest.approx(gate["nominal_distance_m"], abs=1e-10)
    paths = read(out/"L1/ray_paths.json")
    blue, infrared = data["rydberg"]["beams"]
    wavevector = sum(2*np.pi*np.asarray(paths[beam]["final_direction"])/paths[beam]["wavelength_m"]
                     for beam in (blue, infrared))
    doppler = [wavevector@np.asarray(atoms[atom_id]["velocity_m_s"]) for atom_id in ids]
    assert record["doppler_rad_s"] == pytest.approx(doppler, rel=1e-12)
    assert record["effective_detuning_rad_s"] == pytest.approx(
        data["rydberg"]["detuning_rad_s"]-np.asarray(doppler), rel=1e-12)
    cz = next(event for event in read(out/"control_table.json") if event["kind"] == "cz")
    assert gate["event_ref"] == cz["event_id"] and gate["atom_ids"] == cz["atom_ids"]
    assert gate["duration_s"] == cz["duration_s"] == data["machine"]["gate_time_s"]
    assert sum(record["pulse_durations_s"]) == pytest.approx(gate["duration_s"], rel=1e-12)


@pytest.mark.parametrize("kind", ["detuning", "phase"])
def test_global_gate_detuning_and_phase_perturbations(tmp_path, kind):
    data = load(BASE.with_name("aod_bench.json"))
    data["precision"]["shots"] = 64
    data["transport"]["thermal"]["samples"] = 64
    data["output"]["plot"] = False
    config = write_scenario(tmp_path, data)
    nominal = execute(config, tmp_path/"nominal")
    if kind == "detuning":
        data["rydberg"]["detuning_rad_s"] += 2*np.pi*20e3
    else:
        data["rydberg"]["global_pulse"]["phase_jump_rad"] += .02
    write(tmp_path/"rydberg.json", data["rydberg"])
    changed = execute(config, tmp_path/"changed")
    key = "cz_process_overlap_including_leakage"
    assert changed["thermal_gate"]["metrics"][key] != pytest.approx(nominal["thermal_gate"]["metrics"][key])
    assert changed["bell"]["fidelity"] != pytest.approx(nominal["bell"]["fidelity"])
    nominal_record = read(tmp_path/"nominal/L4/rydberg_gate.json")
    changed_record = read(tmp_path/"changed/L4/rydberg_gate.json")
    assert changed_record["metrics"][key] != pytest.approx(nominal_record["metrics"][key])


def test_gate_metrics_separate_leakage_from_coherent_error():
    target = np.diag([1.,1.,1.,-1.])
    survival = .96
    lossy = gate_metrics(np.sqrt(survival)*target)
    assert lossy["mean_logical_survival"] == pytest.approx(survival)
    assert lossy["mean_leakage_probability"] == pytest.approx(1-survival)
    assert lossy["cz_average_state_fidelity_including_leakage"] == pytest.approx(survival)
    assert lossy["coherent_phase_rotation_infidelity"] == pytest.approx(0,abs=1e-12)
    coherent = gate_metrics(np.diag([1.,1.,1.,-np.exp(.01j)]))
    assert coherent["mean_logical_survival"] == pytest.approx(1)
    assert coherent["mean_leakage_probability"] == pytest.approx(0)
    assert coherent["coherent_phase_rotation_infidelity"] > 0


def test_leakage_resolving_channels_and_error_budget(tmp_path):
    data = load(BASE.with_name("aod_bench.json"))
    data["precision"]["shots"] = 64
    data["transport"]["thermal"]["samples"] = 32
    data["output"]["plot"] = False
    config = write_scenario(tmp_path,data)
    out = tmp_path/"run"
    result = execute(config,out)
    record = read(out/"L4/gate_channel.json")
    nominal = record["nominal"]
    channel = np.asarray(nominal["kraus_real"])+1j*np.asarray(nominal["kraus_imag"])
    assert channel.shape == (9,4)
    assert channel.conj().T@channel == pytest.approx(np.eye(4),abs=1e-12)
    assert nominal["completeness_max_error"] < 1e-12
    assert record["four_by_four_trace_preserving"] is False
    gate = read(out/"L4/rydberg_gate.json")
    block = np.asarray(gate["logical_block_real"])+1j*np.asarray(gate["logical_block_imag"])
    assert channel[LOGICAL] == pytest.approx(block,abs=1e-12)
    with np.load(out/"L4/thermal_channels.npz") as saved:
        thermal_channels = saved["kraus"]
        draws = saved["draw_indices"]
    thermal = read(out/"L4/thermal_gate.json")
    assert thermal_channels.shape == (thermal["retained_pairs"],9,4)
    assert draws.tolist() == record["thermal"]["draw_indices"]
    assert all(k.conj().T@k == pytest.approx(np.eye(4),abs=1e-12) for k in thermal_channels)
    for key,value in thermal["metrics"].items():
        assert np.mean([gate_metrics(k[LOGICAL])[key] for k in thermal_channels]) == pytest.approx(value)
    budget = read(out/"L4/error_budget.json")
    terms = {term["label"]:term for term in budget["terms"]}
    assert budget["non_additive"] is True
    assert terms["logical_space_leakage"]["status"] == "modelled"
    assert terms["logical_space_leakage"]["probability"] > 0
    assert terms["thermal_motion_excess_infidelity"]["status"] == "modelled"
    assert terms["intermediate_state_scattering"]["probability"] is None
    assert terms["rydberg_spontaneous_decay"]["probability"] is None
    assert budget["channel_mapping"]["status"] == "conditional_pauli_twirl_validated"
    assert budget["channel_mapping"]["conditional_on_no_leakage"] is True
    mapping = read(out/"L4/mapping.json")
    assert mapping["validated"] is True
    assert mapping["full_channel_mapped"] is False
    assert result["comparison"]["gate_noise_model"] == "conditional_independent_pauli_channel_2_after_cx"
    output_gate = read(out/"L4/gate.json")
    assert [term["label"] for term in output_gate["terms"]] == list(terms)
    assert sum(result["bell"]["terminal_counts"].values()) == result["bell"]["attempts"]


def test_three_pulse_channel_is_complete_without_inventing_thermal_noise(tmp_path):
    data = load(BASE.with_name("paper_apparatus.json"))
    data["precision"]["shots"] = 32
    data["output"]["plot"] = False
    config = write_scenario(tmp_path,data)
    out = tmp_path/"run"
    execute(config,out)
    record = read(out/"L4/gate_channel.json")
    nominal = record["nominal"]
    channel = np.asarray(nominal["kraus_real"])+1j*np.asarray(nominal["kraus_imag"])
    assert channel.conj().T@channel == pytest.approx(np.eye(4),abs=1e-12)
    assert record["thermal"]["status"] == "not_modelled"
    budget = read(out/"L4/error_budget.json")
    terms = {term["label"]:term for term in budget["terms"]}
    assert terms["thermal_motion_excess_infidelity"]["status"] == "unknown"
    assert terms["thermal_motion_excess_infidelity"]["probability"] is None


def test_no_blockade_and_strong_blockade():
    args=([1.,1.],1.)
    free=blockade_operator(*args,0.,1.)
    strong=blockade_operator(*args,10.,1.)
    assert free == pytest.approx(np.eye(4),abs=1e-10)
    assert strong == pytest.approx(np.diag([1,1,1,-1]),abs=1e-5)


def test_geometry_changes_physical_gate(tmp_path):
    data=load(BASE.with_name("paper_apparatus.json"))
    data["precision"]["shots"]=128
    data["output"]["plot"]=False
    for key,value in data.items():
        write(tmp_path/(key+".json"),value)
    config=tmp_path/"bundle.json"
    write(config,{k:k+".json" for k in data})
    first=execute(config,tmp_path/"nominal")
    beam=next(beam for beam in data["geometry"]["beams"] if beam["id"]=="blue420")
    beam["power_w"] *= .8
    write(tmp_path/"geometry.json",data["geometry"])
    second=execute(config,tmp_path/"changed")
    assert first["qec_status"] == "conditional_pauli_twirl_validated"
    assert first["bell"]["fidelity"] != pytest.approx(second["bell"]["fidelity"])
    assert sum(second["bell"]["terminal_counts"].values()) == 128
    assert 0 < first["bell"]["logical_survival"] < 1


def test_addressing_changes_real_gate(tmp_path):
    data=load(BASE.with_name("engineering_apparatus.json"))
    data["precision"]["shots"]=32
    data["output"]["plot"]=False
    for key,value in data.items():
        write(tmp_path/(key+".json"),value)
    config=tmp_path/"bundle.json"
    write(config,{k:k+".json" for k in data})
    from neutral_atom.io import read
    nominal=tmp_path/"addressed"
    first=execute(config,nominal)
    addressed=read(nominal/"L4/rydberg_gate.json")["addressing"]
    assert addressed["light_shift_rad_s"][0][1] > 1e6*addressed["light_shift_rad_s"][0][0]
    assert first["transport"]["atoms"]["a1"]["thermal_reference"]["samples"] == 2048
    data["rydberg"]["addressing"]["peak_shift_rad_s"]=0
    write(tmp_path/"rydberg.json",data["rydberg"])
    second=execute(config,tmp_path/"global-only")
    assert first["bell"]["fidelity"] > second["bell"]["fidelity"]
