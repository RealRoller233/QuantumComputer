"""Distance-three memory under an explicitly assumed independent Pauli model."""
import math
import numpy as np
import pymatching
import stim


def interval(errors, shots):
    p = errors / shots
    z = 1.95996398454
    scale = 1 + z*z/shots
    center = (p + z*z/(2*shots))/scale
    half = z*math.sqrt(p*(1-p)/shots + z*z/(4*shots**2))/scale
    return dict(errors=errors, shots=shots, rate=p,
                wilson95=[max(0, center-half), min(1, center+half)])


def memory(out, basis, rounds, shots, seed, gate_p, idle_p):
    template = stim.Circuit.generated("surface_code:rotated_memory_"+basis,
                                      distance=3, rounds=rounds,
                                      before_round_data_depolarization=idle_p)
    circuit = stim.Circuit()
    for op in template.flattened():
        circuit.append(op)
        if op.name == "CX":
            if isinstance(gate_p,dict):
                probabilities = gate_p["pauli2"]
                if len(probabilities) != 15 or any(p < 0 for p in probabilities) or sum(probabilities) > 1+1e-12:
                    raise ValueError("invalid two-qubit Pauli channel")
                if any(probabilities):
                    circuit.append("PAULI_CHANNEL_2",op.targets_copy(),probabilities)
            elif gate_p:
                circuit.append("DEPOLARIZE2",op.targets_copy(),gate_p)
    (out / f"memory_{basis}.stim").write_text(str(circuit))
    detectors, observables = circuit.compile_detector_sampler(seed=seed).sample(
        shots, separate_observables=True)
    matching = pymatching.Matching.from_detector_error_model(
        circuit.detector_error_model(decompose_errors=True,approximate_disjoint_errors=True))
    mismatches = np.any(matching.decode_batch(detectors) != observables, axis=1)
    return interval(int(mismatches.sum()), shots)


def compare(out, physics, machine, precision, gate_p):
    rounds = physics["rounds"]
    duration = machine["round_time_s"] * rounds
    rate = physics["idle_flip_rate_hz"]
    # Poisson parity flip in either measurement basis. 2/3 of Pauli faults flip it.
    idle_p = -.75 * math.expm1(-2 * rate * machine["round_time_s"])
    bare_p = -.5 * math.expm1(-2 * rate * duration)
    shots, seed = precision["shots"], precision["seed"]
    rng = np.random.default_rng(seed)
    rows = {}
    for i, basis in enumerate("xz"):
        rows[basis] = dict(encoded=memory(out, basis, rounds, shots, seed+i, gate_p, idle_p),
                           bare=interval(int(rng.binomial(shots, bare_p)), shots))
    return dict(duration_s=duration, bare_exact=bare_p, per_round_depolarize1=idle_p,
                gate_noise_model=("conditional_independent_pauli_channel_2_after_cx"
                                  if isinstance(gate_p,dict) else "independent_depolarize2_after_cx"),
                detector_error_model_approximate_disjoint_errors=isinstance(gate_p,dict),
                rounds=rounds, distance=3, bases=rows)


def memory_extended(out, basis, rounds, shots, seed, extended_noise, idle_p):
    """Distance-three memory with 2Q Pauli, optional 1Q post-H Y error and measurement flip."""
    readout_p = float(extended_noise.get("readout_flip_probability", 0.0))
    single_q_y = float(extended_noise.get("single_qubit_y_error", 0.0))
    probabilities = extended_noise["cx_pauli_channel_2"]
    if len(probabilities) != 15 or any(p < 0 for p in probabilities) or sum(probabilities) > 1 + 1e-12:
        raise ValueError("invalid extended two-qubit Pauli channel")
    if not 0.0 <= single_q_y <= 1.0 or not 0.0 <= readout_p <= 0.5:
        raise ValueError("invalid single-qubit or readout error probability")
    template = stim.Circuit.generated(
        "surface_code:rotated_memory_" + basis,
        distance=3,
        rounds=rounds,
        before_round_data_depolarization=idle_p,
        before_measure_flip_probability=readout_p,
    )
    circuit = stim.Circuit()
    for op in template.flattened():
        circuit.append(op)
        if op.name == "CX" and any(probabilities):
            circuit.append("PAULI_CHANNEL_2", op.targets_copy(), probabilities)
        elif op.name == "H" and single_q_y > 0.0:
            circuit.append("Y_ERROR", op.targets_copy(), single_q_y)
    if out is not None:
        (out / f"memory_extended_{basis}.stim").write_text(str(circuit), encoding="utf-8")
    detectors, observables = circuit.compile_detector_sampler(seed=seed).sample(
        shots, separate_observables=True
    )
    matching = pymatching.Matching.from_detector_error_model(
        circuit.detector_error_model(decompose_errors=True, approximate_disjoint_errors=True)
    )
    mismatches = np.any(matching.decode_batch(detectors) != observables, axis=1)
    return interval(int(mismatches.sum()), shots)


def compare_extended(out, physics, machine, precision, extended_noise):
    """Compare extended d=3 surface-code memory against an equal-duration bare qubit."""
    rounds = physics["rounds"]
    duration = machine["round_time_s"] * rounds
    rate = physics["idle_flip_rate_hz"]
    idle_p = -.75 * math.expm1(-2 * rate * machine["round_time_s"])
    bare_p = -.5 * math.expm1(-2 * rate * duration)
    shots, seed = precision["shots"], precision["seed"]
    rng = np.random.default_rng(seed)
    rows = {}
    for i, basis in enumerate("xz"):
        rows[basis] = dict(
            encoded=memory_extended(out, basis, rounds, shots, seed + i, extended_noise, idle_p),
            bare=interval(int(rng.binomial(shots, bare_p)), shots),
        )
    return dict(
        schema="neutral_atom/extended-qec-comparison-v1",
        validation="physical_validation_pending",
        model_status=extended_noise["model_status"],
        loss_mode=extended_noise["loss_mode"],
        duration_s=duration,
        bare_exact=bare_p,
        per_round_depolarize1=idle_p,
        cx_total_error_probability=extended_noise["cx_total_error_probability"],
        leakage_probability_applied=extended_noise["leakage_probability_applied"],
        single_qubit_y_error=extended_noise["single_qubit_y_error"],
        readout_flip_probability=extended_noise["readout_flip_probability"],
        detector_error_model_approximate_disjoint_errors=True,
        rounds=rounds,
        distance=3,
        bases=rows,
        assumptions=extended_noise["assumptions"],
        limitations=extended_noise["limitations"],
    )
