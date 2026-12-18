"""Rotated surface-code memory under an explicitly assumed independent Pauli model."""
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


def memory_circuit(basis, rounds, gate_p, idle_p, distance=3, measurement_p=0.):
    template = stim.Circuit.generated("surface_code:rotated_memory_"+basis,
                                      distance=distance, rounds=rounds,
                                      before_measure_flip_probability=measurement_p,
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
    return circuit


def memory(out, basis, rounds, shots, seed, gate_p, idle_p):
    circuit = memory_circuit(basis, rounds, gate_p, idle_p)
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
