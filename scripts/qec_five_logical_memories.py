"""Run five independent distance-three logical-memory channels from a saved run."""
import argparse
import csv
import math
from pathlib import Path

import numpy as np
import pymatching
import stim

from neutral_atom.io import read, write
from neutral_atom.qec import interval
from neutral_atom.qec_mapping import build_extended_noise

if __package__:
    from .qec_threshold_scan import load_run_artifacts
else:
    from qec_threshold_scan import load_run_artifacts


def build_five_memory_circuit(basis, rounds, extended_noise, idle_p):
    """Place five disjoint d=3 memory patches in one sampled circuit."""
    probabilities = extended_noise["cx_pauli_channel_2"]
    readout_p = float(extended_noise.get("readout_flip_probability", 0.0))
    single_q_y = float(extended_noise.get("single_qubit_y_error", 0.0))
    combined = stim.Circuit()
    patch_qubits = []
    qubit_offset = 0
    for logical_id in range(5):
        template = stim.Circuit.generated(
            "surface_code:rotated_memory_" + basis,
            distance=3,
            rounds=rounds,
            before_round_data_depolarization=idle_p,
            before_measure_flip_probability=readout_p,
        )
        # Stim indices are sparse. Only the offset needs the full index span.
        patch_qubits.append(len(template.get_final_qubit_coordinates()))
        for operation in template.flattened():
            targets = []
            for target in operation.targets_copy():
                if target.is_qubit_target:
                    qubit = target.value + qubit_offset
                    if target.is_x_target:
                        targets.append(stim.target_x(qubit))
                    elif target.is_y_target:
                        targets.append(stim.target_y(qubit))
                    elif target.is_z_target:
                        targets.append(stim.target_z(qubit))
                    else:
                        targets.append(stim.GateTarget(qubit))
                elif target.is_combiner:
                    targets.append(stim.target_combiner())
                else:
                    targets.append(target)
            if operation.name == "OBSERVABLE_INCLUDE":
                combined.append(
                    operation.name,
                    targets,
                    [logical_id],
                )
            else:
                combined.append(operation.name, targets, operation.gate_args_copy())
            if operation.name == "CX" and any(probabilities):
                # Noise must address the same offset qubits as the preceding CX.
                combined.append("PAULI_CHANNEL_2", targets, probabilities)
            elif operation.name == "H" and single_q_y > 0:
                combined.append("Y_ERROR", targets, single_q_y)
        qubit_offset += template.num_qubits
        if logical_id < 4:
            combined.append("SHIFT_COORDS", [], [100.0, 0.0, 0.0])
    return combined, patch_qubits


def build_single_memory_matcher(basis, rounds, extended_noise, idle_p):
    """Build the same calibrated patch template for an isolated decoder graph."""
    circuit = stim.Circuit.generated(
        "surface_code:rotated_memory_" + basis,
        distance=3,
        rounds=rounds,
        before_round_data_depolarization=idle_p,
        before_measure_flip_probability=extended_noise.get("readout_flip_probability", 0.0),
    )
    noisy = stim.Circuit()
    probabilities = extended_noise["cx_pauli_channel_2"]
    single_q_y = float(extended_noise.get("single_qubit_y_error", 0.0))
    for operation in circuit.flattened():
        noisy.append(operation)
        if operation.name == "CX" and any(probabilities):
            noisy.append("PAULI_CHANNEL_2", operation.targets_copy(), probabilities)
        elif operation.name == "H" and single_q_y > 0:
            noisy.append("Y_ERROR", operation.targets_copy(), single_q_y)
    return pymatching.Matching.from_detector_error_model(
        noisy.detector_error_model(decompose_errors=True, approximate_disjoint_errors=True)
    ), noisy.num_detectors


def run_five_memories(run_dir: Path, out_dir: Path, *, shots=None, seed=None):
    run_dir = Path(run_dir)
    out_dir = Path(out_dir)
    if out_dir.exists():
        raise FileExistsError(f"choose a fresh output directory: {out_dir}")
    out_dir.mkdir(parents=True)
    artifacts = load_run_artifacts(run_dir)
    precision = dict(artifacts["precision"])
    if shots is not None:
        precision["shots"] = int(shots)
    if seed is not None:
        precision["seed"] = int(seed)
    noise = build_extended_noise(
        artifacts["mapping"], optics=artifacts["optics"],
        raman_npz=artifacts["raman_npz"], camera=artifacts["camera"],
        loss_mode="depolarize_bound",
    )
    unknown_components = [
        name for name, component in noise["components"].items()
        if component.get("status") == "not_provided"
    ]

    rounds = int(artifacts["physics"]["rounds"])
    machine = artifacts["machine"]
    duration = machine["round_time_s"] * rounds
    idle_rate = artifacts["physics"]["idle_flip_rate_hz"]
    idle_p = -0.75 * math.expm1(-2 * idle_rate * machine["round_time_s"])
    bare_p = -0.5 * math.expm1(-2 * idle_rate * duration)
    shots = int(precision["shots"])
    seed = int(precision["seed"])
    records = []
    rng = np.random.default_rng(seed)
    for basis_index, basis in enumerate(("x", "z")):
        circuit, patch_qubits = build_five_memory_circuit(basis, rounds, noise, idle_p)
        (out_dir / f"five_memory_{basis}.stim").write_text(str(circuit), encoding="utf-8")
        sampler = circuit.compile_detector_sampler(seed=seed + basis_index)
        detectors, observables = sampler.sample(shots, separate_observables=True)
        if observables.shape[1] != 5:
            raise RuntimeError("five independent logical observables were not produced")
        matching, patch_detectors = build_single_memory_matcher(basis, rounds, noise, idle_p)
        logical_errors = []
        for index in range(5):
            start = index * patch_detectors
            stop = start + patch_detectors
            predictions = matching.decode_batch(detectors[:, start:stop])
            if predictions.shape != (shots, 1):
                raise RuntimeError("single-patch decoder returned an invalid observable shape")
            logical_errors.append(int(np.count_nonzero(predictions[:, 0] != observables[:, index])))
        bare_errors = rng.binomial(shots, bare_p, size=5)
        for index in range(5):
            encoded = interval(int(logical_errors[index]), shots)
            bare = interval(int(bare_errors[index]), shots)
            records.append({
                "logical_id": index + 1,
                "basis": basis,
                "distance": 3,
                "rounds": rounds,
                "patch_physical_qubits": patch_qubits[index],
                "shots": shots,
                "seed": seed + basis_index,
                "encoded_errors": encoded["errors"],
                "encoded_rate": encoded["rate"],
                "encoded_wilson95_low": encoded["wilson95"][0],
                "encoded_wilson95_high": encoded["wilson95"][1],
                "bare_errors": bare["errors"],
                "bare_rate": bare["rate"],
                "bare_wilson95_low": bare["wilson95"][0],
                "bare_wilson95_high": bare["wilson95"][1],
            })

    with (out_dir / "logical_memory_results.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(records[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
    report = {
        "schema": "neutral_atom/five-logical-memory-v1",
        "validation": "physical_validation_pending",
        "logical_memory_channels": 5,
        "code": "rotated_surface_code_distance_3",
        "scope": "five simultaneous distance-3 encoded memories sampled in a single circuit per basis; no logical inter-qubit gates",
        "end_to_end_cycle": [
            "logical-state initialization",
            f"{rounds} rounds of noisy stabilizer extraction",
            "final data measurement",
            "detector construction",
            "PyMatching decoding",
            "logical-observable comparison",
        ],
        "source_run": run_dir.as_posix(),
        "precision": precision,
        "noise_model": noise,
        "unknown_noise_components": unknown_components,
        "records": records,
        "limitations": [
            "Unavailable noise components are omitted from sampling. Their physical error rates are unknown.",
            "The five patches share a sampled circuit but use disjoint qubits and independent noise. No logical inter-qubit gates are present.",
            "Shared control, crosstalk, correlated loss, atom replacement, and a universal five-logical-qubit algorithm are not modelled.",
            "The Pauli and leakage-bound conversion is a model assumption, not an experimental calibration.",
        ],
    }
    write(out_dir / "report.json", report)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--shots", type=int, default=None)
    parser.add_argument("--seed", type=int, default=None)
    args = parser.parse_args()
    report = run_five_memories(args.run, args.out, shots=args.shots, seed=args.seed)
    print(f"completed {report['logical_memory_channels']} logical-memory channels -> {args.out}")


if __name__ == "__main__":
    main()
