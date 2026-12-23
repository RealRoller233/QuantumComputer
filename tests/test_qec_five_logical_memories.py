import stim

from scripts.qec_five_logical_memories import build_five_memory_circuit


def test_five_memory_circuit_offsets_each_patch_and_its_cx_noise():
    channel = [0.001] + [0.0] * 14
    circuit, patch_qubits = build_five_memory_circuit(
        "z", rounds=2,
        extended_noise={
            "cx_pauli_channel_2": channel,
            "readout_flip_probability": 0.0,
            "single_qubit_y_error": 0.0,
        },
        idle_p=0.0,
    )

    assert patch_qubits == [17] * 5
    assert len(circuit.get_final_qubit_coordinates()) == 85
    assert circuit.num_observables == 5
    operations = list(circuit.flattened())
    cx_pairs = [
        (operations[index], operations[index + 1])
        for index in range(len(operations) - 1)
        if operations[index].name == "CX"
    ]
    assert cx_pairs
    assert all(noise.name == "PAULI_CHANNEL_2" for _, noise in cx_pairs)
    assert all(gate.targets_copy() == noise.targets_copy() for gate, noise in cx_pairs)


def test_five_memory_circuit_has_disjoint_qubit_ranges():
    circuit, patch_qubits = build_five_memory_circuit(
        "x", rounds=2,
        extended_noise={
            "cx_pauli_channel_2": [0.0] * 15,
            "readout_flip_probability": 0.0,
            "single_qubit_y_error": 0.0,
        },
        idle_p=0.0,
    )

    assert isinstance(circuit, stim.Circuit)
    assert len(circuit.get_final_qubit_coordinates()) == sum(patch_qubits) == 85
    assert circuit.num_observables == 5
