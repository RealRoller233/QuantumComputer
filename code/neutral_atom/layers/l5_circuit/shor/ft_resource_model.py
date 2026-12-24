"""Auditable resource and apparatus model for the encoded Shor-21 circuit.

The circuit compiler supplies the exact native H/X/P/Rz/CZ stream.  This file
adds the resources that the earlier local executor intentionally left outside
the 13 logical statevector: arbitrary-angle non-Clifford synthesis, abstract
15-to-1 magic-state distillation, routing patches, loading reserve, and a
binomial probability that the array contains enough surviving atoms.

The distillation block is an explicitly abstract module.  It is a planning
resource model and is not a claim that a physical distillation circuit has
already been calibrated on the apparatus.
"""
from __future__ import annotations

import math
from typing import Any

from scipy.stats import binom

from .arithmetic import compile_controlled_modmul_beauregard


def _is_clifford_rotation(angle: float, *, tol: float = 1e-10) -> bool:
    """Return whether a Z rotation is a Clifford multiple of pi/2."""
    scaled = angle / (math.pi / 2.0)
    return abs(scaled - round(scaled)) < tol


def compile_shor21_native_stream(*, counting_rounds: int = 10) -> list[tuple]:
    """Compile all modular stages plus the semi-classical control gates."""
    stream: list[tuple] = []
    for t in range(counting_rounds):
        stream.append(("h", 0))
        multiplier = pow(2, 1 << (counting_rounds - 1 - t), 21)
        stream.extend(compile_controlled_modmul_beauregard(multiplier, 21)["ops"])
        if t > 0:
            # Worst-case feed-forward phase. The measured bit can be zero, so
            # this is a resource upper bound rather than a per-shot count.
            stream.append(("p", 0, -math.pi / float(1 << (t + 1))))
        stream.append(("h", 0))
    return stream


def estimate_ft_shor21_resources(
    *,
    counting_rounds: int = 10,
    distance: int = 3,
    rotation_synthesis_epsilon: float = 1e-3,
    route_patches: int = 12,
    magic_factory_patches: int = 15,
    spare_patches: int = 4,
    p_capture: float = 0.85,
    p_rearrange: float = 0.995,
    p_transport: float = 0.9995,
    target_success_probability: float = 0.99,
    optical_sites: int = 1024,
) -> dict[str, Any]:
    """Return gate, QEC, magic-state, and array-capacity estimates.

    The default layout is a 32 x 32 optical-tweezer array.  It is intentionally
    larger than the 44-patch d=3 active footprint so that loading and transport
    reserve are represented.  The probability calculation is a screening model
    and must be replaced by measured capture, rearrangement, transport, and
    reload distributions before an experimental claim is made.
    """
    if distance < 3 or distance % 2 == 0:
        raise ValueError("distance must be an odd surface-code distance >= 3")
    if not 0.0 < rotation_synthesis_epsilon < 1.0:
        raise ValueError("rotation_synthesis_epsilon must be in (0, 1)")
    for name, value in (
        ("p_capture", p_capture),
        ("p_rearrange", p_rearrange),
        ("p_transport", p_transport),
    ):
        if not 0.0 < value <= 1.0:
            raise ValueError(f"{name} must be in (0, 1]")

    stream = compile_shor21_native_stream(counting_rounds=counting_rounds)
    counts = {"h": 0, "x": 0, "p": 0, "rz": 0, "cz": 0, "gphase": 0}
    for op in stream:
        counts[op[0]] = counts.get(op[0], 0) + 1

    arbitrary_rotations = 0
    clifford_rotations = 0
    for op in stream:
        if op[0] not in ("p", "rz"):
            continue
        if _is_clifford_rotation(float(op[2])):
            clifford_rotations += 1
        else:
            arbitrary_rotations += 1

    # Conservative course-project synthesis envelope. The coefficient is an
    # explicit planning assumption, not a hardware calibration result.
    t_per_rotation = max(1, math.ceil(3.0 * math.log2(1.0 / rotation_synthesis_epsilon)))
    logical_t_injections = arbitrary_rotations * t_per_rotation
    distillation_input_states = logical_t_injections * 15
    patch_qubits = 2 * distance * distance - 1
    data_patches = 13
    active_patches = data_patches + route_patches + magic_factory_patches + spare_patches
    active_physical_qubits = active_patches * patch_qubits
    data_physical_qubits = data_patches * patch_qubits

    effective_atom_probability = p_capture * p_rearrange * p_transport
    expected_surviving_atoms = optical_sites * effective_atom_probability
    required_atoms = data_physical_qubits + route_patches * patch_qubits + magic_factory_patches * patch_qubits
    enough_probability = float(binom.sf(required_atoms - 1, optical_sites, effective_atom_probability))
    reserve_ratio = optical_sites / max(active_physical_qubits, 1)

    return {
        "schema": "neutral_atom/shor21-ft-resource-model-v1",
        "validation": "model_conditional_pending_hardware_calibration",
        "algorithm": {
            "modulus": 21,
            "base": 2,
            "counting_rounds": counting_rounds,
            "logical_algorithm_qubits": 13,
            "work_qubits": 5,
            "architecture": "Beauregard semi-classical reused-control",
        },
        "native_gate_stream": {
            "total_gate_positions": len(stream),
            "counts": counts,
            "stream_compiled_from_modular_multiplication": True,
            "feedforward_phase_count_is_upper_bound": True,
        },
        "non_clifford_resource_model": {
            "arbitrary_rotation_count": arbitrary_rotations,
            "clifford_rotation_count": clifford_rotations,
            "synthesis_error_epsilon": rotation_synthesis_epsilon,
            "planning_t_per_arbitrary_rotation": t_per_rotation,
            "logical_t_injections": logical_t_injections,
            "distillation_protocol": "abstract_15_to_1",
            "raw_magic_states_required": distillation_input_states,
            "distillation_factory_count": 1,
            "abstract_module_boundary": "factory footprint and output error are planning parameters",
        },
        "patch_and_routing_resources": {
            "surface_code_distance": distance,
            "physical_qubits_per_patch": patch_qubits,
            "data_patches": data_patches,
            "routing_patches": route_patches,
            "magic_factory_patches": magic_factory_patches,
            "spare_reload_patches": spare_patches,
            "active_patch_count": active_patches,
            "data_physical_qubits": data_physical_qubits,
            "active_physical_qubits": active_physical_qubits,
            "routing_model": "nearest-neighbor patch corridors, one logical gate at a time",
        },
        "array_capacity_model": {
            "optical_tweezer_sites": optical_sites,
            "array_geometry": "32x32 square planning envelope",
            "p_capture": p_capture,
            "p_rearrange": p_rearrange,
            "p_transport": p_transport,
            "effective_survival_probability_per_site": effective_atom_probability,
            "expected_surviving_atoms": expected_surviving_atoms,
            "required_atoms_for_data_routing_and_factory": required_atoms,
            "probability_enough_atoms": enough_probability,
            "target_success_probability": target_success_probability,
            "reserve_ratio_sites_to_active_qubits": reserve_ratio,
            "screening_passes_target": enough_probability >= target_success_probability,
        },
        "experimental_gate": {
            "claimable_now": False,
            "required_before_hardware_claim": [
                "measure p_capture over independent loading shots",
                "measure rearrangement and transport survival distributions",
                "calibrate physical 1Q/2Q gate channels and leakage",
                "demonstrate encoded CNOT and non-Clifford injection on the same array",
                "run the complete circuit with raw traces and independent factor recovery",
            ],
        },
    }

