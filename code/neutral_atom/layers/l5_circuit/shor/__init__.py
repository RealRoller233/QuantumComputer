"""RSA5 (Shor factoring) simulation package for the neutral-atom platform."""

from .apparatus_bridge import (
    build_70s_ce_noise_spec,
    choose_six_disjoint_patches,
    run_70s_ce_encoded_shor21,
    run_rb5000_encoded_shor21,
    run_upgraded_target_encoded_shor21,
)
from .arithmetic import (
    compile_controlled_modmul_beauregard,
    compile_shor_gate_budget,
    estimate_shor_resources,
)
from .beauregard_sim import (
    run_beauregard_gate_by_gate,
    validate_beauregard_sim_inputs,
    verify_beauregard_stage_unitary,
)
from .encoded_shor21 import (
    ApparatusNoiseSpec,
    N_LOGICAL_SHOR21,
    PHYSICAL_BARE_FLOOR_SHOR21,
    PHYSICAL_PER_D3_PATCH,
    build_six_patch_stim_model,
    run_encoded_shor21_hybrid,
)
from .ft_architecture import (
    count_beauregard_nonclifford_gates,
    estimate_ft_shor21_full_architecture,
    sample_stim_surface_code_scaling,
)
from .nir_array import (
    compare_850_vs_1055_architectures,
    compute_far_detuned_trap,
    evaluate_large_array_architecture,
)
from .circuit import (
    continued_fraction_convergents,
    continued_fraction_factor,
    execute_shor_ideal,
    inverse_qft_native_ops,
    random_baseline_stats,
    run_ideal_shor,
    verify_iqft_bit_order,
)
from .layout import (
    assess_l1_feasibility,
    build_shor_rearrangement_grid,
    load_rb5000_rearrangement_summary,
    run_100atom_end_to_end_benchmark,
    run_native_shor_rearrangement_benchmark,
)
from .noise import (
    apply_noise_overrides,
    execute_shor,
    load_l1_l5_noise_profile,
    load_upgraded_target_noise_profile,
    run_noisy_shor,
)
from .qec_bridge import (
    compare_qec_memory_candidates,
    estimate_ft_shor_bridge,
    simulate_logical_extrapolated_shor,
)
from .fault_tolerant_shor21 import FaultTolerantShor21Config, run_fault_tolerant_shor21
from .ft_resource_model import estimate_ft_shor21_resources
from .report import plot_shor_scan, render_shor_run
from .semiclassical import (
    run_semiclassical_shor,
    semiclassical_exact_distribution,
    validate_semiclassical_inputs,
)

__all__ = [
    "ApparatusNoiseSpec",
    "N_LOGICAL_SHOR21",
    "PHYSICAL_BARE_FLOOR_SHOR21",
    "PHYSICAL_PER_D3_PATCH",
    "apply_noise_overrides",
    "assess_l1_feasibility",
    "build_70s_ce_noise_spec",
    "build_shor_rearrangement_grid",
    "build_six_patch_stim_model",
    "choose_six_disjoint_patches",
    "compare_850_vs_1055_architectures",
    "compare_qec_memory_candidates",
    "compile_controlled_modmul_beauregard",
    "compile_shor_gate_budget",
    "compute_far_detuned_trap",
    "continued_fraction_convergents",
    "continued_fraction_factor",
    "count_beauregard_nonclifford_gates",
    "estimate_ft_shor21_full_architecture",
    "estimate_ft_shor_bridge",
    "estimate_shor_resources",
    "evaluate_large_array_architecture",
    "FaultTolerantShor21Config",
    "execute_shor",
    "execute_shor_ideal",
    "inverse_qft_native_ops",
    "load_l1_l5_noise_profile",
    "load_rb5000_rearrangement_summary",
    "load_upgraded_target_noise_profile",
    "plot_shor_scan",
    "random_baseline_stats",
    "render_shor_run",
    "run_100atom_end_to_end_benchmark",
    "run_70s_ce_encoded_shor21",
    "run_beauregard_gate_by_gate",
    "run_encoded_shor21_hybrid",
    "run_fault_tolerant_shor21",
    "estimate_ft_shor21_resources",
    "run_ideal_shor",
    "run_native_shor_rearrangement_benchmark",
    "run_noisy_shor",
    "run_rb5000_encoded_shor21",
    "run_semiclassical_shor",
    "run_upgraded_target_encoded_shor21",
    "sample_stim_surface_code_scaling",
    "semiclassical_exact_distribution",
    "simulate_logical_extrapolated_shor",
    "validate_beauregard_sim_inputs",
    "validate_semiclassical_inputs",
    "verify_beauregard_stage_unitary",
    "verify_iqft_bit_order",
]


