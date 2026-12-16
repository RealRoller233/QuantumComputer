"""Fit a nominal 70S global two-pulse CZ candidate from the direct ARC point."""
import argparse
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from .global_gate import gate_metrics, propagate_full
from .io import read, write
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


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--arc", type=Path, default=Path("results/week1/l2_preparation/arc_assessment.json"))
    parser.add_argument("--preparation", type=Path, default=Path("configs/machine/l2_preparation.json"))
    parser.add_argument("--reference", type=Path, default=Path("configs/machine/global_rydberg.json"))
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    records = fit_candidate(read(args.arc), read(args.preparation), read(args.reference))
    args.out.mkdir(parents=True, exist_ok=False)
    for name, record in zip(("fit", "rydberg_gate", "gate_channel", "error_budget"), records):
        write(args.out/(name+".json"), record)
    print("70S candidate", "leakage", records[1]["metrics"]["mean_leakage_probability"],
          "process_overlap", records[1]["metrics"]["cz_process_overlap_including_leakage"])


if __name__ == "__main__":
    main()
