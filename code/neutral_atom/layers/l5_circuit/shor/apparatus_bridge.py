"""Apparatus bridges wiring 6-logical-qubit (102-physical-atom) encoded Shor-21
into the real apparatuses implemented in this repository:

  1. RB5000 apparatus (code/neutral_atom/rb5000/{physics,lesson}.py, configs/machine/rb5000.json):
     Runs real MOT2D/MOT3D/PGC/loading/single-atomization/rearrangement/transport loss,
     physically selects 6 disjoint intact 17-atom d=3 patches (102 real surviving atoms)
     inside the 64x64 main array, uses each trial's dynamic p2(T, moved_fraction) and
     real Poisson photon fluorescence readout (bright=21, dark=2, threshold=8) with
     Stim + PyMatching coupled into Shor-21 (21 = 3 x 7).
     NOTE: Does NOT modify any file under code/neutral_atom/rb5000/ so existing
     results/rb5000/manifest.json SHA-256 audit hashes remain 100% intact.

  2. 70S-CE apparatus (code/neutral_atom/layers/l5_circuit/d_bell_run.py, configs/week2/d_70s_ce.json):
     Consumes the apparatus's live L2/L3/L4/L5 artifacts (L4/mapping.json 15-Pauli + leakage,
     L4/raman_thermal.npz 1Q infidelity, L5/camera.json readout flip/loss, idle flip rate)
     and runs same-seed 102-qubit encoded vs 6-qubit bare Shor-21, explicitly flagging that
     the 4x4 (16-site) 70S-CE bench cannot physically host 102 atoms.

  3. Upgraded target assumption profiles (configs/upgraded/*.json):
     Runs the exact same 102-qubit encoded vs 6-qubit bare engine under explicitly tagged
     non-calibrated target assumptions (e.g. ft_shor21_target.json) for side-by-side
     crossover comparison.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

from ....rb5000.lesson import layout as rb5000_patch_layout
from ....rb5000.physics import budget as rb5000_budget
from ....rb5000.physics import prepare as rb5000_prepare
from ....rb5000.physics import rearrange as rb5000_rearrange
from .encoded_shor21 import (
    DEFAULT_BASE,
    DEFAULT_COUNTING_ROUNDS,
    DEFAULT_MODULUS,
    N_LOGICAL_SHOR21,
    PHYSICAL_BARE_FLOOR_SHOR21,
    PHYSICAL_PER_D3_PATCH,
    TERMINAL_BUCKETS,
    ApparatusNoiseSpec,
    _rate_record,
    run_encoded_shor21_hybrid,
)
from .noise import load_l1_l5_noise_profile, load_upgraded_target_noise_profile

REPO_ROOT = Path(__file__).resolve().parents[5]
DEFAULT_RB5000_CONFIG = REPO_ROOT / "configs/machine/rb5000.json"


def choose_six_disjoint_patches(
    c: dict,
    ids: np.ndarray,
    *,
    n_patches: int = N_LOGICAL_SHOR21,
) -> list[dict] | None:
    """Physically locate n_patches disjoint intact 17-atom d=3 patches inside RB5000 main array.

    Uses the exact rotated coordinate geometry from code/neutral_atom/rb5000/lesson.py.
    Returns a list of n_patches dicts (each with rank, qubits, sites, atom_ids) or None if
    fewer than n_patches disjoint intact patches survive in state['ids'].
    """
    qubits, centers, offsets = rb5000_patch_layout(int(c["sites_side"]), int(c["main_side"]))
    used_sites: set[int] = set()
    selected: list[dict] = []

    for rank, center in enumerate(centers):
        sites = center + offsets
        if not bool((ids[sites] >= 0).all()):
            continue
        site_list = [int(s) for s in sites]
        if any(s in used_sites for s in site_list):
            continue
        used_sites.update(site_list)
        selected.append(
            dict(
                patch_index=len(selected),
                role="L_ctrl" if len(selected) == 0 else f"L_work_{len(selected) - 1}",
                rank=int(rank),
                sites=site_list,
                atom_ids=[int(ids[s]) for s in site_list],
                stim_qubits=[int(q) for q in qubits],
            )
        )
        if len(selected) == n_patches:
            return selected
    return None


def _aggregate_branch_results(
    branch_runs: list[dict],
    *,
    total_shots: int,
    placement_failed_shots: int,
) -> dict:
    """Aggregate per-trial encoded or bare Shor-21 results with exact mutually exclusive denominators."""
    buckets = {k: 0 for k in TERMINAL_BUCKETS}
    buckets["placement_failed"] = int(placement_failed_shots)
    readable_total = 0
    placed_total = 0
    direct_hits = 0
    ext_hits = 0
    exact_order_hits = 0
    valid_order_hits = 0
    any_err_shots = 0
    any_flip_shots = 0
    max_norm_err = 0.0
    y_counts: dict[int, int] = {}

    for br in branch_runs:
        placed_total += int(br["shots"])
        readable_total += int(br["readable_shots"])
        for k in TERMINAL_BUCKETS:
            if k == "placement_failed":
                continue
            buckets[k] += int(br["terminal_counts"][k])
        if br["direct_factor_success_given_placement"] is not None:
            direct_hits += int(br["direct_factor_success_given_placement"]["successes"])
        if br["extended_factor_success_given_placement"] is not None:
            ext_hits += int(br["extended_factor_success_given_placement"]["successes"])
        if br["exact_order_success_given_placement"] is not None:
            exact_order_hits += int(br["exact_order_success_given_placement"]["successes"])
        if br["valid_order_success_given_placement"] is not None:
            valid_order_hits += int(br["valid_order_success_given_placement"]["successes"])
        any_err_shots += int(br["shots_with_any_logical_error"])
        any_flip_shots += int(br["shots_with_any_ctrl_readout_flip"])
        max_norm_err = max(max_norm_err, float(br["max_statevector_norm_error"]))
        for item in br["top_outcomes"]:
            y = int(item["y"])
            y_counts[y] = y_counts.get(y, 0) + int(item["count"])

    assert sum(buckets.values()) == total_shots, "aggregated terminal counts must sum to total_shots"
    top_outcomes = [
        dict(y=int(y), count=int(c), probability=float(c / max(readable_total, 1)))
        for y, c in sorted(y_counts.items(), key=lambda kv: (-kv[1], kv[0]))[:10]
    ]
    return dict(
        total_shots=int(total_shots),
        placed_shots=int(placed_total),
        readable_shots=int(readable_total),
        terminal_counts=buckets,
        direct_factor_success_full_process=_rate_record(direct_hits, total_shots),
        direct_factor_success_given_placement=_rate_record(direct_hits, placed_total),
        direct_factor_success_conditional=_rate_record(direct_hits, readable_total),
        extended_factor_success_full_process=_rate_record(ext_hits, total_shots),
        extended_factor_success_given_placement=_rate_record(ext_hits, placed_total),
        extended_factor_success_conditional=_rate_record(ext_hits, readable_total),
        exact_order_success_given_placement=_rate_record(exact_order_hits, placed_total),
        valid_order_success_given_placement=_rate_record(valid_order_hits, placed_total),
        shots_with_any_logical_error=int(any_err_shots),
        shots_with_any_ctrl_readout_flip=int(any_flip_shots),
        max_statevector_norm_error=float(max_norm_err),
        top_outcomes=top_outcomes,
    )


def run_rb5000_encoded_shor21(
    config_path: Path | str | None = None,
    *,
    n_apparatus_trials: int = 8,
    shots_per_trial: int = 25,
    seed: int | None = None,
    gate_p_override: float | None = None,
    idle_p_override: float | None = None,
    h_p_override: float | None = None,
    label_override: str | None = None,
    non_clifford_logical_error_per_round: float = 0.0,
) -> dict:
    """Wire 6-logical-qubit (102-physical-atom) encoded Shor-21 directly into the RB5000 apparatus.

    Every trial executes real rb5000.physics.prepare() and rb5000.physics.rearrange(),
    physically places 6 disjoint intact 17-atom d=3 patches (102 real surviving atoms)
    inside the 64x64 main array, computes dynamic p2(T, moved_fraction), and runs
    same-seed 102-atom encoded (real Poisson photon fluorescence + Stim + PyMatching)
    vs 6-atom bare Shor-21.
    """
    if n_apparatus_trials < 1 or shots_per_trial < 1:
        raise ValueError("n_apparatus_trials and shots_per_trial must be >= 1")
    cfg_path = Path(config_path) if config_path is not None else DEFAULT_RB5000_CONFIG
    c = json.loads(cfg_path.read_text(encoding="utf-8"))
    if gate_p_override is not None:
        c["gate_p"] = float(gate_p_override)
    if idle_p_override is not None:
        c["idle_p"] = float(idle_p_override)
    if h_p_override is not None:
        c["h_p"] = float(h_p_override)
    base_seed = int(c["seed"]) if seed is None else int(seed)

    opt_budget = rb5000_budget(c)
    is_modified_gate = (
        gate_p_override is not None or idle_p_override is not None or h_p_override is not None
    )
    apparatus_label = label_override or (
        "RB5000 5000-atom apparatus (upgraded gate sensitivity)"
        if is_modified_gate
        else "RB5000 5000-atom apparatus (native configs/machine/rb5000.json)"
    )

    trial_records: list[dict] = []
    enc_branches: list[dict] = []
    bare_branches: list[dict] = []
    raw_branches: list[dict] = []

    placement_failed_trials = 0
    main_filled_trials = 0
    singles_list: list[int] = []
    main_counts: list[int] = []
    temps_uK: list[float] = []
    p2_values: list[float] = []
    moved_fracs: list[float] = []
    transport_times_s: list[float] = []

    total_det_events = 0
    total_photon_disagreements = 0
    total_round_samples = 0
    enc_round_x_errs = 0
    enc_round_z_errs = 0
    enc_round_any_errs = 0
    raw_round_x_errs = 0
    raw_round_z_errs = 0
    bare_round_any_errs = 0
    d_eff_min = 999
    representative_trace = None
    representative_patches = None

    for i in range(n_apparatus_trials):
        streams = np.random.SeedSequence([base_seed, i]).spawn(3)
        rng_prep, rng_rearr, rng_shor = map(np.random.default_rng, streams)
        stages, _load, single = rb5000_prepare(c, rng_prep)
        n_singles = int(single.sum())
        singles_list.append(n_singles)

        stop = next((j for j, st in enumerate(stages) if not st["count"]), None)
        if stop is not None:
            placement_failed_trials += 1
            trial_records.append(
                dict(
                    trial=i,
                    status="placement_failed",
                    reason=f"prepare_empty_stage_{stop}",
                    singles=n_singles,
                    main_atoms=0,
                    six_patches_placed=False,
                )
            )
            continue

        temp_uK = float(stages[3]["temperature_uK"])
        temps_uK.append(temp_uK)
        transport_stats, state = rb5000_rearrange(c, single, temp_uK, rng_rearr)
        main_counts.append(int(transport_stats["main"]))
        if transport_stats["filled"]:
            main_filled_trials += 1
        rearr_s = float(sum(p["seconds"] for p in transport_stats["passes"]))
        transport_times_s.append(rearr_s)

        patches = choose_six_disjoint_patches(c, state["ids"], n_patches=N_LOGICAL_SHOR21)
        if patches is None:
            placement_failed_trials += 1
            trial_records.append(
                dict(
                    trial=i,
                    status="placement_failed",
                    reason="fewer_than_6_disjoint_intact_d3_patches",
                    singles=n_singles,
                    main_atoms=int(transport_stats["main"]),
                    six_patches_placed=False,
                )
            )
            continue

        all_102_sites = [s for p in patches for s in p["sites"]]
        all_102_atoms = [a for p in patches for a in p["atom_ids"]]
        assert len(set(all_102_sites)) == PHYSICAL_BARE_FLOOR_SHOR21
        assert len(set(all_102_atoms)) == PHYSICAL_BARE_FLOOR_SHOR21

        moved_fraction = float(state["moved"][all_102_sites].mean())
        moved_fracs.append(moved_fraction)
        p2 = round(
            float(c["gate_p"] * (c["pitch_um"] / 6.0) ** 2 * (1.0 + temp_uK / 100.0 + moved_fraction / 4.0)),
            4,
        )
        p2_values.append(p2)

        noise = ApparatusNoiseSpec(
            label=apparatus_label,
            apparatus_kind="rb5000",
            p_2q=p2,
            pauli2=None,
            p_1q=float(c["h_p"]),
            idle_p_per_round=float(c["idle_p"]),
            p_ro=0.0,
            p_leak_per_2q=0.0,
            p_loss_per_meas=0.0,
            loss_handling="depolarize_bound",
            photon_bright=float(c["bright"]),
            photon_dark=float(c["dark"]),
            photon_threshold=int(c["threshold"]),
            round_time_s=20e-6,
            syndrome_rounds=int(c["rounds"]),
            non_clifford_logical_error_per_round=float(non_clifford_logical_error_per_round),
            source_summary=(
                f"RB5000 live trial {i}: {n_singles} singles, {transport_stats['main']}/{opt_budget['target']} "
                f"main atoms, T={temp_uK:.2f} uK, moved_frac={moved_fraction:.3f}, p2={p2:.4f}, "
                f"Poisson photons bright={c['bright']}/dark={c['dark']}/thr={c['threshold']}"
            ),
        )
        trial_seed = int(rng_shor.integers(0, 2**31 - 1))
        res = run_encoded_shor21_hybrid(
            noise,
            shots=shots_per_trial,
            seed=trial_seed,
            include_raw_decoder_ablation=True,
        )
        enc_branches.append(res["encoded_102q"])
        bare_branches.append(res["bare_6q"])
        if res["raw_102q_no_decoder"] is not None:
            raw_branches.append(res["raw_102q_no_decoder"])

        sd = res["syndrome_decoding_stats"]
        total_det_events += int(sd["total_detector_events"])
        total_photon_disagreements += int(sd["total_photon_disagreements"])
        total_round_samples += int(sd["total_round_samples"])
        enc_round_x_errs += int(sd["encoded_round_logical_x_error_rate"]["successes"])
        enc_round_z_errs += int(sd["encoded_round_logical_z_error_rate"]["successes"])
        enc_round_any_errs += int(sd["encoded_round_any_logical_error_rate"]["successes"])
        raw_round_x_errs += int(sd["raw_undecoded_round_x_error_rate"]["successes"])
        raw_round_z_errs += int(sd["raw_undecoded_round_z_error_rate"]["successes"])
        bare_round_any_errs += int(sd["bare_round_any_error_rate"]["successes"])
        d_eff_min = min(d_eff_min, int(res["resource_accounting"]["verified_graphlike_distance_d_eff"]))

        if representative_trace is None and res.get("representative_trace") is not None:
            representative_trace = res["representative_trace"]
            n_side = int(c["sites_side"])
            representative_patches = [
                dict(
                    patch_index=int(p["patch_index"]),
                    role=p["role"],
                    rank=int(p["rank"]),
                    moved_flags=[bool(state["moved"][s]) for s in p["sites"]],
                    rc_coords=[[int(s // n_side), int(s % n_side)] for s in p["sites"]],
                )
                for p in patches
            ]
        elif (
            representative_trace is not None
            and not representative_trace.get("recovered_direct")
            and res.get("representative_trace", {}).get("recovered_direct")
        ):
            representative_trace = res["representative_trace"]
            n_side = int(c["sites_side"])
            representative_patches = [
                dict(
                    patch_index=int(p["patch_index"]),
                    role=p["role"],
                    rank=int(p["rank"]),
                    moved_flags=[bool(state["moved"][s]) for s in p["sites"]],
                    rc_coords=[[int(s // n_side), int(s % n_side)] for s in p["sites"]],
                )
                for p in patches
            ]

        trial_records.append(
            dict(
                trial=i,
                status="completed",
                singles=n_singles,
                main_atoms=int(transport_stats["main"]),
                main_filled=bool(transport_stats["filled"]),
                temperature_uK=temp_uK,
                rearrangement_duration_s=rearr_s,
                six_patches_placed=True,
                patch_ranks=[p["rank"] for p in patches],
                physical_atoms_allocated=PHYSICAL_BARE_FLOOR_SHOR21,
                moved_fraction_102=moved_fraction,
                p2_dynamic=p2,
                encoded_direct_hits=int(res["encoded_102q"]["direct_factor_success_given_placement"]["successes"]),
                bare_direct_hits=int(res["bare_6q"]["direct_factor_success_given_placement"]["successes"]),
                shots=shots_per_trial,
            )
        )

    total_shots = n_apparatus_trials * shots_per_trial
    placement_failed_shots = placement_failed_trials * shots_per_trial
    enc_agg = _aggregate_branch_results(
        enc_branches, total_shots=total_shots, placement_failed_shots=placement_failed_shots
    )
    bare_agg = _aggregate_branch_results(
        bare_branches, total_shots=total_shots, placement_failed_shots=placement_failed_shots
    )
    raw_agg = (
        _aggregate_branch_results(
            raw_branches, total_shots=total_shots, placement_failed_shots=placement_failed_shots
        )
        if raw_branches
        else None
    )

    enc_direct_rate = (
        enc_agg["direct_factor_success_full_process"]["rate"]
        if enc_agg["direct_factor_success_full_process"] is not None
        else 0.0
    )
    bare_direct_rate = (
        bare_agg["direct_factor_success_full_process"]["rate"]
        if bare_agg["direct_factor_success_full_process"] is not None
        else 0.0
    )
    enc_ext_rate = (
        enc_agg["extended_factor_success_full_process"]["rate"]
        if enc_agg["extended_factor_success_full_process"] is not None
        else 0.0
    )
    bare_ext_rate = (
        bare_agg["extended_factor_success_full_process"]["rate"]
        if bare_agg["extended_factor_success_full_process"] is not None
        else 0.0
    )
    has_direct_gain = bool(enc_direct_rate > bare_direct_rate)
    has_per_round_suppression = bool(enc_round_any_errs < bare_round_any_errs)
    verdict = (
        "MODEL_CONDITIONAL_ENCODED_SHOR_GAIN_PASS"
        if (has_direct_gain and has_per_round_suppression)
        else "NO_ENCODED_SHOR_GAIN"
    )
    enc_ci = enc_agg["direct_factor_success_full_process"]["wilson95"]
    bare_ci = bare_agg["direct_factor_success_full_process"]["wilson95"]

    mean_p2 = float(np.mean(p2_values)) if p2_values else None
    mean_rearr_s = float(np.mean(transport_times_s)) if transport_times_s else 0.0
    qec_circuit_s = float(DEFAULT_COUNTING_ROUNDS * int(c["rounds"]) * 20e-6)
    total_cycle_s = float(c["load_s"] + c["pgc_time_ms"] * 1e-3 + mean_rearr_s + qec_circuit_s)

    return dict(
        schema="neutral_atom/apparatus-encoded-shor21-v1",
        validation="physical_validation_pending",
        apparatus="rb5000",
        label=apparatus_label,
        is_native_apparatus_config=not is_modified_gate,
        status="completed",
        verdict=verdict,
        model_conditional_gain=bool(verdict == "MODEL_CONDITIONAL_ENCODED_SHOR_GAIN_PASS"),
        statistically_significant_direct_gain=bool(enc_ci[0] > bare_ci[1]),
        shor_is_error_corrected_hybrid=True,
        full_physical_nonclifford_simulated=False,
        apparatus_can_physically_host_102_atoms=True,
        hardware_placement_status="physically_placed_6_disjoint_d3_patches_102_surviving_atoms",
        hybrid_simulation_boundary=(
            "End-to-end RB5000 apparatus coupling: real MOT2D/MOT3D/PGC/loading/single-atomization/"
            "rearrangement + 6 disjoint intact 17-atom d=3 patches (102 real surviving atoms) + "
            "dynamic p2(T, moved_fraction) + real Poisson photon fluorescence (bright=21, dark=2, "
            "threshold=8) -> m2d_converter -> PyMatching MWPM decoding per Shor round coupled into "
            "6-logical-qubit statevector (21 = 3 x 7). Non-Clifford controlled modular multiplication "
            "executes at logical statevector level; RB5000 optical/power hardware remains a model "
            "(96.808 W / 700 um FOV, physical_validation_pending)."
        ),
        apparatus_summary=dict(
            config_path=cfg_path.as_posix(),
            optical_budget=opt_budget,
            sites_total=int(c["sites_side"] ** 2),
            main_array_sites=int(c["main_side"] ** 2),
            physical_qubits_bare_floor=PHYSICAL_BARE_FLOOR_SHOR21,
            n_apparatus_trials=int(n_apparatus_trials),
            shots_per_trial=int(shots_per_trial),
            total_shots=int(total_shots),
            six_patch_intact_trials=int(n_apparatus_trials - placement_failed_trials),
            placement_failed_trials=int(placement_failed_trials),
            main_filled_trials=int(main_filled_trials),
            singles_min=int(min(singles_list)) if singles_list else 0,
            singles_median=float(np.median(singles_list)) if singles_list else 0.0,
            singles_max=int(max(singles_list)) if singles_list else 0,
            mean_main_atoms=float(np.mean(main_counts)) if main_counts else 0.0,
            mean_temperature_uK=float(np.mean(temps_uK)) if temps_uK else None,
            mean_moved_fraction_102=float(np.mean(moved_fracs)) if moved_fracs else None,
            mean_p2_dynamic=mean_p2,
            gate_p_nominal=float(c["gate_p"]),
            h_p=float(c["h_p"]),
            idle_p=float(c["idle_p"]),
            syndrome_rounds=int(c["rounds"]),
            photon_bright=float(c["bright"]),
            photon_dark=float(c["dark"]),
            photon_threshold=int(c["threshold"]),
            mean_rearrangement_duration_s=mean_rearr_s,
            estimated_shor_qec_duration_s=qec_circuit_s,
            estimated_total_trial_cycle_s=total_cycle_s,
        ),
        resource_accounting=dict(
            logical_qubits=N_LOGICAL_SHOR21,
            surface_code_distance=3,
            verified_graphlike_distance_d_eff=int(d_eff_min) if d_eff_min < 999 else 3,
            physical_qubits_per_patch=PHYSICAL_PER_D3_PATCH,
            physical_qubits_bare_floor=PHYSICAL_BARE_FLOOR_SHOR21,
            exceeds_100_atom_target=True,
            apparatus_available_main_sites=int(c["main_side"] ** 2),
        ),
        syndrome_decoding_stats=dict(
            total_round_samples=int(total_round_samples),
            total_detector_events=int(total_det_events),
            total_photon_disagreements=int(total_photon_disagreements),
            encoded_round_logical_x_error_rate=_rate_record(enc_round_x_errs, total_round_samples),
            encoded_round_logical_z_error_rate=_rate_record(enc_round_z_errs, total_round_samples),
            encoded_round_any_logical_error_rate=_rate_record(enc_round_any_errs, total_round_samples),
            raw_undecoded_round_x_error_rate=_rate_record(raw_round_x_errs, total_round_samples),
            raw_undecoded_round_z_error_rate=_rate_record(raw_round_z_errs, total_round_samples),
            bare_round_any_error_rate=_rate_record(bare_round_any_errs, total_round_samples),
        ),
        encoded_102q=enc_agg,
        bare_6q=bare_agg,
        raw_102q_no_decoder=raw_agg,
        representative_trace=representative_trace,
        representative_patches=representative_patches,
        comparison=dict(
            direct_factor_delta_encoded_minus_bare=float(enc_direct_rate - bare_direct_rate),
            extended_factor_delta_encoded_minus_bare=float(enc_ext_rate - bare_ext_rate),
            encoded_beats_bare_direct=has_direct_gain,
            encoded_beats_bare_per_round_error=has_per_round_suppression,
            decoder_beats_raw_direct=(
                bool(
                    enc_direct_rate
                    > raw_agg["direct_factor_success_full_process"]["rate"]
                )
                if raw_agg is not None and raw_agg["direct_factor_success_full_process"] is not None
                else None
            ),
        ),
        trials=trial_records,
        seed=int(base_seed),
    )


def build_70s_ce_noise_spec(
    physics_run: Path | str,
    *,
    syndrome_rounds: int = 3,
    loss_handling: str = "depolarize_bound",
    non_clifford_logical_error_per_round: float = 0.0,
) -> tuple[ApparatusNoiseSpec, dict]:
    """Extract live L2/L3/L4/L5 noise spec from a 70S-CE (or 53S) apparatus run directory."""
    run_dir = Path(physics_run)
    profile = load_l1_l5_noise_profile(run_dir)

    pauli2 = tuple(float(x) for x in profile["cz_gate"]["conditional_pauli_15"])
    p_leak = float(profile["cz_gate"]["leakage_probability"])
    p_1q = float(profile["single_qubit_gate"]["y_error_probability"])
    p_ro = float(profile["readout"]["symmetric_flip_rate"])
    p_surv_ro = 0.5 * (
        float(profile["readout"]["bright_survival_per_atom"])
        + float(profile["readout"]["dark_survival_per_atom"])
    )
    p_loss_ro = max(0.0, 1.0 - p_surv_ro)

    # Compute per-round idle error from apparatus physics.json + machine.json when present
    round_time_s = 20e-6
    idle_hz = 20.0
    phys_path = run_dir / "inputs/reference/physics.json"
    mach_path = run_dir / "inputs/reference/machine.json"
    if phys_path.is_file():
        phys = json.loads(phys_path.read_text(encoding="utf-8"))
        idle_hz = float(phys.get("idle_flip_rate_hz", idle_hz))
    if mach_path.is_file():
        mach = json.loads(mach_path.read_text(encoding="utf-8"))
        round_time_s = float(mach.get("round_time_s", round_time_s))
    idle_p = float(-math.expm1(-idle_hz * round_time_s)) if idle_hz > 0 else 0.0

    # Determine actual bench sites from L2/occupancy_initial.csv or L2/preparation.json
    bench_sites = 16
    occ_csv = run_dir / "L2/occupancy_initial.csv"
    if occ_csv.is_file():
        lines = [ln for ln in occ_csv.read_text(encoding="utf-8").splitlines() if ln.strip()]
        if len(lines) > 1:
            bench_sites = len(lines) - 1

    spec = ApparatusNoiseSpec(
        label=f"70S-CE apparatus ({run_dir.name})",
        apparatus_kind="70s_ce",
        p_2q=float(sum(pauli2)),
        pauli2=pauli2,
        p_1q=p_1q,
        idle_p_per_round=idle_p,
        p_ro=p_ro,
        p_leak_per_2q=p_leak,
        p_loss_per_meas=p_loss_ro,
        loss_handling=loss_handling,
        round_time_s=round_time_s,
        syndrome_rounds=int(syndrome_rounds),
        non_clifford_logical_error_per_round=float(non_clifford_logical_error_per_round),
        source_summary=(
            f"Live 70S-CE apparatus {run_dir.as_posix()}: 15-Pauli CZ sum={sum(pauli2):.5f}, "
            f"leak={p_leak:.5f}, 1Q={p_1q:.5f} ({profile['single_qubit_gate']['source']}), "
            f"camera flip={p_ro:.5f}, recoil loss={p_loss_ro:.5f}, idle={idle_p:.6f}/round"
        ),
    )
    meta = dict(
        physics_run=run_dir.as_posix(),
        bench_sites_available=int(bench_sites),
        l4_raman_connected=bool(profile["single_qubit_gate"]["connected"]),
        transport_retention_probability=profile["transport"]["per_atom_conditional_retention"],
        l2_loading_rate=profile["loading"]["p_load"],
        camera_source=profile["readout"]["source"],
    )
    return spec, meta


def run_70s_ce_encoded_shor21(
    physics_run: Path | str,
    *,
    shots: int = 200,
    seed: int = 20261224,
    syndrome_rounds: int = 3,
    loss_handling: str = "depolarize_bound",
    non_clifford_logical_error_per_round: float = 0.0,
) -> dict:
    """Wire live 70S-CE apparatus noise channels into 6-logical-qubit (102-atom) encoded Shor-21.

    Explicitly records that the 4x4 (16-site) 70S-CE bench cannot physically hold 102 atoms,
    so this evaluates the exact 70S-CE physical gate/readout/leakage/idle noise channels
    in the 102-physical-atom Stim+PyMatching encoded Shor-21 vs 6-atom bare comparison.
    """
    spec, meta = build_70s_ce_noise_spec(
        physics_run,
        syndrome_rounds=syndrome_rounds,
        loss_handling=loss_handling,
        non_clifford_logical_error_per_round=non_clifford_logical_error_per_round,
    )
    core = run_encoded_shor21_hybrid(spec, shots=shots, seed=seed, include_raw_decoder_ablation=True)
    can_host = bool(meta["bench_sites_available"] >= PHYSICAL_BARE_FLOOR_SHOR21)
    return dict(
        schema="neutral_atom/apparatus-encoded-shor21-v1",
        validation="physical_validation_pending",
        apparatus="70s_ce",
        label=spec.label,
        is_native_apparatus_config=True,
        status=core["status"],
        verdict=core["verdict"],
        model_conditional_gain=core["model_conditional_gain"],
        statistically_significant_direct_gain=core["statistically_significant_direct_gain"],
        shor_is_error_corrected_hybrid=True,
        full_physical_nonclifford_simulated=False,
        apparatus_can_physically_host_102_atoms=can_host,
        hardware_placement_status=(
            "physically_placed"
            if can_host
            else "noise_channel_coupled_only_bench_too_small_for_102_atoms"
        ),
        hybrid_simulation_boundary=core["hybrid_simulation_boundary"],
        apparatus_summary=dict(
            **meta,
            physical_qubits_bare_floor=PHYSICAL_BARE_FLOOR_SHOR21,
            site_deficit_for_102_atoms=max(0, PHYSICAL_BARE_FLOOR_SHOR21 - int(meta["bench_sites_available"])),
            noise=core["apparatus_noise"],
        ),
        resource_accounting=dict(
            **core["resource_accounting"],
            apparatus_available_main_sites=int(meta["bench_sites_available"]),
        ),
        syndrome_decoding_stats=core["syndrome_decoding_stats"],
        encoded_102q=core["encoded_102q"],
        bare_6q=core["bare_6q"],
        raw_102q_no_decoder=core["raw_102q_no_decoder"],
        representative_trace=core["representative_trace"],
        comparison=core["comparison"],
        round_cnot_schedule=core["round_cnot_schedule"],
        shots=int(shots),
        seed=int(seed),
    )


def run_upgraded_target_encoded_shor21(
    target_config_path: Path | str,
    *,
    shots: int = 200,
    seed: int = 20261224,
    syndrome_rounds: int | None = None,
    loss_handling: str | None = None,
    non_clifford_logical_error_per_round: float = 0.0,
) -> dict:
    """Run 6-logical-qubit (102-atom) encoded Shor-21 under an explicitly tagged upgraded target profile."""
    cfg_path = Path(target_config_path)
    profile = load_upgraded_target_noise_profile(cfg_path)
    raw_cfg = json.loads(cfg_path.read_text(encoding="utf-8"))
    pauli2 = tuple(float(x) for x in profile["cz_gate"]["conditional_pauli_15"])
    qec_t = raw_cfg.get("qec_target") or {}
    idle_hz = float(qec_t.get("idle_flip_rate_hz", 25.0))
    round_time_s = float(qec_t.get("round_time_s", 200e-6))
    eff_rounds = int(syndrome_rounds) if syndrome_rounds is not None else int(qec_t.get("rounds", 3))
    eff_loss_handling = str(loss_handling or qec_t.get("loss_handling", "depolarize_bound"))
    idle_p = float(-math.expm1(-idle_hz * round_time_s)) if idle_hz > 0 else 0.0
    l2_prep = raw_cfg.get("l2_preparation") or {}
    res_sites = int(l2_prep.get("default_reservoir_sites", 240))
    p_load = float(l2_prep.get("p_load", 0.5))
    target_atoms = int(res_sites * p_load)
    p_surv_ro = 0.5 * (
        float(profile["readout"]["bright_survival_per_atom"])
        + float(profile["readout"]["dark_survival_per_atom"])
    )
    p_loss_ro = max(0.0, 1.0 - p_surv_ro)

    spec = ApparatusNoiseSpec(
        label=f"Upgraded target assumption ({raw_cfg.get('label', cfg_path.stem)})",
        apparatus_kind="upgraded_target",
        p_2q=float(sum(pauli2)),
        pauli2=pauli2,
        p_1q=float(profile["single_qubit_gate"]["y_error_probability"]),
        idle_p_per_round=idle_p,
        p_ro=float(profile["readout"]["symmetric_flip_rate"]),
        p_leak_per_2q=float(profile["cz_gate"]["leakage_probability"]),
        p_loss_per_meas=p_loss_ro,
        loss_handling=eff_loss_handling,
        round_time_s=round_time_s,
        syndrome_rounds=eff_rounds,
        non_clifford_logical_error_per_round=float(non_clifford_logical_error_per_round),
        source_summary=f"Non-calibrated target assumption {cfg_path.as_posix()} (physical_validation_pending)",
    )
    core = run_encoded_shor21_hybrid(spec, shots=shots, seed=seed, include_raw_decoder_ablation=True)
    can_host = bool(target_atoms >= PHYSICAL_BARE_FLOOR_SHOR21)
    return dict(
        schema="neutral_atom/apparatus-encoded-shor21-v1",
        validation="physical_validation_pending",
        apparatus="upgraded_target",
        label=spec.label,
        is_native_apparatus_config=False,
        is_target_assumption=True,
        status=core["status"],
        verdict=core["verdict"],
        model_conditional_gain=core["model_conditional_gain"],
        statistically_significant_direct_gain=core["statistically_significant_direct_gain"],
        shor_is_error_corrected_hybrid=True,
        full_physical_nonclifford_simulated=False,
        apparatus_can_physically_host_102_atoms=can_host,
        hardware_placement_status=(
            "target_envelope_covers_102_bare_floor"
            if can_host
            else "target_envelope_below_102_bare_floor_requires_expansion"
        ),
        hybrid_simulation_boundary=core["hybrid_simulation_boundary"],
        apparatus_summary=dict(
            config_path=cfg_path.as_posix(),
            target_main_atoms=target_atoms,
            physical_qubits_bare_floor=PHYSICAL_BARE_FLOOR_SHOR21,
            site_deficit_for_102_atoms=max(0, PHYSICAL_BARE_FLOOR_SHOR21 - target_atoms),
            noise=core["apparatus_noise"],
        ),
        resource_accounting=dict(
            **core["resource_accounting"],
            apparatus_available_main_sites=target_atoms,
        ),
        syndrome_decoding_stats=core["syndrome_decoding_stats"],
        encoded_102q=core["encoded_102q"],
        bare_6q=core["bare_6q"],
        raw_102q_no_decoder=core["raw_102q_no_decoder"],
        representative_trace=core["representative_trace"],
        comparison=core["comparison"],
        round_cnot_schedule=core["round_cnot_schedule"],
        shots=int(shots),
        seed=int(seed),
    )
