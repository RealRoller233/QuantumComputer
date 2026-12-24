"""L1-L5 physics parameter adapter and Monte Carlo trajectory engine for Shor-21."""
from __future__ import annotations

import copy
import math
import tempfile
import time
from pathlib import Path

import numpy as np

from ....io import check, read, table, write
from ....qec import interval
from ....qec_mapping import camera_readout_flip_rate, raman_single_qubit_error
from .arithmetic import compile_shor_gate_budget, estimate_shor_resources
from .layout import (
    assess_l1_feasibility,
    load_rb5000_rearrangement_summary,
    run_native_shor_rearrangement_benchmark,
)
from .circuit import (
    H_MAT,
    apply_1q,
    apply_cz,
    continued_fraction_factor,
    controlled_modmul_permutation,
    distribution_metrics,
    inverse_qft_native_ops,
    phase_gate,
    random_baseline_stats,
    run_ideal_shor,
    rz_gate,
    validate_shor_inputs,
    verify_iqft_bit_order,
)

I_MAT = np.eye(2, dtype=np.complex128)
X_MAT = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
Y_MAT = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
Z_MAT = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
PAULI_1Q = {"I": I_MAT, "X": X_MAT, "Y": Y_MAT, "Z": Z_MAT}
NONIDENTITY_2Q = [a + b for a in "IXYZ" for b in "IXYZ" if a + b != "II"]

SUPPORTED_NOISE_SCOPES = (
    "ideal",
    "qft_only",
    "beauregard_gate_budget_surrogate",
    "full_compiled_gate_budget",
)


def _asymmetric_bit_flip_from_calibration(calibration_counts) -> tuple[float, float]:
    """Compute marginal per-bit P(obs=1|true=0) and P(obs=0|true=1) from 4x4 counts."""
    counts = np.asarray(calibration_counts, dtype=float)
    if counts.shape != (4, 4) or np.any(counts < 0) or counts.sum() <= 0:
        raise ValueError("invalid 4x4 camera calibration_counts")
    n0 = n1 = f01 = f10 = 0.0
    for i in range(4):
        for j in range(4):
            c = counts[i, j]
            if c == 0:
                continue
            for bit in (0, 1):
                t_bit = (i >> (1 - bit)) & 1
                o_bit = (j >> (1 - bit)) & 1
                if t_bit == 0:
                    n0 += c
                    if o_bit == 1:
                        f01 += c
                else:
                    n1 += c
                    if o_bit == 0:
                        f10 += c
    p01 = f01 / n0 if n0 > 0 else 0.0
    p10 = f10 / n1 if n1 > 0 else 0.0
    return float(np.clip(p01, 0.0, 1.0)), float(np.clip(p10, 0.0, 1.0))


def _load_external_rearrangement_rate(
    report_path: Path,
    scenario_name: str | None = None,
) -> dict:
    """Extract geometry rearrangement failure rate from an external L3 batch report."""
    path = Path(report_path)
    if not path.is_file():
        raise FileNotFoundError(f"rearrangement_report not found: {path}")
    data = read(path)
    # Support d100_pr22 (schema: d-array-screen-v1) list or dict scenarios format
    if "scenarios" in data and isinstance(data["scenarios"], (list, dict)):
        if isinstance(data["scenarios"], list):
            by_name = {
                str(item.get("scenario", {}).get("name", f"scenario_{i}")): item
                for i, item in enumerate(data["scenarios"])
            }
        else:
            by_name = data["scenarios"]
        chosen = scenario_name or next(iter(by_name))
        if chosen not in by_name:
            raise ValueError(f"rearrangement scenario {chosen!r} not in {list(by_name)}")
        sc = by_name[chosen]
        outcomes = sc.get("terminal_counts", sc.get("outcomes", sc))
        trials = int(sc.get("trials", sum(outcomes.values())))
        insuff = int(outcomes.get("insufficient_atoms", 0))
        failed = int(outcomes.get("lane_clearance_failed", 0))
        eligible = max(0, trials - insuff)
        rate = (failed / eligible) if eligible > 0 else 1.0
        return dict(
            failure_rate=float(np.clip(rate, 0.0, 1.0)),
            failed_count=failed,
            eligible_trials=eligible,
            total_trials=trials,
            scenario=chosen,
            source_file=path.as_posix(),
            fields_consumed=[
                f"scenarios[{chosen}].terminal_counts.lane_clearance_failed",
                f"scenarios[{chosen}].terminal_counts.insufficient_atoms",
                f"scenarios[{chosen}].trials",
            ],
            note=(
                "Extrapolated from external L3 100-atom batch rearrangement report; "
                "not a native 16-atom Shor geometric rearrangement solver."
            ),
        )
    # Support PR #26 RB5000 summary.json (full.rate + threshold)
    if isinstance(data.get("full"), dict) and "rate" in data["full"] and "threshold" in data:
        return load_rb5000_rearrangement_summary(path)
    # Support simple summary dict with rearrangement_failure_rate
    if "rearrangement_failure_rate" in data:
        rate = float(data["rearrangement_failure_rate"])
        if not 0.0 <= rate <= 1.0:
            raise ValueError("rearrangement_failure_rate must be in [0, 1]")
        return dict(
            failure_rate=rate,
            failed_count=data.get("rearrangement_failed"),
            eligible_trials=data.get("eligible_trials"),
            total_trials=data.get("trials"),
            scenario=scenario_name,
            source_file=path.as_posix(),
            fields_consumed=["rearrangement_failure_rate"],
            note="Loaded from external L3 rearrangement summary JSON.",
        )
    raise ValueError(f"unsupported rearrangement_report format: {path}")


def load_upgraded_target_noise_profile(
    profile_path: Path,
    *,
    loading_mode: str = "not_connected",
    reservoir_sites: int | None = None,
    rearrangement_mode: str = "not_connected",
    rearrangement_report: Path | None = None,
    rearrangement_scenario: str | None = None,
    rearrangement_trials: int = 60,
    required_atoms: int = 16,
    rearrangement_seed: int = 42,
) -> dict:
    """Load an explicit upgraded-hardware target profile JSON into the standard Shor noise schema.

    Always tagged as `model_conditional_upgraded_target = True` and `validation = physical_validation_pending`
    so upgraded hardware assumptions are never confused with calibrated current-bench data.
    """
    path = Path(profile_path)
    spec = read(path)
    if spec.get("schema") != "neutral_atom/upgraded-hardware-profile-v1":
        raise ValueError(f"unsupported upgraded hardware profile schema: {spec.get('schema')}")

    l1 = spec["l1_optics"]
    l2 = spec["l2_preparation"]
    l3 = spec["l3_transport"]
    l4 = spec["l4_gates"]
    l5 = spec["l5_readout"]

    l1_summary = dict(
        static_slm_delivered_mW=float(l1["static_slm_delivered_mW"]),
        blue420_waist_um=float(l1["blue420_waist_um"]),
        infrared1013_waist_um=float(l1["infrared1013_waist_um"]),
        local_imaging_waist_um=float(l1["local_imaging_waist_um"]),
    )
    bench_bounds = dict(
        objective_na=float(l1["objective_na"]),
        camera_roi_um=list(l1["camera_roi_um"]),
        moving_aod_scan_um=float(l1["moving_aod_scan_um"]),
        source_850nm_ceiling_mw=float(l1["source_850nm_ceiling_mw"]),
    )
    eval_res_sites = int(reservoir_sites) if reservoir_sites is not None else int(l2["default_reservoir_sites"])
    l1_feasibility = assess_l1_feasibility(
        l1_summary,
        required_atoms=required_atoms,
        reservoir_sites=eval_res_sites,
        trap_power_per_site_mw=float(l1.get("trap_power_per_site_mw", 1.6324)),
        trap_pitch_um=float(l2.get("pitch_um", 6.0)),
        bench_bounds=bench_bounds,
    )

    p_load_spec = float(l2["p_load"])
    if loading_mode == "bernoulli_from_l2":
        l2_connected = True
        l2_res_sites = int(reservoir_sites) if reservoir_sites is not None else int(l2["default_reservoir_sites"])
        l2_conn_status = "upgraded_target_bernoulli_from_l2"
    else:
        l2_connected = False
        l2_res_sites = None
        l2_conn_status = "not_connected"

    if rearrangement_mode == "external_batch_report":
        if rearrangement_report is None:
            raise ValueError("rearrangement_mode='external_batch_report' requires rearrangement_report path")
        ext_rearr = _load_external_rearrangement_rate(rearrangement_report, rearrangement_scenario)
        rearr_connected = True
        rearr_fail_rate = ext_rearr["failure_rate"]
        rearr_conn_status = "connected_external_l3_batch_extrapolation"
        l3_rearr_values = dict(ext_rearr)
        l3_rearr_files = [ext_rearr["source_file"]]
        l3_rearr_fields = ext_rearr["fields_consumed"]
        l3_rearr_note = ext_rearr["note"]
    elif rearrangement_mode == "native_shor_planner":
        res_for_rearr = int(reservoir_sites) if reservoir_sites is not None else max(int(required_atoms) * 3, 44)
        native_rearr = run_native_shor_rearrangement_benchmark(
            required_atoms,
            res_for_rearr,
            p_load=p_load_spec,
            trials=int(rearrangement_trials),
            seed=int(rearrangement_seed),
            pitch_um=float(l2.get("pitch_um", 6.0)),
            min_separation_um=float(l3.get("min_separation_um", 2.0)),
        )
        rearr_connected = True
        rearr_fail_rate = native_rearr["failure_rate"]
        rearr_conn_status = "connected_native_shor_l3_planner"
        l3_rearr_values = dict(native_rearr)
        l3_rearr_files = ["code/neutral_atom/layers/l3_rearrangement/planner.py"]
        l3_rearr_fields = [f"plan_rearrangement({res_for_rearr}->{required_atoms}, trials={rearrangement_trials})"]
        l3_rearr_note = native_rearr["note"]
    else:
        rearr_connected = False
        rearr_fail_rate = None
        rearr_conn_status = "not_connected"
        l3_rearr_values = {}
        l3_rearr_files = []
        l3_rearr_fields = []
        l3_rearr_note = "L3 geometric rearrangement not connected (never masked with 1.0)."

    cz_cond_err = float(l4["cz_conditional_error_probability"])
    cz_leak = float(l4["cz_leakage_probability"])
    cz_pauli_15 = [cz_cond_err / 15.0] * 15
    p_1q_y = float(l4["single_qubit_y_error"])
    r0 = float(l5["dark_survival_per_atom"])
    r1 = float(l5["bright_survival_per_atom"])
    p01 = float(l5["flip_0_to_1"])
    p10 = float(l5["flip_1_to_0"])
    sym_flip = 0.5 * (p01 + p10)

    src_file = path.as_posix()
    tag = "upgraded_hardware_target_assumption"
    return dict(
        schema="neutral_atom/shor-noise-profile-v2",
        validation="physical_validation_pending",
        model_conditional_upgraded_target=True,
        upgraded_profile_id=spec["profile_id"],
        upgraded_profile_label=spec["label"],
        hardware_basis=spec["hardware_basis"],
        source_run=src_file,
        l1_feasibility=l1_feasibility,
        loading=dict(connected=l2_connected, mode=loading_mode, p_load=p_load_spec, reservoir_sites=l2_res_sites, source=l2_conn_status),
        rearrangement=dict(connected=rearr_connected, mode=rearrangement_mode, failure_rate=rearr_fail_rate, source=rearr_conn_status),
        transport=dict(
            connected=True,
            per_atom_initially_bound=float(l3["per_atom_initially_bound"]),
            per_atom_conditional_retention=float(l3["per_atom_conditional_retention"]),
            source=tag,
        ),
        cz_gate=dict(
            connected=True,
            conditional_pauli_labels=NONIDENTITY_2Q,
            conditional_pauli_15=cz_pauli_15,
            conditional_error_probability=cz_cond_err,
            leakage_probability=cz_leak,
            total_error_plus_leakage=min(1.0, cz_cond_err + cz_leak),
            duration_s=float(l4.get("cz_duration_s", 302.417633892e-9)),
            source=tag,
        ),
        single_qubit_gate=dict(
            connected=True,
            y_error_probability=p_1q_y,
            duration_s=float(l4.get("single_qubit_duration_s", 100e-9)),
            source=tag,
            status="upgraded_hardware_target_assumption",
        ),
        readout=dict(
            connected=True,
            dark_survival_per_atom=r0,
            bright_survival_per_atom=r1,
            flip_0_to_1=p01,
            flip_1_to_0=p10,
            symmetric_flip_rate=sym_flip,
            exposure_s=float(l5.get("exposure_s", 150e-6)),
            source=tag,
        ),
        qec_target=dict(spec.get("qec_target", {})),
        l1_l5_provenance=dict(
            L1_optics_and_control=dict(
                layer="L1_optics_and_control",
                enters_shor_shot_decision=False,
                connection_status="upgraded_target_envelope_audited",
                source_files=[src_file],
                fields_consumed=["l1_optics.* (SLM mW, ROI um, AOD um, NA, waists)"],
                values=l1_summary,
                feasibility=l1_feasibility,
                default_assumptions=f"UPGRADED HARDWARE TARGET ASSUMPTION ({spec['hardware_basis']}); uncalibrated.",
            ),
            L2_preparation_and_loading=dict(
                layer="L2_preparation_and_loading",
                enters_shor_shot_decision=l2_connected,
                connection_status=l2_conn_status,
                source_files=[src_file],
                fields_consumed=["l2_preparation.p_load", "l2_preparation.temperature_final_uK"],
                values=dict(l2),
                default_assumptions=f"UPGRADED TARGET: {l2.get('cooling_assumption')}",
            ),
            L3_rearrangement=dict(
                layer="L3_rearrangement",
                enters_shor_shot_decision=rearr_connected,
                connection_status=rearr_conn_status,
                source_files=l3_rearr_files or [src_file],
                fields_consumed=l3_rearr_fields,
                values=l3_rearr_values,
                default_assumptions=l3_rearr_note,
            ),
            L3_transport=dict(
                layer="L3_transport",
                enters_shor_shot_decision=True,
                connection_status=tag,
                source_files=[src_file],
                fields_consumed=["l3_transport.per_atom_initially_bound", "l3_transport.per_atom_conditional_retention"],
                values=dict(l3),
                default_assumptions=l3.get("source_note", tag),
            ),
            L4_single_qubit_gate=dict(
                layer="L4_single_qubit_gate",
                enters_shor_shot_decision=True,
                connection_status=tag,
                source_files=[src_file],
                fields_consumed=["l4_gates.single_qubit_y_error"],
                values=dict(y_error_probability=p_1q_y),
                default_assumptions="Upgraded sub-threshold 1Q gate target assumption (uncalibrated).",
            ),
            L4_two_qubit_gate=dict(
                layer="L4_two_qubit_gate",
                enters_shor_shot_decision=True,
                connection_status=tag,
                source_files=[src_file],
                fields_consumed=["l4_gates.cz_conditional_error_probability", "l4_gates.cz_leakage_probability"],
                values=dict(conditional_error_probability=cz_cond_err, leakage_probability=cz_leak),
                default_assumptions="Upgraded sub-threshold 2Q depolarizing + absorbing leakage target assumption (uncalibrated).",
            ),
            L5_readout=dict(
                layer="L5_readout",
                enters_shor_shot_decision=True,
                connection_status=tag,
                source_files=[src_file],
                fields_consumed=["l5_readout.*"],
                values=dict(l5),
                default_assumptions="Upgraded high-NA ORCA-Quest readout target assumption (uncalibrated).",
            ),
            L5_qec_memory=dict(
                layer="L5_qec_memory",
                enters_shor_shot_decision=False,
                connection_status="independent_memory_benchmark_not_coupled_to_shor",
                source_files=[src_file],
                fields_consumed=["qec_target.*"],
                values=dict(spec.get("qec_target", {})),
                default_assumptions="Upgraded target QEC benchmark only; Shor-21 itself remains unencoded physical simulation unless explicitly extrapolated.",
            ),
        ),
        assumptions=[
            f"UPGRADED HARDWARE TARGET ASSUMPTION ({spec['label']}); NOT calibrated on current bench hardware.",
            "All parameters represent the post-upgrade target envelope documented in docs/feasibility-5000-atoms-and-qec-gain.md.",
        ],
        excluded=["hardware_experimental_calibration", "correlated_crosstalk_and_laser_phase_noise"],
    )


def load_l1_l5_noise_profile(
    run_dir: Path,
    *,
    loading_mode: str = "not_connected",
    reservoir_sites: int | None = None,
    rearrangement_mode: str = "not_connected",
    rearrangement_report: Path | None = None,
    rearrangement_scenario: str | None = None,
    rearrangement_trials: int = 60,
    required_atoms: int = 16,
    rearrangement_seed: int = 42,
) -> dict:
    """Read-only L1-L5 extraction with explicit provenance and non-masked unconnected status."""
    if loading_mode not in ("not_connected", "bernoulli_from_l2"):
        raise ValueError(f"unsupported loading_mode: {loading_mode}")
    if rearrangement_mode not in ("not_connected", "external_batch_report", "native_shor_planner"):
        raise ValueError(f"unsupported rearrangement_mode: {rearrangement_mode}")

    run_dir = Path(run_dir)
    if run_dir.is_file() and run_dir.suffix == ".json":
        return load_upgraded_target_noise_profile(
            run_dir,
            loading_mode=loading_mode,
            reservoir_sites=reservoir_sites,
            rearrangement_mode=rearrangement_mode,
            rearrangement_report=rearrangement_report,
            rearrangement_scenario=rearrangement_scenario,
            rearrangement_trials=rearrangement_trials,
            required_atoms=required_atoms,
            rearrangement_seed=rearrangement_seed,
        )
    report_path = run_dir / "report.json"
    mapping_path = run_dir / "L4/mapping.json"
    if not mapping_path.is_file():
        raise FileNotFoundError(f"L4/mapping.json not found under {run_dir}")
    mapping = read(mapping_path)
    report = read(report_path) if report_path.is_file() else {}

    # --- L1 Optics & Fields ---
    l1_power_path = None
    for cand in (run_dir / "L1/ce/power_budget.json", run_dir / "L1/power_budget.json"):
        if cand.is_file():
            l1_power_path = cand
            break
    l1_fields_path = None
    for cand in (run_dir / "L1/ce/calculated_fields.json", run_dir / "L1/calculated_fields.json"):
        if cand.is_file():
            l1_fields_path = cand
            break
    ctrl_table_path = run_dir / "control_table.json"
    l1_files = []
    l1_fields_consumed = []
    l1_summary: dict = {}
    if l1_power_path is not None:
        pb = read(l1_power_path)
        l1_files.append(l1_power_path.relative_to(run_dir).as_posix())
        lasers = pb.get("lasers", {})
        l1_summary["laser_channels"] = sorted(lasers.keys())
        if "static_slm" in lasers:
            l1_summary["static_slm_delivered_mW"] = lasers["static_slm"].get("delivered_mw")
            l1_summary["static_slm_wavelength_nm"] = lasers["static_slm"].get("wavelength_nm")
            l1_summary["static_slm_waist_um"] = lasers["static_slm"].get("waist_input_um")
        if "blue420" in lasers:
            l1_summary["rydberg_420_delivered_mW"] = lasers["blue420"].get("delivered_mw")
            l1_summary["blue420_waist_um"] = lasers["blue420"].get("waist_input_um")
        if "infrared1013" in lasers:
            l1_summary["rydberg_1013_delivered_mW"] = lasers["infrared1013"].get("delivered_mw")
            l1_summary["infrared1013_waist_um"] = lasers["infrared1013"].get("waist_input_um")
        if "local_imaging" in lasers:
            l1_summary["local_imaging_waist_um"] = lasers["local_imaging"].get("waist_input_um")
        l1_fields_consumed.append("lasers.*.delivered_mw (mW), lasers.*.wavelength_nm (nm), lasers.*.waist_input_um (um)")
    if l1_fields_path is not None:
        cf = read(l1_fields_path)
        l1_files.append(l1_fields_path.relative_to(run_dir).as_posix())
        l1_summary["intensity_unit"] = cf.get("intensity_unit", "W/m^2")
        l1_summary["magnetic_unit"] = cf.get("magnetic_unit", "T")
        l1_summary["gate_event_ref"] = cf.get("gate_event_ref")
        l1_summary["n_gate_sites_evaluated"] = len(cf.get("gate_site_fields", {}))
        l1_fields_consumed.append("gate_site_fields.* (W/m^2, T), gate_event_ref")
    if ctrl_table_path.is_file():
        l1_files.append("control_table.json")
        l1_fields_consumed.append("control_table event schedule")
    l1_feasibility = assess_l1_feasibility(
        l1_summary,
        required_atoms=required_atoms,
        reservoir_sites=reservoir_sites,
    )
    l1_prov = dict(
        layer="L1_optics_and_control",
        enters_shor_shot_decision=False,
        connection_status="indirect_upstream_only" if l1_files else "not_present_in_source_run",
        source_files=l1_files,
        fields_consumed=l1_fields_consumed,
        units=dict(power="mW", wavelength="nm", intensity="W/m^2", magnetic_field="T"),
        values=l1_summary,
        feasibility=l1_feasibility,
        default_assumptions=(
            "L1 optical powers and fields influence upstream L4 Raman/Rydberg and L5 camera artifacts only; "
            "L1 static SLM power and beam waist feasibility are audited explicitly in l1_feasibility."
        ),
    )

    # --- L2 Preparation & Loading ---
    prep_path = run_dir / "L2/preparation.json"
    src_load_path = run_dir / "L2/source_loading.json"
    p_load_upstream = None
    l2_files = []
    l2_fields = []
    l2_values: dict = {}
    if prep_path.is_file():
        prep = read(prep_path)
        l2_files.append("L2/preparation.json")
        cooling = prep.get("cooling", {})
        tweezer = prep.get("tweezer", {})
        loading_sec = prep.get("loading", {})
        p_load_upstream = loading_sec.get("p_load")
        l2_values = dict(
            temperature_final_uK=cooling.get("temperature_final_uK"),
            tweezer_depth_mK=tweezer.get("depth_mK"),
            tweezer_power_per_site_mW=tweezer.get("power_per_tweezer_mW"),
            tweezer_wavelength_nm=tweezer.get("wavelength_nm"),
            upstream_p_load=p_load_upstream,
            upstream_n_sites=loading_sec.get("n_sites"),
            upstream_target_needed_atoms=loading_sec.get("target_needed_atoms"),
        )
        l2_fields = [
            "cooling.temperature_final_uK (uK)",
            "tweezer.depth_mK (mK)",
            "tweezer.power_per_tweezer_mW (mW)",
            "loading.p_load (dimensionless)",
            "loading.n_sites",
            "loading.target_needed_atoms",
        ]
    elif src_load_path.is_file():
        sl = read(src_load_path)
        l2_files.append("L2/source_loading.json")
        p_load_upstream = sl.get("single_site_loading_probability")
        l2_values = dict(upstream_p_load=p_load_upstream)
        l2_fields = ["single_site_loading_probability (dimensionless)"]
    elif isinstance(report.get("loading"), dict):
        l2_files.append("report.json")
        p_load_upstream = report["loading"].get("p_load") or report["loading"].get("single_site_probability")
        l2_values = dict(upstream_p_load=p_load_upstream)
        l2_fields = ["loading.*"]

    if loading_mode == "bernoulli_from_l2":
        if p_load_upstream is None or not (0.0 < float(p_load_upstream) <= 1.0):
            raise ValueError(
                f"loading_mode='bernoulli_from_l2' requires valid p_load in L2/preparation.json under {run_dir}"
            )
        if reservoir_sites is None or int(reservoir_sites) < 1:
            raise ValueError("loading_mode='bernoulli_from_l2' requires explicit positive reservoir_sites")
        l2_connected = True
        l2_p_load = float(p_load_upstream)
        l2_res_sites = int(reservoir_sites)
        l2_conn_status = "connected_bernoulli_from_l2_p_load"
        l2_assumption = (
            f"Independent Bernoulli loading per site using p_load={l2_p_load} from L2 across "
            f"explicitly configured reservoir_sites={l2_res_sites} (upstream run used n_sites={l2_values.get('upstream_n_sites')})."
        )
    else:
        l2_connected = False
        l2_p_load = float(p_load_upstream) if p_load_upstream is not None else None
        l2_res_sites = None
        l2_conn_status = "not_connected"
        l2_assumption = (
            "L2 loading is NOT connected to Shor shot decisions (never masked as 1.0 success rate); "
            "full_process_factor_success is therefore null unless L2+L3 are explicitly connected."
        )

    l2_prov = dict(
        layer="L2_preparation_and_loading",
        enters_shor_shot_decision=l2_connected,
        connection_status=l2_conn_status,
        source_files=l2_files,
        fields_consumed=l2_fields,
        units=dict(temperature="uK", trap_depth="mK", power="mW", wavelength="nm", p_load="dimensionless"),
        values=dict(**l2_values, configured_reservoir_sites=l2_res_sites),
        default_assumptions=l2_assumption,
    )

    # --- L3 Rearrangement ---
    rearr_path = run_dir / "L3/rearrangement.json"
    l3_rep_path = run_dir / "L3/report.json"
    l3_rearr_files = []
    l3_rearr_values: dict = {}
    if rearr_path.is_file():
        rd = read(rearr_path)
        l3_rearr_files.append("L3/rearrangement.json")
        l3_rearr_values["upstream_geometry_success"] = rd.get("geometry_success")
        l3_rearr_values["upstream_ready_for_physical_gate"] = rd.get("ready_for_physical_gate")
        l3_rearr_values["upstream_atoms_count"] = len(rd.get("atoms", []))
    if l3_rep_path.is_file():
        lr = read(l3_rep_path)
        l3_rearr_files.append("L3/report.json")
        l3_rearr_values["upstream_strategy"] = lr.get("strategy")
        l3_rearr_values["upstream_min_separation_um"] = lr.get("min_separation_um")

    if rearrangement_mode == "external_batch_report":
        if rearrangement_report is None:
            raise ValueError("rearrangement_mode='external_batch_report' requires rearrangement_report path")
        ext_rearr = _load_external_rearrangement_rate(rearrangement_report, rearrangement_scenario)
        rearr_connected = True
        rearr_fail_rate = ext_rearr["failure_rate"]
        rearr_conn_status = "connected_external_l3_batch_extrapolation"
        l3_rearr_files.append(ext_rearr["source_file"])
        l3_rearr_values.update(ext_rearr)
        rearr_fields = ext_rearr["fields_consumed"]
        rearr_assumption = ext_rearr["note"]
    elif rearrangement_mode == "native_shor_planner":
        p_load_for_rearr = float(l2_p_load) if (l2_p_load is not None and 0.0 < float(l2_p_load) <= 1.0) else 0.5
        res_for_rearr = int(reservoir_sites) if reservoir_sites is not None else max(int(required_atoms) * 3, 44)
        native_rearr = run_native_shor_rearrangement_benchmark(
            required_atoms,
            res_for_rearr,
            p_load=p_load_for_rearr,
            trials=int(rearrangement_trials),
            seed=int(rearrangement_seed),
        )
        rearr_connected = True
        rearr_fail_rate = native_rearr["failure_rate"]
        rearr_conn_status = "connected_native_shor_l3_planner"
        l3_rearr_files.append("code/neutral_atom/layers/l3_rearrangement/planner.py")
        l3_rearr_values.update(native_rearr)
        rearr_fields = [
            f"plan_rearrangement({res_for_rearr} sites -> {required_atoms} Shor targets, p_load={p_load_for_rearr}, trials={rearrangement_trials})"
        ]
        rearr_assumption = native_rearr["note"]
    else:
        rearr_connected = False
        rearr_fail_rate = None
        rearr_conn_status = "not_connected"
        rearr_fields = ["geometry_success (upstream 16->4 layout only, not applied to Shor shots)"] if l3_rearr_files else []
        rearr_assumption = (
            "L3 geometric rearrangement is NOT connected to Shor shots (no native 16-atom Shor "
            "rearrangement solver exists in repo); never masked with a default 1.0 success probability."
        )

    l3_rearr_prov = dict(
        layer="L3_rearrangement",
        enters_shor_shot_decision=rearr_connected,
        connection_status=rearr_conn_status,
        source_files=l3_rearr_files,
        fields_consumed=rearr_fields,
        units=dict(failure_rate="dimensionless", separation="um"),
        values=l3_rearr_values,
        default_assumptions=rearr_assumption,
    )

    # --- L3 Transport ---
    transport_path = run_dir / "L3/transport.json"
    transport_files = []
    transport_fields = []
    if transport_path.is_file():
        t_data = read(transport_path)
        transport_files.append("L3/transport.json")
        if "atoms" in t_data and isinstance(t_data["atoms"], list):
            bound_rates = []
            cond_ret_rates = []
            draws = t_data["retention"]["pair"]["draws"]
            for atom in t_data["atoms"]:
                th = atom.get("thermal", {})
                if th.get("initially_bound") is not None and draws:
                    bound_rates.append(th["initially_bound"] / draws)
                cr = th.get("conditional_retention", {}).get("rate")
                if cr is not None:
                    cond_ret_rates.append(cr)
            p_bound_1 = float(np.mean(bound_rates)) if bound_rates else None
            p_ret_1 = float(np.mean(cond_ret_rates)) if cond_ret_rates else None
            transport_source = "L3/transport.json per-atom thermal mean"
            transport_fields = [
                "atoms[*].thermal.initially_bound / retention.pair.draws",
                "atoms[*].thermal.conditional_retention.rate",
            ]
        else:
            bound_rates, cond_ret_rates = [], []
            for atom_info in t_data.get("atoms", {}).values():
                th = atom_info.get("thermal_reference", {})
                if th.get("samples"):
                    bound_rates.append(th["initially_bound"] / th["samples"])
                    if th["initially_bound"]:
                        cond_ret_rates.append(th["retained"] / th["initially_bound"])
            p_bound_1 = float(np.mean(bound_rates)) if bound_rates else None
            p_ret_1 = float(np.mean(cond_ret_rates)) if cond_ret_rates else None
            transport_source = "L3/transport.json 53S thermal_reference mean"
            transport_fields = [
                "atoms.*.thermal_reference.initially_bound / samples",
                "atoms.*.thermal_reference.retained / initially_bound",
            ]
        transport_connected = p_bound_1 is not None and p_ret_1 is not None
    elif "thermal_counts" in report and report["thermal_counts"]:
        tc = report["thermal_counts"]
        transport_files.append("report.json")
        p_bound_pair = tc["initially_bound_pairs"] / tc["draws"] if tc["draws"] else 0.0
        p_ret_pair = tc["retained_pairs"] / tc["initially_bound_pairs"] if tc["initially_bound_pairs"] else 0.0
        p_bound_1 = float(math.sqrt(max(0.0, p_bound_pair)))
        p_ret_1 = float(math.sqrt(max(0.0, p_ret_pair)))
        transport_source = "report.json thermal_counts sqrt(pair_rate)"
        transport_fields = [
            "thermal_counts.initially_bound_pairs / draws",
            "thermal_counts.retained_pairs / initially_bound_pairs",
        ]
        transport_connected = True
    else:
        p_bound_1 = None
        p_ret_1 = None
        transport_source = "not_connected"
        transport_connected = False

    l3_trans_prov = dict(
        layer="L3_transport",
        enters_shor_shot_decision=transport_connected,
        connection_status="connected_independent_site_extrapolation" if transport_connected else "not_connected",
        source_files=transport_files,
        fields_consumed=transport_fields,
        units=dict(per_atom_initially_bound="dimensionless", per_atom_conditional_retention="dimensionless"),
        values=dict(per_atom_initially_bound=p_bound_1, per_atom_conditional_retention=p_ret_1),
        default_assumptions=(
            "Per-atom binding and conditional transport retention are extrapolated independently across "
            "active Shor atoms from 2-4 atom transport draws; dynamic inter-gate shuttling is not modeled."
            if transport_connected
            else "Transport files missing in source run; marked not_connected instead of assuming 1.0."
        ),
    )

    # --- L4 Two-Qubit CZ Gate ---
    cz_pauli_dict = mapping["cz_conditional_pauli_probabilities"]
    cz_pauli_15 = [float(cz_pauli_dict[label]) for label in NONIDENTITY_2Q]
    cz_cond_err = float(sum(cz_pauli_15))
    cz_leak = float(mapping["leakage_probability_excluded"])
    cz_duration_s = 302.417633892e-9
    cz_duration_source = "default_70s_two_pulse_reference_s"
    cz_distance_m = None
    l4_2q_files = ["L4/mapping.json"]
    l4_2q_fields = [
        "cz_conditional_pauli_probabilities (15 non-identity Pauli rates)",
        "leakage_probability_excluded (dimensionless)",
    ]
    rydberg_path = run_dir / "L4/rydberg_gate.json"
    if rydberg_path.is_file():
        rg = read(rydberg_path)
        l4_2q_files.append("L4/rydberg_gate.json")
        if rg.get("pulse_durations_s"):
            cz_duration_s = float(sum(rg["pulse_durations_s"]))
            cz_duration_source = "L4/rydberg_gate.json sum(pulse_durations_s)"
            l4_2q_fields.append("pulse_durations_s (s)")
        cz_distance_m = rg.get("distance_m")
        if cz_distance_m is not None:
            l4_2q_fields.append("distance_m (m)")
    unknown_terms = []
    budget_path = run_dir / "L4/error_budget.json"
    if budget_path.is_file():
        eb = read(budget_path)
        l4_2q_files.append("L4/error_budget.json")
        unknown_terms = [t["label"] for t in eb.get("terms", []) if t.get("status") == "unknown"]
        l4_2q_fields.append("terms[status=='unknown']")
    l4_2q_prov = dict(
        layer="L4_two_qubit_gate",
        enters_shor_shot_decision=True,
        connection_status="connected_conditional_pauli_plus_absorbing_leakage",
        source_files=l4_2q_files,
        fields_consumed=l4_2q_fields,
        units=dict(probabilities="dimensionless", duration="s", distance="m"),
        values=dict(
            conditional_error_probability=cz_cond_err,
            leakage_probability=cz_leak,
            total_error_plus_leakage=min(1.0, cz_cond_err + cz_leak),
            duration_s=cz_duration_s,
            duration_source=cz_duration_source,
            distance_m=cz_distance_m,
            unknown_dissipation_terms=unknown_terms,
        ),
        default_assumptions=(
            "Conditional 15-Pauli twirl from L4/mapping.json plus absorbing leakage_probability_excluded; "
            "excludes unmodeled intermediate-state scattering, spontaneous decay, and laser phase/intensity noise."
        ),
    )

    # --- L4 Single-Qubit Raman Gate ---
    optics = None
    l4_1q_files = []
    for cand in (run_dir / "L4/raman_schedule.json", run_dir / "L1/optical_schedule.json"):
        if cand.is_file():
            optics = read(cand)
            l4_1q_files.append(cand.relative_to(run_dir).as_posix())
            break
    raman_npz = None
    npz_path = run_dir / "L4/raman_thermal.npz"
    if npz_path.is_file():
        with np.load(npz_path, allow_pickle=False) as z:
            raman_npz = {k: z[k].copy() for k in z.files}
        l4_1q_files.append("L4/raman_thermal.npz")
    raman_info = raman_single_qubit_error(optics, raman_npz)
    raman_connected = raman_info["status"] != "not_provided"
    l4_1q_prov = dict(
        layer="L4_single_qubit_gate",
        enters_shor_shot_decision=raman_connected,
        connection_status="connected_raman_y_error" if raman_connected else "not_connected",
        source_files=l4_1q_files,
        fields_consumed=(
            ["events[kind=='h']", "angle_rad (rad)"] if raman_connected else []
        ),
        units=dict(y_error_probability="dimensionless", mean_abs_angle_error="rad", duration="s"),
        values=dict(
            y_error_probability=float(raman_info["probability"]) if raman_connected else None,
            mean_abs_angle_error_rad=float(raman_info["mean_abs_angle_error_rad"]) if raman_connected else None,
            duration_s=100e-9,
            events_used=raman_info["events_used"],
        ),
        default_assumptions=(
            "Post-1Q independent Y-error p_Y = <sin^2((theta - pi/2)/2)> from Raman ensemble; duration 100 ns is nominal."
            if raman_connected
            else "No L4 Raman schedule/ensemble in source run; 1Q gate noise is NOT connected (not masked as verified zero error)."
        ),
    )

    # --- L5 Readout ---
    cam_path = run_dir / "L5/camera.json"
    camera = read(cam_path) if cam_path.is_file() else report.get("camera")
    l5_ro_files = []
    l5_ro_fields = []
    if camera is not None and "sites" in camera:
        l5_ro_files.append("L5/camera.json" if cam_path.is_file() else "report.json:camera")
        base_surv = float(
            report.get("readout", {}).get(
                "survival_before_imaging_heat",
                math.sqrt(max(0.0, camera["pair_retention_by_state"][0])),
            )
        )
        bright_recoil = float(np.mean([s["bright_recoil_retention"] for s in camera["sites"].values()]))
        r0 = float(np.clip(base_surv, 0.0, 1.0))
        r1 = float(np.clip(base_surv * bright_recoil, 0.0, 1.0))
        p01, p10 = _asymmetric_bit_flip_from_calibration(camera["calibration_counts"])
        sym_flip = camera_readout_flip_rate(camera)["probability"]
        exposure_s = float(camera.get("exposure_s", 150e-6))
        readout_source = "L5/camera.json single-site recoil retention and calibration_counts"
        l5_ro_fields = [
            "sites.*.bright_recoil_retention",
            "calibration_counts (4x4 -> marginal p01, p10)",
            "exposure_s (s)",
            "report.readout.survival_before_imaging_heat",
        ]
        readout_connected = True
    elif isinstance(report.get("readout"), dict) and "survival_per_atom" in report["readout"]:
        ro = report["readout"]
        l5_ro_files.append("report.json:readout")
        r0 = r1 = float(ro["survival_per_atom"])
        p01 = p10 = sym_flip = float(ro.get("flip_per_atom", 0.0))
        exposure_s = 150e-6
        readout_source = "report.json independent parametric readout"
        l5_ro_fields = ["readout.survival_per_atom", "readout.flip_per_atom"]
        readout_connected = True
    else:
        r0 = r1 = p01 = p10 = sym_flip = None
        exposure_s = 150e-6
        readout_source = "not_connected"
        readout_connected = False

    l5_ro_prov = dict(
        layer="L5_readout",
        enters_shor_shot_decision=readout_connected,
        connection_status="connected_independent_site_camera" if readout_connected else "not_connected",
        source_files=l5_ro_files,
        fields_consumed=l5_ro_fields,
        units=dict(survival="dimensionless", flip_rates="dimensionless", exposure="s"),
        values=dict(
            dark_survival_per_atom=r0,
            bright_survival_per_atom=r1,
            flip_0_to_1=p01,
            flip_1_to_0=p10,
            symmetric_flip_rate=sym_flip,
            exposure_s=exposure_s,
        ),
        default_assumptions=(
            "Per-qubit dark/bright survival and marginal bit-flip rates from 2-atom camera calibration "
            "applied independently across the m measured control qubits (no multi-site optical crosstalk)."
            if readout_connected
            else "No camera/readout artifact found in source run; marked not_connected instead of assuming 1.0."
        ),
    )

    # --- L5 QEC Memory (provenance only; never coupled to physical Shor) ---
    comp_path = run_dir / "L5/comparison.json"
    comp_data = read(comp_path) if comp_path.is_file() else report.get("comparison")
    l5_qec_prov = dict(
        layer="L5_qec_memory",
        enters_shor_shot_decision=False,
        connection_status="independent_memory_benchmark_not_coupled_to_shor" if comp_data else "not_present_in_source_run",
        source_files=["L5/comparison.json"] if comp_path.is_file() else (["report.json:comparison"] if comp_data else []),
        fields_consumed=["distance", "rounds", "duration_s", "bases.x", "bases.z"] if comp_data else [],
        units=dict(duration="s", logical_error_rate="dimensionless"),
        values=(
            dict(
                distance=comp_data.get("distance"),
                rounds=comp_data.get("rounds"),
                duration_s=comp_data.get("duration_s"),
                x_encoded_rate=comp_data.get("bases", {}).get("x", {}).get("encoded", {}).get("rate"),
                z_encoded_rate=comp_data.get("bases", {}).get("z", {}).get("encoded", {}).get("rate"),
                bare_exact=comp_data.get("bare_exact"),
            )
            if comp_data
            else {}
        ),
        default_assumptions=(
            "Single-patch or multi-patch d=3 surface-code memory is an independent storage benchmark; "
            "Shor-21 is NOT executed with logical gates, cross-patch lattice surgery, or syndrome decoding."
        ),
    )

    excluded = list(mapping.get("excluded", []))
    assumptions = [
        "L1 optical power/field artifacts enter upstream L4/L5 models only and do not clip per-shot Shor FOV/power/AOD.",
        "L3 transport survival is extrapolated independently per qubit from 2-4 atom transport statistics.",
        "L4 CZ noise uses conditional 15-Pauli twirling from L4/mapping.json plus absorbing leakage_probability_excluded.",
        "In beauregard_gate_budget_surrogate mode, modular exponentiation noise is an aggregate gate-budget surrogate from the 13-qubit Beauregard compiler (NOT gate-by-gate 16-qubit 5+11 execution).",
        "L5 readout applies per-qubit dark/bright survival and marginal flip rates independently across the m measured control qubits.",
    ]
    return dict(
        schema="neutral_atom/shor-noise-profile-v2",
        validation="physical_validation_pending",
        source_run=run_dir.as_posix(),
        l1_feasibility=l1_feasibility,
        loading=dict(
            connected=l2_connected,
            mode=loading_mode,
            p_load=l2_p_load,
            reservoir_sites=l2_res_sites,
            source=l2_conn_status,
        ),
        rearrangement=dict(
            connected=rearr_connected,
            mode=rearrangement_mode,
            failure_rate=rearr_fail_rate,
            source=rearr_conn_status,
        ),
        transport=dict(
            connected=transport_connected,
            per_atom_initially_bound=p_bound_1,
            per_atom_conditional_retention=p_ret_1,
            source=transport_source,
        ),
        cz_gate=dict(
            connected=True,
            conditional_pauli_labels=NONIDENTITY_2Q,
            conditional_pauli_15=cz_pauli_15,
            conditional_error_probability=cz_cond_err,
            leakage_probability=cz_leak,
            total_error_plus_leakage=min(1.0, cz_cond_err + cz_leak),
            duration_s=cz_duration_s,
            source=mapping.get("source", "L4/mapping.json"),
        ),
        single_qubit_gate=dict(
            connected=raman_connected,
            y_error_probability=float(raman_info["probability"]) if raman_connected else 0.0,
            duration_s=100e-9,
            source=raman_info["source"],
            status=raman_info["status"],
        ),
        readout=dict(
            connected=readout_connected,
            dark_survival_per_atom=r0,
            bright_survival_per_atom=r1,
            flip_0_to_1=p01,
            flip_1_to_0=p10,
            symmetric_flip_rate=sym_flip,
            exposure_s=exposure_s,
            source=readout_source,
        ),
        l1_l5_provenance=dict(
            L1_optics_and_control=l1_prov,
            L2_preparation_and_loading=l2_prov,
            L3_rearrangement=l3_rearr_prov,
            L3_transport=l3_trans_prov,
            L4_single_qubit_gate=l4_1q_prov,
            L4_two_qubit_gate=l4_2q_prov,
            L5_readout=l5_ro_prov,
            L5_qec_memory=l5_qec_prov,
        ),
        assumptions=assumptions,
        excluded=excluded,
    )


def apply_noise_overrides(profile: dict, overrides: dict | None = None) -> dict:
    """Return a modified copy of a noise profile for controlled sensitivity sweeps."""
    p = copy.deepcopy(profile)
    if not overrides:
        return p
    if "cz_error_scale" in overrides:
        scale = float(overrides["cz_error_scale"])
        if scale < 0:
            raise ValueError("cz_error_scale must be non-negative")
        arr = np.asarray(p["cz_gate"]["conditional_pauli_15"], dtype=float) * scale
        total = float(arr.sum())
        if total > 1.0:
            arr = arr / total
            total = 1.0
        p["cz_gate"]["conditional_pauli_15"] = arr.tolist()
        p["cz_gate"]["conditional_error_probability"] = total
    if "leakage_scale" in overrides:
        scale = float(overrides["leakage_scale"])
        if scale < 0:
            raise ValueError("leakage_scale must be non-negative")
        p["cz_gate"]["leakage_probability"] = float(np.clip(p["cz_gate"]["leakage_probability"] * scale, 0.0, 1.0))
    if "cz_total_error_override" in overrides:
        target = float(overrides["cz_total_error_override"])
        if not 0.0 <= target <= 1.0:
            raise ValueError("cz_total_error_override must be in [0, 1]")
        base_cond = p["cz_gate"]["conditional_error_probability"]
        base_leak = p["cz_gate"]["leakage_probability"]
        base_sum = base_cond + base_leak
        if base_sum > 0:
            ratio = target / base_sum
            arr = np.asarray(p["cz_gate"]["conditional_pauli_15"], dtype=float) * ratio
            p["cz_gate"]["conditional_pauli_15"] = arr.tolist()
            p["cz_gate"]["conditional_error_probability"] = float(arr.sum())
            p["cz_gate"]["leakage_probability"] = float(np.clip(base_leak * ratio, 0.0, 1.0))
        else:
            p["cz_gate"]["conditional_pauli_15"] = [target / 15.0] * 15
            p["cz_gate"]["conditional_error_probability"] = target
            p["cz_gate"]["leakage_probability"] = 0.0
    p["cz_gate"]["total_error_plus_leakage"] = min(
        1.0, p["cz_gate"]["conditional_error_probability"] + p["cz_gate"]["leakage_probability"]
    )
    if "single_qubit_scale" in overrides:
        scale = float(overrides["single_qubit_scale"])
        p["single_qubit_gate"]["y_error_probability"] = float(
            np.clip(p["single_qubit_gate"]["y_error_probability"] * scale, 0.0, 1.0)
        )
    if "transport_retention_override" in overrides:
        val = float(overrides["transport_retention_override"])
        p["transport"]["connected"] = True
        p["transport"]["per_atom_initially_bound"] = 1.0
        p["transport"]["per_atom_conditional_retention"] = float(np.clip(val, 0.0, 1.0))
    if "readout_bright_retention_override" in overrides:
        val = float(overrides["readout_bright_retention_override"])
        p["readout"]["connected"] = True
        p["readout"]["bright_survival_per_atom"] = float(np.clip(val, 0.0, 1.0))
        dark_cur = p["readout"].get("dark_survival_per_atom")
        dark_base = float(dark_cur) if dark_cur is not None else 0.0
        p["readout"]["dark_survival_per_atom"] = max(dark_base, float(np.clip(val, 0.0, 1.0)))
    if "readout_flip_override" in overrides:
        val = float(overrides["readout_flip_override"])
        p["readout"]["connected"] = True
        p["readout"]["flip_0_to_1"] = p["readout"]["flip_1_to_0"] = p["readout"]["symmetric_flip_rate"] = float(
            np.clip(val, 0.0, 0.5)
        )
    return p


def _pre_iqft_branches(N: int, a: int, m_count: int, n_work: int) -> tuple[np.ndarray, list[np.ndarray]]:
    """Exact post-modexp counting-register pure branches indexed by work-register remainder b."""
    Q = 1 << m_count
    state_idx = np.ones(Q, dtype=np.int64)
    for k in range(m_count):
        exponent = 1 << (m_count - 1 - k)
        a_pow = pow(a, exponent, N)
        if a_pow == 1:
            continue
        perm = controlled_modmul_permutation(a_pow, N, n_work)
        bit_pos = m_count - 1 - k
        ctrl_mask = ((np.arange(Q) >> bit_pos) & 1) == 1
        state_idx[ctrl_mask] = perm[state_idx[ctrl_mask]]
    unique_b = np.unique(state_idx)
    weights = []
    branches = []
    for b in unique_b:
        mask = state_idx == b
        count = int(mask.sum())
        vec = np.zeros(Q, dtype=np.complex128)
        vec[mask] = 1.0 / math.sqrt(count)
        weights.append(count / Q)
        branches.append(vec)
    weights_arr = np.asarray(weights, dtype=float)
    weights_arr /= weights_arr.sum()
    return weights_arr, branches


def _rate_record(successes: int, total: int) -> dict | None:
    if total == 0:
        return None
    stat = interval(successes, total)
    return dict(successes=successes, total=total, rate=stat["rate"], wilson95=stat["wilson95"])


def run_noisy_shor(
    N: int,
    a: int,
    m: int | None,
    noise_profile: dict,
    *,
    noise_scope: str = "beauregard_gate_budget_surrogate",
    shots: int = 1000,
    seed: int = 42,
    max_multiplier: int = 4,
    gate_budget: dict | None = None,
) -> dict:
    """Run Monte Carlo quantum-trajectory Shor with full-process 10-bucket accounting."""
    if noise_scope == "ideal":
        return run_ideal_shor(N, a, m, shots=shots, seed=seed, max_multiplier=max_multiplier)
    if noise_scope not in SUPPORTED_NOISE_SCOPES:
        raise ValueError(f"unsupported noise_scope: {noise_scope}")

    is_surrogate = noise_scope in ("beauregard_gate_budget_surrogate", "full_compiled_gate_budget")
    canonical_scope = "beauregard_gate_budget_surrogate" if is_surrogate else "qft_only"

    n_work, m_count = validate_shor_inputs(N, a, m)
    Q = 1 << m_count
    if gate_budget is None:
        gate_budget = compile_shor_gate_budget(
            N,
            a,
            m_count,
            cz_duration_s=noise_profile["cz_gate"]["duration_s"],
            one_q_duration_s=noise_profile["single_qubit_gate"]["duration_s"],
            readout_duration_s=noise_profile["readout"]["exposure_s"],
        )

    # Physical atoms active during preparation/transport in this execution model
    active_atoms = (
        gate_budget["beauregard_total_qubits"] if is_surrogate else (m_count + n_work)
    )

    weights, branches = _pre_iqft_branches(N, a, m_count, n_work)
    branch_cdf = np.cumsum(weights)
    branch_cdf[-1] = 1.0
    iqft_ops = inverse_qft_native_ops(m_count, start_qubit=0)
    bit_order_audit = verify_iqft_bit_order(m_count)

    ideal_probs = np.zeros(Q, dtype=float)
    for w, vec in zip(weights, branches, strict=True):
        ideal_probs += w * (np.abs(np.fft.fft(vec) / math.sqrt(Q)) ** 2)
    exact_ideal = distribution_metrics(ideal_probs, N, a, max_multiplier=max_multiplier)
    baseline = random_baseline_stats(N, a, m_count, max_multiplier=max_multiplier)

    # Unpack connection flags & parameters (never silently invent 1.0 for unconnected layers)
    loading_cfg = noise_profile.get("loading", {})
    loading_connected = bool(loading_cfg.get("connected", False))
    p_load = loading_cfg.get("p_load")
    reservoir_sites = loading_cfg.get("reservoir_sites")

    rearr_cfg = noise_profile.get("rearrangement", {})
    rearr_connected = bool(rearr_cfg.get("connected", False))
    rearr_fail_rate = rearr_cfg.get("failure_rate")

    trans_cfg = noise_profile.get("transport", {})
    trans_connected = bool(trans_cfg.get("connected", trans_cfg.get("per_atom_initially_bound") is not None))
    p_bound_1 = trans_cfg.get("per_atom_initially_bound")
    p_ret_1 = trans_cfg.get("per_atom_conditional_retention")

    cz_leak = float(noise_profile["cz_gate"]["leakage_probability"])
    cz_pauli_15 = np.asarray(noise_profile["cz_gate"]["conditional_pauli_15"], dtype=float)
    cz_cond_err = float(cz_pauli_15.sum())
    cz_cdf = np.cumsum(cz_pauli_15) / cz_cond_err if cz_cond_err > 0 else None
    if cz_cdf is not None:
        cz_cdf[-1] = 1.0

    one_q_cfg = noise_profile.get("single_qubit_gate", {})
    one_q_connected = bool(one_q_cfg.get("connected", one_q_cfg.get("status") != "not_provided"))
    p_1q_y = float(one_q_cfg.get("y_error_probability", 0.0)) if one_q_connected else 0.0

    ro_cfg = noise_profile.get("readout", {})
    ro_connected = bool(ro_cfg.get("connected", ro_cfg.get("dark_survival_per_atom") is not None))
    r0 = ro_cfg.get("dark_survival_per_atom")
    r1 = ro_cfg.get("bright_survival_per_atom")
    p01 = ro_cfg.get("flip_0_to_1")
    p10 = ro_cfg.get("flip_1_to_0")

    # Stage budgets for 13-qubit Beauregard gate-budget surrogate
    modexp_cz_total = gate_budget["modexp_totals"]["cz_count"]
    modexp_1q_total = gate_budget["modexp_totals"]["single_qubit_count"]
    modexp_stage_surv = (
        math.exp(modexp_cz_total * math.log1p(-cz_leak))
        if cz_leak < 1.0
        else (1.0 if modexp_cz_total == 0 else 0.0)
    )
    modexp_clean_prob = (
        math.exp(
            modexp_cz_total * math.log1p(-min(cz_cond_err, 1.0 - 1e-15))
            + modexp_1q_total * math.log1p(-min(p_1q_y, 1.0 - 1e-15))
        )
        if (cz_cond_err < 1.0 and p_1q_y < 1.0)
        else (1.0 if (modexp_cz_total == 0 and modexp_1q_total == 0) else 0.0)
    )

    rng = np.random.default_rng(seed)
    counts = dict(
        loading_insufficient=0,
        rearrangement_failed=0,
        transport_initially_unbound=0,
        transport_loss=0,
        gate_leakage=0,
        readout_loss=0,
        readout_error=0,
        gate_error=0,
        continued_fraction_failed=0,
        factor_recovered=0,
    )
    observed_hist = np.zeros(Q, dtype=int)
    post_cache: dict[int, dict] = {}
    attempts_rows = []
    layout_ready = 0
    readable = 0
    direct_order_hits = 0
    direct_factor_hits = 0
    ext_factor_hits = 0
    shots_with_gate_fault = 0
    shots_with_readout_flip = 0

    def _blank_row(shot_idx: int, status: str) -> dict:
        return dict(
            attempt=shot_idx,
            measured_bits="",
            measured_y="",
            true_y="",
            convergent_r="",
            direct_order_valid=0,
            direct_factors="",
            extended_factors="",
            had_gate_fault=0,
            readout_flipped=0,
            terminal_status=status,
        )

    for shot_idx in range(1, shots + 1):
        # 1. L2 Bernoulli loading (only when explicitly connected)
        if loading_connected:
            loaded_atoms = int(rng.binomial(int(reservoir_sites), float(p_load)))
            if loaded_atoms < active_atoms:
                status = "loading_insufficient"
                counts[status] += 1
                attempts_rows.append(_blank_row(shot_idx, status))
                continue

        # 2. L3 geometric rearrangement (only when explicitly connected)
        if rearr_connected and float(rearr_fail_rate) > 0.0 and rng.random() < float(rearr_fail_rate):
            status = "rearrangement_failed"
            counts[status] += 1
            attempts_rows.append(_blank_row(shot_idx, status))
            continue

        layout_ready += 1

        # 3. L3 transport binding & retention across active_atoms (only when connected)
        if trans_connected:
            if float(p_bound_1) < 1.0 and np.any(rng.random(active_atoms) >= float(p_bound_1)):
                status = "transport_initially_unbound"
                counts[status] += 1
                attempts_rows.append(_blank_row(shot_idx, status))
                continue
            if float(p_ret_1) < 1.0 and np.any(rng.random(active_atoms) >= float(p_ret_1)):
                status = "transport_loss"
                counts[status] += 1
                attempts_rows.append(_blank_row(shot_idx, status))
                continue

        # 4. Sample exact post-modexp branch (deferred measurement on work register)
        b_idx = int(np.searchsorted(branch_cdf, rng.random(), side="right"))
        psi = branches[b_idx].copy()
        had_gate_fault = False

        # 5. Initial Hadamard 1Q errors on m_count qubits
        if p_1q_y > 0.0:
            flips = rng.random(m_count) < p_1q_y
            if np.any(flips):
                had_gate_fault = True
                for q in np.flatnonzero(flips):
                    psi = apply_1q(psi, m_count, int(q), Y_MAT)

        # 6. Modexp compiled gate-budget surrogate (13-qubit Beauregard budget)
        leaked = False
        depolarized_to_uniform = False
        if is_surrogate:
            if cz_leak > 0.0 and rng.random() >= modexp_stage_surv:
                leaked = True
            elif modexp_clean_prob < 1.0:
                if modexp_clean_prob < 1e-6:
                    depolarized_to_uniform = True
                    had_gate_fault = True
                elif rng.random() >= modexp_clean_prob:
                    had_gate_fault = True
                    expected_faults = max(1, int(round(modexp_cz_total * cz_cond_err + modexp_1q_total * p_1q_y)))
                    if expected_faults >= 2 * m_count:
                        depolarized_to_uniform = True
                    else:
                        for _ in range(expected_faults):
                            q = int(rng.integers(0, m_count))
                            pauli_key = ("X", "Y", "Z")[int(rng.integers(0, 3))]
                            psi = apply_1q(psi, m_count, q, PAULI_1Q[pauli_key])

        if leaked:
            status = "gate_leakage"
            counts[status] += 1
            attempts_rows.append(_blank_row(shot_idx, status))
            continue

        # 7. Native 1Q+CZ inverse QFT gate-by-gate on m_count control qubits
        if depolarized_to_uniform:
            iqft_cz = gate_budget["iqft_totals"]["cz_count"]
            iqft_surv = math.exp(iqft_cz * math.log1p(-cz_leak)) if cz_leak < 1.0 else 0.0
            if cz_leak > 0.0 and rng.random() >= iqft_surv:
                leaked = True
        else:
            for op in iqft_ops:
                kind = op[0]
                if kind == "h":
                    psi = apply_1q(psi, m_count, op[1], H_MAT)
                    if p_1q_y > 0.0 and rng.random() < p_1q_y:
                        had_gate_fault = True
                        psi = apply_1q(psi, m_count, op[1], Y_MAT)
                elif kind == "p":
                    psi = apply_1q(psi, m_count, op[1], phase_gate(op[2]))
                    if p_1q_y > 0.0 and rng.random() < p_1q_y:
                        had_gate_fault = True
                        psi = apply_1q(psi, m_count, op[1], Y_MAT)
                elif kind == "rz":
                    psi = apply_1q(psi, m_count, op[1], rz_gate(op[2]))
                    if p_1q_y > 0.0 and rng.random() < p_1q_y:
                        had_gate_fault = True
                        psi = apply_1q(psi, m_count, op[1], Y_MAT)
                elif kind == "cz":
                    q0, q1 = op[1], op[2]
                    if cz_leak > 0.0 and rng.random() < cz_leak:
                        leaked = True
                        break
                    psi = apply_cz(psi, m_count, q0, q1)
                    if cz_cond_err > 0.0 and rng.random() < cz_cond_err:
                        had_gate_fault = True
                        p_idx = int(np.searchsorted(cz_cdf, rng.random(), side="right"))
                        label = NONIDENTITY_2Q[p_idx]
                        if label[0] != "I":
                            psi = apply_1q(psi, m_count, q0, PAULI_1Q[label[0]])
                        if label[1] != "I":
                            psi = apply_1q(psi, m_count, q1, PAULI_1Q[label[1]])
                elif kind == "gphase":
                    psi *= np.exp(1j * op[1])

        if leaked:
            status = "gate_leakage"
            counts[status] += 1
            attempts_rows.append(_blank_row(shot_idx, status))
            continue

        # 8. Born measurement on m_count qubits
        if depolarized_to_uniform:
            true_y = int(rng.integers(0, Q))
        else:
            probs = np.abs(psi) ** 2
            probs /= probs.sum()
            cdf = np.cumsum(probs)
            cdf[-1] = 1.0
            true_y = int(np.searchsorted(cdf, rng.random(), side="right"))

        # 9. L5 per-qubit dark/bright readout survival & asymmetric misclassification
        true_bits = [(true_y >> (m_count - 1 - q)) & 1 for q in range(m_count)]
        if ro_connected:
            surv_probs = np.array([float(r1) if b else float(r0) for b in true_bits], dtype=float)
            if np.any(rng.random(m_count) >= surv_probs):
                status = "readout_loss"
                counts[status] += 1
                attempts_rows.append(_blank_row(shot_idx, status))
                continue
            flip_probs = np.array([float(p10) if b else float(p01) for b in true_bits], dtype=float)
            flips = rng.random(m_count) < flip_probs
            obs_y = 0
            for b, fl in zip(true_bits, flips, strict=True):
                obs_y = (obs_y << 1) | (b ^ int(fl))
            readout_flipped = obs_y != true_y
        else:
            obs_y = true_y
            readout_flipped = False

        readable += 1
        if had_gate_fault:
            shots_with_gate_fault += 1
        if readout_flipped:
            shots_with_readout_flip += 1
        observed_hist[obs_y] += 1
        if obs_y not in post_cache:
            post_cache[obs_y] = continued_fraction_factor(obs_y, Q, N, a, max_multiplier=max_multiplier)
        post = post_cache[obs_y]
        if post["direct_order_valid"]:
            direct_order_hits += 1
        if post["direct_factors"] is not None:
            direct_factor_hits += 1
        if post["extended_factors"] is not None:
            ext_factor_hits += 1
            status = "factor_recovered"
        elif readout_flipped:
            status = "readout_error"
        elif had_gate_fault:
            status = "gate_error"
        else:
            status = "continued_fraction_failed"
        counts[status] += 1
        attempts_rows.append(
            dict(
                attempt=shot_idx,
                measured_bits=format(obs_y, f"0{m_count}b"),
                measured_y=obs_y,
                true_y=true_y,
                convergent_r=post["convergent_denominator"],
                direct_order_valid=int(post["direct_order_valid"]),
                direct_factors="x".join(map(str, post["direct_factors"])) if post["direct_factors"] else "",
                extended_factors="x".join(map(str, post["extended_factors"])) if post["extended_factors"] else "",
                had_gate_fault=int(had_gate_fault),
                readout_flipped=int(readout_flipped),
                terminal_status=status,
            )
        )

    assert sum(counts.values()) == shots

    cond_period = _rate_record(direct_order_hits, readable)
    cond_direct = _rate_record(direct_factor_hits, readable)
    cond_ext = _rate_record(ext_factor_hits, readable)
    given_layout_direct = _rate_record(direct_factor_hits, layout_ready)
    given_layout_ext = _rate_record(ext_factor_hits, layout_ready)
    all_attempts_direct = _rate_record(direct_factor_hits, shots)
    all_attempts_ext = _rate_record(ext_factor_hits, shots)

    unconnected_for_full = []
    if not loading_connected:
        unconnected_for_full.append("L2_preparation_and_loading")
    if not rearr_connected:
        unconnected_for_full.append("L3_rearrangement")
    if not trans_connected:
        unconnected_for_full.append("L3_transport")
    if not ro_connected:
        unconnected_for_full.append("L5_readout")

    if not unconnected_for_full:
        full_direct = all_attempts_direct
        full_ext = all_attempts_ext
        full_na_reason = None
    else:
        full_direct = None
        full_ext = None
        full_na_reason = (
            "Unconnected upstream/readout layers ("
            + ", ".join(unconnected_for_full)
            + "); not masked with 1.0 default success rates."
        )

    est_runtime_per_attempt = (
        gate_budget["full_circuit_totals"]["estimated_beauregard_runtime_s"]
        if is_surrogate
        else (
            gate_budget["iqft_totals"]["cz_count"] * noise_profile["cz_gate"]["duration_s"]
            + noise_profile["readout"]["exposure_s"]
        )
    )
    gl_rate_direct = given_layout_direct["rate"] if given_layout_direct else 0.0
    gl_rate_ext = given_layout_ext["rate"] if given_layout_ext else 0.0
    exp_attempts_direct = (1.0 / gl_rate_direct) if gl_rate_direct > 0 else None
    exp_attempts_ext = (1.0 / gl_rate_ext) if gl_rate_ext > 0 else None

    stage_status = dict(
        L1_optics_and_control=noise_profile.get("l1_l5_provenance", {})
        .get("L1_optics_and_control", {})
        .get("connection_status", "not_connected"),
        L2_preparation_and_loading="connected" if loading_connected else "not_connected",
        L3_rearrangement="connected" if rearr_connected else "not_connected",
        L3_transport="connected" if trans_connected else "not_connected",
        L4_single_qubit_gate="connected" if one_q_connected else "not_connected",
        L4_two_qubit_gate="connected",
        L5_readout="connected" if ro_connected else "not_connected",
        L5_qec_memory="independent_memory_benchmark_not_coupled_to_shor",
    )

    resource_accounting = dict(
        algorithm_circuit_qubits=m_count + n_work,
        algorithm_work_qubits=n_work,
        algorithm_control_qubits=m_count,
        compiler_architecture="beauregard_2003_2n_plus_3_sequential_control",
        compiler_resource_qubits=gate_budget["beauregard_total_qubits"],
        actually_simulated_statevector_qubits=m_count,
        active_atoms_for_loading_and_transport=active_atoms,
        simulation_execution_kind=(
            "deferred_measurement_control_statevector_plus_13q_beauregard_aggregate_gate_budget_surrogate"
            if is_surrogate
            else "deferred_measurement_control_statevector_plus_gate_by_gate_native_iqft_only"
        ),
        is_gate_by_gate_algorithm_execution=False,
        iqft_is_gate_by_gate=True,
        modexp_noise_mode="13q_beauregard_aggregate_surrogate" if is_surrogate else "excluded_noiseless_deferred_branches",
        non_equivalence_note=(
            f"Algorithm circuit has {m_count + n_work} qubits ({n_work} work + {m_count} control); "
            f"Beauregard compiler uses {gate_budget['beauregard_total_qubits']} qubits (2n+3); "
            f"this trajectory run evolves an {m_count}-qubit deferred-measurement control statevector "
            + (
                f"with aggregate modexp noise scaled by the {gate_budget['beauregard_total_qubits']}-qubit "
                "Beauregard gate budget (NOT gate-by-gate 16-qubit execution)."
                if is_surrogate
                else "with gate-by-gate noisy native 1Q+CZ inverse QFT ONLY (modular exponentiation gate noise excluded)."
            )
        ),
    )

    result = dict(
        schema="neutral_atom/shor-result-v2",
        validation="physical_validation_pending",
        scope=f"noisy_shor_{canonical_scope}",
        noise_scope=canonical_scope,
        requested_noise_scope=noise_scope,
        modulus=N,
        base=a,
        counting_qubits=m_count,
        work_qubits=n_work,
        total_qubits=m_count + n_work,
        active_atoms_for_transport=active_atoms,
        resource_accounting=resource_accounting,
        qec_execution_status=dict(
            shor_is_error_corrected=False,
            status="physical_level_simulation_only_no_logical_shor_gates_or_cross_patch_decoding",
            five_logical_memory_coupled=False,
        ),
        stage_connection_status=stage_status,
        order_and_bit_order_audit=dict(
            base_order_r=exact_ideal["true_order_diagnostic"],
            stage_multipliers=gate_budget["stages"],
            bit_order_audit=bit_order_audit,
        ),
        attempts=shots,
        layout_ready_shots=layout_ready,
        readable_shots=readable,
        seed=seed,
        max_multiplier=max_multiplier,
        gate_budget_summary=gate_budget["full_circuit_totals"],
        exact_ideal_theory=exact_ideal,
        random_baseline=baseline,
        terminal_counts=counts,
        diagnostic_counts=dict(
            shots_with_gate_fault=shots_with_gate_fault,
            shots_with_readout_flip=shots_with_readout_flip,
            direct_order_hits=direct_order_hits,
            direct_factor_hits=direct_factor_hits,
            extended_factor_hits=ext_factor_hits,
        ),
        conditional_period_extraction=cond_period,
        conditional_factor_success_direct=cond_direct,
        conditional_factor_success_extended=cond_ext,
        given_layout_factor_success_direct=given_layout_direct,
        given_layout_factor_success_extended=given_layout_ext,
        all_attempts_factor_success_direct=all_attempts_direct,
        all_attempts_factor_success_extended=all_attempts_ext,
        full_process_factor_success_direct=full_direct,
        full_process_factor_success_extended=full_ext,
        full_process_not_available_reason=full_na_reason,
        expected_attempts_to_factor_direct=exp_attempts_direct,
        expected_attempts_to_factor_extended=exp_attempts_ext,
        estimated_wall_time_per_attempt_s=est_runtime_per_attempt,
        estimated_expected_wall_time_direct_s=(
            exp_attempts_direct * est_runtime_per_attempt if exp_attempts_direct is not None else None
        ),
        assumptions=noise_profile["assumptions"],
        excluded=noise_profile["excluded"],
    )
    distribution = dict(
        schema="neutral_atom/shor-noisy-distribution-v1",
        modulus=N,
        base=a,
        counting_qubits=m_count,
        Q=Q,
        ideal_probabilities=[float(p) for p in ideal_probs],
        observed_counts=observed_hist.tolist(),
        readable_shots=readable,
    )
    return dict(
        result=result,
        distribution=distribution,
        attempts=attempts_rows,
        noise_profile=noise_profile,
        gate_budget=gate_budget,
    )


def execute_shor(
    config_path: Path | None,
    out_dir: Path,
    *,
    ideal_only: bool = False,
    physics_run: Path | None = None,
    noise_scope: str | None = None,
    base_override: int | None = None,
    shots_override: int | None = None,
    seed_override: int | None = None,
    noise_overrides: dict | None = None,
) -> dict:
    """Unified entry point for ideal or L1-L5 noisy Shor into a fresh run directory."""
    from ....runner import atomic_publish, write_run_metadata

    cfg = (
        read(Path(config_path))
        if config_path is not None
        else dict(
            schema="neutral_atom/shor-config-v1",
            modulus=21,
            base=2,
            counting_qubits=10,
            shots=2000,
            seed=42,
            max_multiplier=4,
            noise_scope="ideal",
            physics_run=None,
            decimal_resource_modulus=10403,
        )
    )
    if base_override is not None:
        cfg["base"] = int(base_override)
    if shots_override is not None:
        cfg["shots"] = int(shots_override)
    if seed_override is not None:
        cfg["seed"] = int(seed_override)
    if physics_run is not None:
        cfg["physics_run"] = str(Path(physics_run).resolve())
    if ideal_only:
        cfg["noise_scope"] = "ideal"
        cfg["physics_run"] = None
    elif noise_scope is not None:
        cfg["noise_scope"] = noise_scope
    elif cfg.get("physics_run") and cfg.get("noise_scope", "ideal") == "ideal":
        cfg["noise_scope"] = "beauregard_gate_budget_surrogate"

    check("shor_config", cfg)
    scope = cfg.get("noise_scope", "ideal")
    if scope != "ideal" and not cfg.get("physics_run"):
        raise ValueError(f"noise_scope={scope} requires --physics-run or physics_run in config")

    out_dir = Path(out_dir)
    if out_dir.exists():
        raise FileExistsError(f"choose a fresh run directory: {out_dir}")
    out_dir.parent.mkdir(parents=True, exist_ok=True)
    start = time.monotonic()

    with tempfile.TemporaryDirectory(dir=out_dir.parent) as tmp:
        root = Path(tmp) / "run"
        write(root / "inputs/shor_config.json", cfg)
        shor_dir = root / "L5/shor"

        decimal_n = cfg.get("decimal_resource_modulus", 10403)
        qft_arch = cfg.get("qft_architecture", "standard_qpe")
        n_work_cfg = cfg["modulus"].bit_length()
        m_count_cfg = cfg.get("counting_qubits") or (2 * n_work_cfg)
        req_atoms_cfg = (
            (2 * n_work_cfg + 3)
            if qft_arch == "beauregard_gate_by_gate"
            else (n_work_cfg + 1 if qft_arch == "semiclassical_qft" else n_work_cfg + m_count_cfg)
        )
        rearr_trials_cfg = int(cfg.get("rearrangement_trials") or 60)

        def _build_profile():
            source_path = Path(cfg["physics_run"])
            if not source_path.is_absolute() and config_path is not None:
                source_path = (Path(config_path).parent / source_path).resolve()
            rearr_rep = cfg.get("rearrangement_report")
            if rearr_rep is not None:
                rearr_path = Path(rearr_rep)
                if not rearr_path.is_absolute() and config_path is not None:
                    rearr_path = (Path(config_path).parent / rearr_path).resolve()
            else:
                rearr_path = None
            return apply_noise_overrides(
                load_l1_l5_noise_profile(
                    source_path,
                    loading_mode=cfg.get("loading_mode", "not_connected"),
                    reservoir_sites=cfg.get("reservoir_sites"),
                    rearrangement_mode=cfg.get("rearrangement_mode", "not_connected"),
                    rearrangement_report=rearr_path,
                    rearrangement_scenario=cfg.get("rearrangement_scenario"),
                    rearrangement_trials=rearr_trials_cfg,
                    required_atoms=req_atoms_cfg,
                    rearrangement_seed=int(cfg["seed"]),
                ),
                noise_overrides,
            )

        if qft_arch == "beauregard_gate_by_gate":
            from .beauregard_sim import run_beauregard_gate_by_gate

            profile = None if scope == "ideal" else _build_profile()
            payload = run_beauregard_gate_by_gate(
                N=cfg["modulus"],
                a=cfg["base"],
                m=cfg.get("counting_qubits"),
                noise_profile=profile,
                noise_scope=scope,
                shots=cfg["shots"],
                seed=cfg["seed"],
                max_multiplier=cfg.get("max_multiplier", 4),
            )
            gate_budget = payload["gate_budget"]
            noise_profile = payload["noise_profile"]
            if noise_profile is not None:
                write(shor_dir / "noise_profile.json", noise_profile)
            write(shor_dir / "beauregard_distribution.json", payload["distribution"])
        elif qft_arch == "semiclassical_qft":
            from .semiclassical import run_semiclassical_shor

            profile = None if scope == "ideal" else _build_profile()
            payload = run_semiclassical_shor(
                N=cfg["modulus"],
                a=cfg["base"],
                m=cfg.get("counting_qubits"),
                noise_profile=profile,
                noise_scope=scope,
                shots=cfg["shots"],
                seed=cfg["seed"],
                max_multiplier=cfg.get("max_multiplier", 4),
            )
            gate_budget = payload["gate_budget"]
            noise_profile = payload["noise_profile"]
            if noise_profile is not None:
                write(shor_dir / "noise_profile.json", noise_profile)
            write(shor_dir / "semiclassical_distribution.json", payload["distribution"])
        elif scope == "ideal":
            payload = run_ideal_shor(
                N=cfg["modulus"],
                a=cfg["base"],
                m=cfg.get("counting_qubits"),
                shots=cfg["shots"],
                seed=cfg["seed"],
                max_multiplier=cfg.get("max_multiplier", 4),
            )
            gate_budget = compile_shor_gate_budget(cfg["modulus"], cfg["base"], cfg.get("counting_qubits"))
            write(shor_dir / "ideal_distribution.json", payload["distribution"])
            noise_profile = None
        else:
            profile = _build_profile()
            payload = run_noisy_shor(
                N=cfg["modulus"],
                a=cfg["base"],
                m=cfg.get("counting_qubits"),
                noise_profile=profile,
                noise_scope=scope,
                shots=cfg["shots"],
                seed=cfg["seed"],
                max_multiplier=cfg.get("max_multiplier", 4),
            )
            gate_budget = payload["gate_budget"]
            noise_profile = payload["noise_profile"]
            write(shor_dir / "noise_profile.json", noise_profile)
            write(shor_dir / "noisy_distribution.json", payload["distribution"])

        resources = dict(
            rsa5_compiled=gate_budget,
            decimal_5digit_estimate=estimate_shor_resources(decimal_n),
        )
        write(root / "resource_estimate.json", resources)
        write(shor_dir / "result.json", payload["result"])
        table(shor_dir / "attempts.csv", list(payload["attempts"][0]), payload["attempts"])

        report = dict(
            status="completed",
            validation="physical_validation_pending",
            scope=payload["result"]["scope"],
            shor=payload["result"],
            resource_estimate=dict(
                algorithm_circuit_qubits=gate_budget["standard_qft_oracle_qubits"],
                compiler_resource_qubits=gate_budget["beauregard_total_qubits"],
                rsa5_full_cz=gate_budget["full_circuit_totals"]["cz_count"],
                rsa5_beauregard_qubits=gate_budget["beauregard_total_qubits"],
                decimal_5digit_modulus=decimal_n,
                decimal_5digit_beauregard_qubits=resources["decimal_5digit_estimate"]["beauregard_qubits"],
                decimal_5digit_estimated_cz=resources["decimal_5digit_estimate"]["estimated_native_cz_upper_bound"],
            ),
        )
        if noise_profile is not None:
            report["noise_profile"] = noise_profile
        write(root / "report.json", report)
        write_run_metadata(root, start, cfg["seed"])
        atomic_publish(root, out_dir)
    return report
