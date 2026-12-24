"""L1 optical feasibility checks and native 16q/13q L3 geometric rearrangement for Shor."""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np

from ....io import read
from ....qec import interval
from ...l3_rearrangement.planner import plan_rearrangement

# Reference single-trap power budget from docs/loading-and-five-memories.md:
# 850 nm tweezer, ~1 um waist, 1 mK trap depth -> ~1.6324 mW per simultaneous trap.
DEFAULT_TRAP_POWER_PER_SITE_MW = 1.6324

# Current C/D bench optical hard bounds from docs/feasibility-5000-atoms-and-qec-gain.md:
REPO_BENCH_OPTICAL_BOUNDS = dict(
    objective_na=0.233,
    camera_roi_um=(12.3, 9.2),
    moving_aod_scan_um=16.2,
    source_850nm_ceiling_mw=400.0,
    rb5000_array_sites=12100,
    rb5000_span_um=660.0,
    rb5000_source_power_w=96.808,
)


def assess_l1_feasibility(
    l1_values: dict | None,
    *,
    required_atoms: int,
    reservoir_sites: int | None = None,
    trap_power_per_site_mw: float = DEFAULT_TRAP_POWER_PER_SITE_MW,
    trap_pitch_um: float = 6.0,
    gate_pitch_um: float = 4.2,
    bench_bounds: dict | None = None,
) -> dict:
    """Assess L1 static SLM power, beam waists, and optical hard bounds for a Shor array.

    Explicitly separates what current bench optics deliver from what a multi-qubit
    Shor array (or 100-atom / 5000-atom scale-up) requires; never silently assumes hardware sufficiency.
    When `bench_bounds` is omitted, defaults to the repo's current C/D bench hard bounds.
    """
    vals = l1_values or {}
    bounds = dict(REPO_BENCH_OPTICAL_BOUNDS)
    if bench_bounds:
        bounds.update(bench_bounds)
    slm_delivered = vals.get("static_slm_delivered_mW")
    w420 = vals.get("blue420_waist_um")
    w1013 = vals.get("infrared1013_waist_um")
    w_img = vals.get("local_imaging_waist_um")

    n_sites_eval = int(reservoir_sites) if reservoir_sites else max(int(required_atoms), int(math.ceil(2.5 * required_atoms)))
    cols = max(1, int(math.ceil(math.sqrt(n_sites_eval))))
    rows = max(1, int(math.ceil(n_sites_eval / cols)))
    reservoir_span_x_um = (cols - 1) * trap_pitch_um
    reservoir_span_y_um = (rows - 1) * trap_pitch_um
    reservoir_diag_um = math.hypot(reservoir_span_x_um, reservoir_span_y_um)

    # Gate zone span: two-row register for <=20 atoms; compact 2D gate array for >20 atoms (e.g. 10x10 for 100)
    if required_atoms <= 20:
        gate_row_count = max(1, int(math.ceil(required_atoms * 0.7)))
        gate_zone_span_um = (gate_row_count - 1) * gate_pitch_um
    else:
        g_cols = max(1, int(math.ceil(math.sqrt(required_atoms))))
        g_rows = max(1, int(math.ceil(required_atoms / g_cols)))
        gate_zone_span_um = math.hypot((g_cols - 1) * gate_pitch_um, (g_rows - 1) * gate_pitch_um)

    req_slm_mw = n_sites_eval * float(trap_power_per_site_mw)
    slm_ok = None if slm_delivered is None else (float(slm_delivered) >= req_slm_mw)
    slm_ratio = None if (slm_delivered is None or req_slm_mw <= 0) else (float(slm_delivered) / req_slm_mw)

    # Compare against bench hard bounds (current C/D bench by default, or upgraded target bounds)
    roi_x, roi_y = bounds["camera_roi_um"]
    aod_scan_um = float(bounds["moving_aod_scan_um"])
    source_ceiling_mw = float(bounds["source_850nm_ceiling_mw"])
    roi_covers_reservoir = (reservoir_span_x_um <= roi_x and reservoir_span_y_um <= roi_y)
    aod_covers_reservoir = (max(reservoir_span_x_um, reservoir_span_y_um) <= aod_scan_um)
    within_400mw_source_ceiling = (req_slm_mw <= source_ceiling_mw)

    # Compare 2*waist diameter against gate zone span / reservoir diagonal
    rydberg_min_waist = min(v for v in (w420, w1013) if v is not None) if any(v is not None for v in (w420, w1013)) else None
    rydberg_covers_gate = None if rydberg_min_waist is None else (2.0 * float(rydberg_min_waist) >= gate_zone_span_um)
    imaging_covers_array = None if w_img is None else (2.0 * float(w_img) >= reservoir_diag_um)

    notes: list[str] = []
    if slm_delivered is None:
        notes.append("上游运行缺少 L1/ce/power_budget.json 的 static_slm 功率数据，无法校验光镊总功率余量。")
    elif not slm_ok:
        notes.append(
            f"当前静态 SLM 交付功率 {slm_delivered:.2f} mW 低于 {n_sites_eval} 阱估算需求 {req_slm_mw:.2f} mW"
            f"（按 {trap_power_per_site_mw:.4f} mW/阱线性叠加，不含光学损耗与均匀化余量），需升级 850 nm 阱光放大器。"
        )
    if not within_400mw_source_ceiling:
        notes.append(
            f"估算阱光需求 {req_slm_mw:.1f} mW 超出仓库当前 850 nm 光源 {source_ceiling_mw:.0f} mW 上限，需瓦级/百瓦级多通道光源改造。"
        )
    if not roi_covers_reservoir:
        notes.append(
            f"储备阵跨度 {reservoir_span_x_um:.1f}×{reservoir_span_y_um:.1f} μm 超出当前相机 ROI ({roi_x}×{roi_y} μm, NA≈{REPO_BENCH_OPTICAL_BOUNDS['objective_na']})，无法单帧覆盖全阵读出。"
        )
    if not aod_covers_reservoir:
        notes.append(
            f"储备阵跨度 {max(reservoir_span_x_um, reservoir_span_y_um):.1f} μm 超出当前 850 nm 搬运 AOD 扫描上限 ({aod_scan_um} μm)，需更换大扫描角双轴 AOD（如 DTSXY-400-850）并重标定继像物镜。"
        )
    if rydberg_min_waist is not None and not rydberg_covers_gate:
        notes.append(
            f"当前 Rydberg 最小束腰直径 2w={2.0 * float(rydberg_min_waist):.1f} μm 小于门区跨度 {gate_zone_span_um:.1f} μm，"
            "需扩束或采用分区局域寻址/搬运至小门区。"
        )
    if w_img is not None and not imaging_covers_array:
        notes.append(
            f"当前成像光束直径 2w={2.0 * float(w_img):.1f} μm 小于储备阵对角线 {reservoir_diag_um:.1f} μm，需扩大高 NA 视场。"
        )
    if not notes:
        notes.append("线性功率与束腰包络满足当前示意阵列尺度（仍未验证高 NA 视场像差、多能级极化率与动态 AOD 带宽）。")

    checks = [c for c in (slm_ok, rydberg_covers_gate, imaging_covers_array) if c is not None]
    bench_checks = [roi_covers_reservoir, aod_covers_reservoir, within_400mw_source_ceiling]
    if not checks and all(bench_checks):
        status = "unknown_missing_l1"
    elif all(checks) and all(bench_checks):
        status = "envelope_met_uncalibrated"
    else:
        status = "hardware_upgrade_required"

    return dict(
        schema="neutral_atom/shor-l1-feasibility-v1",
        validation="physical_validation_pending",
        status=status,
        required_atoms=int(required_atoms),
        evaluated_reservoir_sites=n_sites_eval,
        reservoir_grid=[rows, cols],
        reservoir_extent_um=[round(reservoir_span_x_um, 2), round(reservoir_span_y_um, 2)],
        reservoir_diagonal_um=round(reservoir_diag_um, 2),
        gate_zone_span_um=round(gate_zone_span_um, 2),
        trap_power_per_site_mw=float(trap_power_per_site_mw),
        required_slm_power_mw=round(req_slm_mw, 4),
        delivered_slm_power_mw=float(slm_delivered) if slm_delivered is not None else None,
        slm_power_coverage_ratio=round(slm_ratio, 6) if slm_ratio is not None else None,
        slm_power_sufficient=slm_ok,
        rydberg_min_waist_um=float(rydberg_min_waist) if rydberg_min_waist is not None else None,
        rydberg_waist_covers_gate_zone=rydberg_covers_gate,
        imaging_waist_um=float(w_img) if w_img is not None else None,
        imaging_covers_reservoir=imaging_covers_array,
        bench_hard_bounds=dict(
            objective_na=float(bounds["objective_na"]),
            camera_roi_um=[float(roi_x), float(roi_y)],
            moving_aod_scan_um=aod_scan_um,
            source_850nm_ceiling_mw=source_ceiling_mw,
            roi_covers_reservoir=roi_covers_reservoir,
            aod_covers_reservoir=aod_covers_reservoir,
            within_400mw_source_ceiling=within_400mw_source_ceiling,
            uses_upgraded_target_bounds=bool(bench_bounds),
        ),
        scale_verdicts=dict(
            target_100_atoms_240_sites="design_target_requires_2W_AOD_and_120um_FOV_upgrade",
            target_5000_atoms_110x110="infeasible_on_current_bench_requires_96.8W_and_700um_custom_objective",
        ),
        hardware_upgrade_notes=notes,
    )


def build_shor_rearrangement_grid(
    n_target_atoms: int,
    reservoir_sites: int,
    *,
    pitch_um: float = 6.0,
) -> tuple[list[dict], list[str]]:
    """Construct a compact 2D lattice with central Shor target sites inside a reservoir grid."""
    if n_target_atoms < 2:
        raise ValueError("n_target_atoms must be >= 2")
    n_total = max(int(reservoir_sites), int(n_target_atoms))
    cols = max(4, int(math.ceil(math.sqrt(n_total))))
    rows = int(math.ceil(n_total / cols))
    # Ensure grid holds at least n_total sites
    while rows * cols < n_total:
        cols += 1

    sites: list[dict] = []
    coords: list[tuple[int, int, str]] = []
    idx = 0
    for r in range(rows):
        for c in range(cols):
            if idx >= n_total:
                break
            sid = f"S{r:02d}_{c:02d}"
            x_um = (c - 0.5 * (cols - 1)) * pitch_um
            y_um = (r - 0.5 * (rows - 1)) * pitch_um
            sites.append(dict(site_id=sid, position_um=[round(x_um, 4), round(y_um, 4)]))
            coords.append((r, c, sid))
            idx += 1

    # Pick the n_target_atoms sites closest to the array center as compact gate-zone targets.
    center_r = 0.5 * (rows - 1)
    center_c = 0.5 * (cols - 1)
    ordered = sorted(
        coords,
        key=lambda item: ((item[0] - center_r) ** 2 + (item[1] - center_c) ** 2, item[0], item[1]),
    )
    target_sites = [item[2] for item in ordered[:n_target_atoms]]
    return sites, target_sites


def run_native_shor_rearrangement_benchmark(
    n_target_atoms: int,
    reservoir_sites: int,
    *,
    p_load: float = 0.5,
    trials: int = 80,
    seed: int = 42,
    pitch_um: float = 6.0,
    min_separation_um: float = 2.0,
    strategy: str = "greedy_then_detour",
    max_search_states: int = 120,
) -> dict:
    """Run native L3 2D collision-avoiding rearrangement trials for a Shor target register.

    Uses code/neutral_atom/layers/l3_rearrangement/planner.py directly on random
    Bernoulli-loaded configurations of size reservoir_sites -> n_target_atoms.
    """
    if not (0.0 < float(p_load) <= 1.0):
        raise ValueError("p_load must be in (0, 1]")
    if trials < 1:
        raise ValueError("trials must be >= 1")

    sites, target_sites = build_shor_rearrangement_grid(n_target_atoms, reservoir_sites, pitch_um=pitch_um)
    rng = np.random.default_rng(seed)
    n_sites = len(sites)

    insufficient = 0
    geom_failed = 0
    geom_succeeded = 0
    move_counts: list[int] = []
    distances: list[float] = []

    for _ in range(trials):
        occ_mask = rng.random(n_sites) < float(p_load)
        loaded_indices = np.flatnonzero(occ_mask)
        if len(loaded_indices) < n_target_atoms:
            insufficient += 1
            continue
        atoms = [
            dict(atom_id=f"A{k:03d}", site_id=sites[int(site_idx)]["site_id"])
            for k, site_idx in enumerate(loaded_indices)
        ]
        scenario = dict(
            coordinate_unit="um",
            min_separation_um=float(min_separation_um),
            sites=sites,
            target_sites=target_sites,
            atoms=atoms,
        )
        res = plan_rearrangement(scenario, strategy=strategy, max_search_states=max_search_states)
        if res["success"]:
            geom_succeeded += 1
            move_counts.append(int(res["metrics"]["move_count"]))
            distances.append(float(res["metrics"]["total_distance_um"]))
        else:
            geom_failed += 1

    eligible = geom_succeeded + geom_failed
    fail_rate = (geom_failed / eligible) if eligible > 0 else 1.0
    cond_success = interval(geom_succeeded, eligible) if eligible > 0 else None
    all_success = interval(geom_succeeded, trials)
    return dict(
        schema="neutral_atom/shor-native-rearrangement-v1",
        validation="physical_validation_pending",
        n_target_atoms=int(n_target_atoms),
        reservoir_sites=n_sites,
        p_load=float(p_load),
        pitch_um=float(pitch_um),
        min_separation_um=float(min_separation_um),
        strategy=strategy,
        trials=int(trials),
        seed=int(seed),
        insufficient_atoms=insufficient,
        eligible_trials=eligible,
        geometry_succeeded=geom_succeeded,
        geometry_failed=geom_failed,
        failure_rate=float(np.clip(fail_rate, 0.0, 1.0)),
        conditional_geometry_success=cond_success,
        overall_load_and_geometry_success=all_success,
        mean_moves=float(np.mean(move_counts)) if move_counts else None,
        mean_total_distance_um=float(np.mean(distances)) if distances else None,
        note=(
            f"Native L3 2D collision-avoiding planner ({strategy}) evaluated across {trials} "
            f"Bernoulli-loaded configurations ({n_sites} sites -> {n_target_atoms} compact Shor targets); "
            "per-move transport loss is still accounted separately in L3_transport."
        ),
    )


def load_rb5000_rearrangement_summary(summary_path: Path) -> dict:
    """Parse PR #26 RB5000 results/rb5000/summary.json as an explicit external L3 reference."""
    path = Path(summary_path)
    if not path.is_file():
        raise FileNotFoundError(f"RB5000 summary not found: {path}")
    data = read(path)
    full = data.get("full")
    if not isinstance(full, dict) or "rate" not in full:
        raise ValueError(f"unsupported RB5000 summary format: {path}")
    rate = float(full["rate"])
    total = int(full.get("total", data.get("trials", 0)))
    succ = int(full.get("successes", round(rate * total)))
    failed = max(0, total - succ)
    fail_rate = float(np.clip(1.0 - rate, 0.0, 1.0))
    return dict(
        failure_rate=fail_rate,
        failed_count=failed,
        eligible_trials=total,
        total_trials=total,
        scenario="rb5000_full_5000_atom_batch",
        source_file=path.as_posix(),
        fields_consumed=["full.successes", "full.total", "full.rate", "threshold"],
        note=(
            "Extrapolated from RB5000 (PR #26) 5,000-atom rearrangement+transport batch summary "
            f"(full success {succ}/{total} = {rate:.3%}); includes RB5000 batch transport/background loss "
            "and is NOT a dedicated 16-atom Shor geometric rearrangement solver."
        ),
    )


def run_100atom_end_to_end_benchmark(
    *,
    reservoir_sites: int = 240,
    target_atoms: int = 100,
    p_load: float = 0.5,
    per_atom_initially_bound: float = 0.9995,
    per_atom_conditional_retention: float = 0.999,
    per_atom_readout_survival: float = 0.9985,
    rearrangement_failure_rate: float = 0.0,
    trials: int = 1000,
    seed: int = 20261224,
    label: str = "100atom_e2e",
) -> dict:
    """Independent-seed end-to-end 240-site -> 100-atom funnel (load + geometry + bind + transport + readout).

    Explicitly separates initial loading (>=100) from full 100-atom survival through transport and readout.
    """
    rng = np.random.default_rng(seed)
    counts = dict(
        insufficient_atoms=0,
        rearrangement_failed=0,
        initially_unbound=0,
        transport_loss=0,
        readout_loss=0,
        all_100_retained_and_read=0,
    )
    p_bound_100 = float(per_atom_initially_bound) ** int(target_atoms)
    p_ret_100 = float(per_atom_conditional_retention) ** int(target_atoms)
    p_ro_100 = float(per_atom_readout_survival) ** int(target_atoms)

    for _ in range(trials):
        loaded = int(rng.binomial(int(reservoir_sites), float(p_load)))
        if loaded < target_atoms:
            counts["insufficient_atoms"] += 1
            continue
        if rearrangement_failure_rate > 0.0 and rng.random() < rearrangement_failure_rate:
            counts["rearrangement_failed"] += 1
            continue
        if rng.random() >= p_bound_100:
            counts["initially_unbound"] += 1
            continue
        if rng.random() >= p_ret_100:
            counts["transport_loss"] += 1
            continue
        if rng.random() >= p_ro_100:
            counts["readout_loss"] += 1
            continue
        counts["all_100_retained_and_read"] += 1

    assert sum(counts.values()) == trials
    init_ok = trials - counts["insufficient_atoms"]
    post_transport_ok = counts["all_100_retained_and_read"] + counts["readout_loss"]
    return dict(
        schema="neutral_atom/100atom-e2e-funnel-v1",
        validation="physical_validation_pending",
        label=label,
        reservoir_sites=int(reservoir_sites),
        target_atoms=int(target_atoms),
        p_load=float(p_load),
        trials=int(trials),
        seed=int(seed),
        terminal_counts=counts,
        initial_load_ge_target=interval(init_ok, trials),
        after_transport_all_retained=interval(post_transport_ok, trials),
        full_e2e_all_retained_and_read=interval(counts["all_100_retained_and_read"], trials),
    )
