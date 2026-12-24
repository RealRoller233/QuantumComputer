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


def assess_l1_feasibility(
    l1_values: dict | None,
    *,
    required_atoms: int,
    reservoir_sites: int | None = None,
    trap_power_per_site_mw: float = DEFAULT_TRAP_POWER_PER_SITE_MW,
    trap_pitch_um: float = 6.0,
    gate_pitch_um: float = 4.2,
) -> dict:
    """Assess L1 static SLM power and Rydberg/imaging beam waist coverage for a Shor array.

    Explicitly separates what current bench optics deliver from what a multi-qubit
    Shor array requires; never silently assumes hardware sufficiency.
    """
    vals = l1_values or {}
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

    # Gate zone span assuming two-row register (control row <= required_atoms)
    gate_row_count = max(1, int(math.ceil(required_atoms * 0.7)))
    gate_zone_span_um = (gate_row_count - 1) * gate_pitch_um

    req_slm_mw = n_sites_eval * float(trap_power_per_site_mw)
    slm_ok = None if slm_delivered is None else (float(slm_delivered) >= req_slm_mw)
    slm_ratio = None if (slm_delivered is None or req_slm_mw <= 0) else (float(slm_delivered) / req_slm_mw)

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
    status = "unknown_missing_l1" if not checks else ("envelope_met_uncalibrated" if all(checks) else "hardware_upgrade_required")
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
