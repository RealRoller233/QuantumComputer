"""第二周批量装载统计与 Wilson 区间。"""
import math

import numpy as np
from scipy.stats import binom, norm

from . import loading


def wilson_interval(successes, total, confidence=0.95):
    if not isinstance(successes, (int, np.integer)) or not isinstance(total, (int, np.integer)):
        raise TypeError("successes 和 total 必须是整数")
    if total <= 0 or successes < 0 or successes > total:
        raise ValueError("Wilson 区间要求 total>0 且 0<=successes<=total")
    if not 0 < confidence < 1:
        raise ValueError("置信水平必须位于 (0,1)")
    z = float(norm.ppf(0.5 + confidence / 2))
    p = successes / total
    denominator = 1 + z**2 / total
    centre = (p + z**2 / (2 * total)) / denominator
    half = z * math.sqrt(p * (1 - p) / total + z**2 / (4 * total**2)) / denominator
    low = 0.0 if successes == 0 else centre - half
    high = 1.0 if successes == total else centre + half
    return low, high


def resource_probability(n_sites, p_load, target_needed):
    if n_sites <= 0 or target_needed < 0 or not 0 <= p_load <= 1:
        raise ValueError("非法二项分布参数")
    if target_needed == 0:
        return 1.0
    if target_needed > n_sites:
        return 0.0
    return float(binom.sf(target_needed - 1, n_sites, p_load))


def generate_trials(zone, p_values, n_trials, base_seed, target_needed):
    if n_trials <= 0 or target_needed < 0:
        raise ValueError("试验次数必须为正，目标原子数不能为负")
    trials = []
    sites = zone.sites()
    for p_index, p_load in enumerate(p_values):
        if not 0 <= p_load <= 1:
            raise ValueError("p_load 必须位于 [0,1]")
        sequence = np.random.SeedSequence([base_seed, p_index])
        seeds = sequence.generate_state(n_trials, dtype=np.uint32)
        for trial_index, seed in enumerate(seeds):
            rng = np.random.default_rng(int(seed))
            occupied = (rng.random(len(sites)) < p_load).astype(int)
            n_atoms = int(occupied.sum())
            trials.append({
                "trial_id": f"p{p_index:02d}_t{trial_index:04d}",
                "p_index": p_index,
                "trial_index": trial_index,
                "p_load": float(p_load),
                "seed": int(seed),
                "n_sites": len(sites),
                "n_atoms": n_atoms,
                "target_needed_atoms": target_needed,
                "resource_sufficient": n_atoms >= target_needed,
                "occupied": occupied,
            })
    return trials


def records_for_trial(zone, trial):
    records = []
    atom_counter = 0
    for (site_id, x, y), occupied in zip(zone.sites(), trial["occupied"]):
        atom_id = ""
        if occupied:
            atom_id = f"{trial['trial_id']}_A{atom_counter:04d}"
            atom_counter += 1
        records.append({
            "site_id": site_id,
            "zone": zone.name,
            "x_um": round(x, 6),
            "y_um": round(y, 6),
            "z_um": 0.0,
            "occupied": int(occupied),
            "atom_id": atom_id,
            "demo_input": 0,
        })
    return records


def summarize_trials(trials, confidence=0.95):
    grouped = {}
    for trial in trials:
        grouped.setdefault((trial["p_index"], trial["p_load"]), []).append(trial)
    summaries = []
    for (p_index, p_load), rows in sorted(grouped.items()):
        counts = np.array([row["n_atoms"] for row in rows], dtype=int)
        n_sites = rows[0]["n_sites"]
        target = rows[0]["target_needed_atoms"]
        successes = sum(row["resource_sufficient"] for row in rows)
        low, high = wilson_interval(successes, len(rows), confidence)
        half = len(rows) // 2
        first_rate = float(np.mean(counts[:half] >= target)) if half else None
        second_rate = float(np.mean(counts[half:] >= target)) if half else None
        summaries.append({
            "p_index": p_index,
            "p_load": p_load,
            "n_trials": len(rows),
            "mean_atoms": float(counts.mean()),
            "variance_atoms": float(counts.var(ddof=1)) if len(rows) > 1 else 0.0,
            "theoretical_mean_atoms": n_sites * p_load,
            "theoretical_variance_atoms": n_sites * p_load * (1 - p_load),
            "resource_successes": successes,
            "resource_success_rate": successes / len(rows),
            "resource_wilson_low": low,
            "resource_wilson_high": high,
            "theoretical_resource_probability": resource_probability(n_sites, p_load, target),
            "first_half_resource_rate": first_rate,
            "second_half_resource_rate": second_rate,
            "half_split_absolute_difference": abs(first_rate - second_rate) if half else None,
            "confidence_level": confidence,
        })
    return summaries


def count_distribution(trials, p_load):
    selected = [trial for trial in trials if trial["p_load"] == p_load]
    if not selected:
        raise ValueError("没有指定 p_load 的试验")
    n_sites = selected[0]["n_sites"]
    counts = np.array([trial["n_atoms"] for trial in selected])
    return [{
        "n_atoms": count,
        "occurrences": int(np.sum(counts == count)),
        "empirical_probability": float(np.mean(counts == count)),
        "theoretical_probability": float(binom.pmf(count, n_sites, p_load)),
    } for count in range(n_sites + 1)]


def public_trial_row(trial):
    return {key: trial[key] for key in (
        "trial_id", "p_index", "trial_index", "p_load", "seed", "n_sites",
        "n_atoms", "target_needed_atoms", "resource_sufficient",
    )}
