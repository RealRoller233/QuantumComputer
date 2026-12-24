"""Three-tier upgrade-path simulation comparison:
  1. Current repo baseline (70S-CE, 201.98 uK)
  2. Upgraded 100-atom course target (240 sites, 2 W 850 nm, 5 uK, 0.2% 2Q / 0.2% readout)
  3. Upgraded FT Shor-21 target envelope (0.1% 2Q / 0.1% readout, d=7/9 logical extrapolation)

Produces a reproducible JSON + Markdown side-by-side audit into a fresh runs/<dir> directory.
All upgraded profiles are explicitly tagged `model_conditional_upgraded_target=True` and
`validation=physical_validation_pending`.
"""
from __future__ import annotations

import argparse
from pathlib import Path

from neutral_atom.io import read, write
from neutral_atom.layers.l5_circuit.shor import (
    compile_shor_gate_budget,
    estimate_ft_shor_bridge,
    load_l1_l5_noise_profile,
    run_100atom_end_to_end_benchmark,
    run_beauregard_gate_by_gate,
    run_noisy_shor,
    simulate_logical_extrapolated_shor,
)
from neutral_atom.qec import five_logical_transversal_clifford, verify_qec_gain_acceptance

ROOT = Path(__file__).resolve().parents[1]


def _pct(x: float | None) -> str:
    return "—" if x is None else f"{100.0 * x:.2f}%"


def _rate_str(rec: dict | None) -> str:
    if rec is None:
        return "null"
    lo, hi = rec["wilson95"]
    num = rec.get("successes", rec.get("errors"))
    den = rec.get("total", rec.get("shots"))
    return f"{100.0 * rec['rate']:.2f}% ({num}/{den}, [{100 * lo:.2f}%, {100 * hi:.2f}%])"


def run_comparison(
    out_dir: Path,
    *,
    baseline_run: Path | None = None,
    shor_shots: int = 400,
    qec_shots: int = 4000,
    seed: int = 20261224,
) -> dict:
    out_dir = Path(out_dir)
    if out_dir.exists():
        raise FileExistsError(f"choose a fresh output directory: {out_dir}")
    out_dir.mkdir(parents=True)

    base_dir = baseline_run
    if base_dir is None:
        cand = ROOT / "runs/phase4-70s-ce"
        base_dir = cand if (cand / "L4/mapping.json").is_file() else (ROOT / "results/week2/d_handoff/ce")
    base_dir = Path(base_dir)
    course_cfg = ROOT / "configs/upgraded/course_100atom_subthreshold.json"
    ft_cfg = ROOT / "configs/upgraded/ft_shor21_target.json"

    gb21 = compile_shor_gate_budget(21, 2, 11)

    tiers = {}
    specs = [
        ("baseline_70s_ce", "现行 70S-CE 基线（201.98 μK）", base_dir, False),
        ("upgraded_course_100atom", "升级方案 1 · 100 原子课程改造版（模型条件目标）", course_cfg, True),
        ("upgraded_ft_shor21", "升级方案 2 · 容错 Shor-21 远期包络（模型条件目标）", ft_cfg, True),
    ]

    for idx, (tid, title, src, is_upgraded) in enumerate(specs):
        has_l2 = src.is_file() or (src / "L2/preparation.json").is_file()
        load_mode = "bernoulli_from_l2" if has_l2 else "not_connected"
        # 1. Load L1-L5 noise profile (with L2=240 sites for 100-atom audit, and L2=44 + native 16q L3 for Shor-21)
        prof_100 = load_l1_l5_noise_profile(
            src,
            loading_mode=load_mode,
            reservoir_sites=240,
            rearrangement_mode="not_connected",
            required_atoms=100,
        )
        prof_shor = load_l1_l5_noise_profile(
            src,
            loading_mode=load_mode,
            reservoir_sites=44,
            rearrangement_mode="native_shor_planner",
            rearrangement_trials=30,
            required_atoms=16,
            rearrangement_seed=seed + idx,
        )

        # 2. 240-site -> 100-atom end-to-end funnel
        p_bound = float(prof_100["transport"]["per_atom_initially_bound"])
        p_ret = float(prof_100["transport"]["per_atom_conditional_retention"])
        p_ro_surv = 0.5 * (
            float(prof_100["readout"]["dark_survival_per_atom"])
            + float(prof_100["readout"]["bright_survival_per_atom"])
        )
        e2e_100 = run_100atom_end_to_end_benchmark(
            reservoir_sites=240,
            target_atoms=100,
            p_load=float(prof_100["loading"]["p_load"] or 0.5),
            per_atom_initially_bound=p_bound,
            per_atom_conditional_retention=p_ret,
            per_atom_readout_survival=p_ro_surv,
            rearrangement_failure_rate=0.0,
            trials=1000,
            seed=seed + 10 * idx,
            label=tid,
        )

        # 3. 5-point QEC gain acceptance (d=3 vs d=5 vs bare)
        qec_t = prof_shor.get("qec_target") or {}
        rounds = int(qec_t.get("rounds", 5))
        round_time_s = float(qec_t.get("round_time_s", 20e-6 if not is_upgraded else 200e-6))
        idle_hz = float(qec_t.get("idle_flip_rate_hz", 20.0 if not is_upgraded else 25.0))
        qec_acc = verify_qec_gain_acceptance(
            distances=(3, 5),
            rounds=rounds,
            round_time_s=round_time_s,
            idle_flip_rate_hz=idle_hz,
            pauli2=prof_shor["cz_gate"]["conditional_pauli_15"],
            p_1q=float(prof_shor["single_qubit_gate"]["y_error_probability"]),
            p_ro=float(prof_shor["readout"]["symmetric_flip_rate"]),
            p_leak_per_2q=float(prof_shor["cz_gate"]["leakage_probability"]),
            loss_handling="depolarize_bound",
            shots=qec_shots,
            seed=seed + 100 + idx,
            label=tid,
            calibrated_hardware=False,
        )

        # 4. 85-atom 5-logical transversal Clifford (2 logical Bell + 1 logical memory, d_eff=3)
        p2_with_leak = min(1.0, float(prof_shor["cz_gate"]["total_error_plus_leakage"]))
        tx_res = five_logical_transversal_clifford(
            rounds=3,
            round_time_s=round_time_s,
            idle_flip_rate_hz=idle_hz,
            p_2q=p2_with_leak,
            p_1q=float(prof_shor["single_qubit_gate"]["y_error_probability"]),
            p_ro=float(prof_shor["readout"]["symmetric_flip_rate"]),
            shots=min(qec_shots, 3000),
            seed=seed + 200 + idx,
            label=tid,
        )

        # 5. Shor-21 (16q qft_only full L1-L5 connected)
        shor_qft = run_noisy_shor(
            21, 2, 11, prof_shor, noise_scope="qft_only", shots=shor_shots, seed=seed + 300 + idx
        )["result"]

        # 6. Shor-21 (13q Beauregard true gate-by-gate physical noisy — honest check of unencoded 28,226 CZ!)
        shor_bg_noisy = run_beauregard_gate_by_gate(
            21, 2, 11, noise_profile=prof_shor, noise_scope="full_compiled_gate_budget", shots=15, seed=seed + 400 + idx
        )["result"]

        # 7. Logical-level Shor-21 extrapolation + FT bridge
        mean_d3 = 0.5 * (
            float(qec_acc["bases"]["x"]["by_distance"]["d3"]["logical_error"]["rate"])
            + float(qec_acc["bases"]["z"]["by_distance"]["d3"]["logical_error"]["rate"])
        )
        ft_bridge = estimate_ft_shor_bridge(
            gb21,
            observed_d3_logical_error_per_cycle=mean_d3,
            observed_physical_2q_error=p2_with_leak,
        )
        logical_ext = simulate_logical_extrapolated_shor(
            21, 2, 11,
            physical_2q_error=p2_with_leak,
            distances=(1, 3, 5, 7, 9),
            shots_per_distance=160,
            seed=seed + 500 + idx,
        )

        tiers[tid] = dict(
            title=title,
            source=src.as_posix(),
            model_conditional_upgraded_target=is_upgraded,
            l1_feasibility_240sites=prof_100["l1_feasibility"],
            funnel_100atom=e2e_100,
            qec_acceptance=qec_acc,
            five_logical_transversal=tx_res,
            shor21_16q_qft_only=dict(
                conditional_extended=shor_qft["conditional_factor_success_extended"],
                given_layout_extended=shor_qft["given_layout_factor_success_extended"],
                full_process_extended=shor_qft["full_process_factor_success_extended"],
                terminal_counts=shor_qft["terminal_counts"],
            ),
            shor21_13q_beauregard_physical_noisy=dict(
                shots=shor_bg_noisy["attempts"],
                terminal_counts=shor_bg_noisy["terminal_counts"],
                cz_executed=shor_bg_noisy["gate_by_gate_verification"]["total_cz_executed"],
            ),
            ft_bridge=ft_bridge,
            logical_shor21_extrapolation=logical_ext,
        )

    summary = dict(
        schema="neutral_atom/upgrade-path-comparison-v1",
        validation="physical_validation_pending",
        shor_is_error_corrected=False,
        baseline_source=base_dir.as_posix(),
        tiers=tiers,
    )
    write(out_dir / "upgrade_comparison.json", summary)

    lines = [
        "# 中性原子升级路径三档端到端仿真对比报告",
        "",
        "> 口径声明：所有结果均标记 `validation: physical_validation_pending`。`升级方案 1/2` 属**模型条件下的硬件目标假设**，不替代现行 70S-CE 台面实物标定。",
        "",
        "## 1. 核心指标对比总表",
        "",
        "| 指标 | 现行 70S-CE 基线 | 升级方案 1（100 原子课程改造版） | 升级方案 2（容错 Shor-21 远期） |",
        "|---|---|---|---|",
    ]
    b, c100, ft = tiers["baseline_70s_ce"], tiers["upgraded_course_100atom"], tiers["upgraded_ft_shor21"]
    lines.extend([
        f"| **L1 240 阱包络判定** | `{b['l1_feasibility_240sites']['status']}` | `{c100['l1_feasibility_240sites']['status']}` | `{ft['l1_feasibility_240sites']['status']}` |",
        f"| **240→100 端到端全留存+读出** | {_rate_str(b['funnel_100atom']['full_e2e_all_retained_and_read'])} | {_rate_str(c100['funnel_100atom']['full_e2e_all_retained_and_read'])} | {_rate_str(ft['funnel_100atom']['full_e2e_all_retained_and_read'])} |",
        f"| **5 条纠错收益验收（d=3 vs d=5）** | **{b['qec_acceptance']['verdict']}** | **{c100['qec_acceptance']['verdict']}** | **{ft['qec_acceptance']['verdict']}** |",
        f"| **X 基 d=3 / d=5 / 裸原子** | {_pct(b['qec_acceptance']['bases']['x']['by_distance']['d3']['logical_error']['rate'])} / {_pct(b['qec_acceptance']['bases']['x']['by_distance']['d5']['logical_error']['rate'])} / {_pct(b['qec_acceptance']['bases']['x']['bare_idle_only']['rate'])} | {_pct(c100['qec_acceptance']['bases']['x']['by_distance']['d3']['logical_error']['rate'])} / {_pct(c100['qec_acceptance']['bases']['x']['by_distance']['d5']['logical_error']['rate'])} / {_pct(c100['qec_acceptance']['bases']['x']['bare_idle_only']['rate'])} | {_pct(ft['qec_acceptance']['bases']['x']['by_distance']['d3']['logical_error']['rate'])} / {_pct(ft['qec_acceptance']['bases']['x']['by_distance']['d5']['logical_error']['rate'])} / {_pct(ft['qec_acceptance']['bases']['x']['bare_idle_only']['rate'])} |",
        f"| **85 原子五逻辑跨 Patch 逻辑门** | **{b['five_logical_transversal']['verdict']}** | **{c100['five_logical_transversal']['verdict']}** | **{ft['five_logical_transversal']['verdict']}** |",
        f"| **Shor-21 全流程扩展率（16q qft_only）** | {_rate_str(b['shor21_16q_qft_only']['full_process_extended'])} | {_rate_str(c100['shor21_16q_qft_only']['full_process_extended'])} | {_rate_str(ft['shor21_16q_qft_only']['full_process_extended'])} |",
        f"| **Shor-21 未编码 13q 逐门原生 (28,226 CZ)** | 恢复 {b['shor21_13q_beauregard_physical_noisy']['terminal_counts']['factor_recovered']}/15 | 恢复 {c100['shor21_13q_beauregard_physical_noisy']['terminal_counts']['factor_recovered']}/15 | 恢复 {ft['shor21_13q_beauregard_physical_noisy']['terminal_counts']['factor_recovered']}/15 |",
        f"| **逻辑级外推 Shor-21 直接分解率（d=7 / d=9）** | {_pct(next(r['direct_factor_success']['rate'] for r in b['logical_shor21_extrapolation']['rows'] if r['distance']==7))} / {_pct(next(r['direct_factor_success']['rate'] for r in b['logical_shor21_extrapolation']['rows'] if r['distance']==9))} | {_pct(next(r['direct_factor_success']['rate'] for r in c100['logical_shor21_extrapolation']['rows'] if r['distance']==7))} / {_pct(next(r['direct_factor_success']['rate'] for r in c100['logical_shor21_extrapolation']['rows'] if r['distance']==9))} | {_pct(next(r['direct_factor_success']['rate'] for r in ft['logical_shor21_extrapolation']['rows'] if r['distance']==7))} / {_pct(next(r['direct_factor_success']['rate'] for r in ft['logical_shor21_extrapolation']['rows'] if r['distance']==9))} |",
    ])
    (out_dir / "upgrade_comparison.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Run 3-tier hardware upgrade path comparison.")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--baseline", type=Path, default=None)
    parser.add_argument("--shor-shots", type=int, default=400)
    parser.add_argument("--qec-shots", type=int, default=4000)
    parser.add_argument("--seed", type=int, default=20261224)
    args = parser.parse_args()
    rep = run_comparison(
        args.out,
        baseline_run=args.baseline,
        shor_shots=args.shor_shots,
        qec_shots=args.qec_shots,
        seed=args.seed,
    )
    for k, v in rep["tiers"].items():
        full_process = v["shor21_16q_qft_only"]["full_process_extended"]
        print(
            f"{k}: L1={v['l1_feasibility_240sites']['status']} | "
            f"100atom_e2e={_pct(v['funnel_100atom']['full_e2e_all_retained_and_read']['rate'])} | "
            f"QEC={v['qec_acceptance']['verdict']} | "
            f"5L_tx={v['five_logical_transversal']['verdict']} | "
            f"Shor_qft_full={_pct(full_process['rate'] if full_process else None)}"
        )


if __name__ == "__main__":
    main()
