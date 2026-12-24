"""5-point QEC gain acceptance suite + 5-logical-qubit transversal Clifford verification (Tracks A & B).

Evaluates:
  1. Current uncalibrated repo baseline (e.g. results/week2/d_handoff/ce or runs/phase4-70s-ce)
     -> honestly checks whether d=5 < d=3 < bare holds (expected NO_QEC_GAIN on current noise).
  2. Model-conditional upgraded-hardware envelopes (explicitly tagged model_conditional_only=True)
     -> identifies exact sub-threshold physical error & storage parameters where d=5 < d=3 < bare
     holds with non-overlapping Wilson 95% confidence intervals, both under depolarize_bound and
     heralded_postselect loss handling.
  3. 5-logical-qubit (85 physical qubits) cross-patch transversal Clifford circuit (2 logical Bell
     pairs + 1 logical memory) with joint PyMatching decoding vs 5 bare physical qubits.
"""
from __future__ import annotations

import argparse
from pathlib import Path

from neutral_atom.io import read, write
from neutral_atom.qec import five_logical_transversal_clifford, verify_qec_gain_acceptance
from neutral_atom.qec_mapping import build_extended_noise


def _fmt_ci(stat: dict | None) -> str:
    if stat is None:
        return "—"
    lo, hi = stat["wilson95"]
    return f"{100 * stat['rate']:.3f}% ({stat['errors']}/{stat['shots']}, [{100 * lo:.3f}%, {100 * hi:.3f}%])"


def run_acceptance_suite(
    run_dir: Path,
    out_dir: Path,
    *,
    shots: int = 4000,
    seed: int = 20261224,
) -> dict:
    run_dir = Path(run_dir)
    out_dir = Path(out_dir)
    if out_dir.exists():
        raise FileExistsError(f"choose a fresh output directory: {out_dir}")
    out_dir.mkdir(parents=True)

    mapping = read(run_dir / "L4/mapping.json")
    report_path = run_dir / "report.json"
    report = read(report_path) if report_path.is_file() else {}
    cam_path = run_dir / "L5/camera.json"
    camera = read(cam_path) if cam_path.is_file() else report.get("camera")
    optics = None
    for cand in (run_dir / "L4/raman_schedule.json", run_dir / "L1/optical_schedule.json"):
        if cand.is_file():
            optics = read(cand)
            break
    ext = build_extended_noise(mapping, optics=optics, camera=camera, loss_mode="depolarize_bound")
    pauli2_base = ext["cx_pauli_channel_2"]
    p_1q_base = float(ext["single_qubit_y_error"])
    p_ro_base = float(ext["readout_flip_probability"])
    p_leak_base = float(mapping["leakage_probability_excluded"])

    # 1. Current uncalibrated repo baseline (honest NO_QEC_GAIN check)
    cur_accept = verify_qec_gain_acceptance(
        distances=(3, 5),
        rounds=5,
        round_time_s=20e-6,
        idle_flip_rate_hz=20.0,
        pauli2=pauli2_base,
        p_1q=p_1q_base,
        p_ro=p_ro_base,
        p_leak_per_2q=0.0,  # already folded into pauli2_base by build_extended_noise
        loss_handling="depolarize_bound",
        shots=shots,
        seed=seed,
        label=f"current_repo_baseline:{run_dir.name}",
        calibrated_hardware=False,
    )

    # 2. Model-conditional sub-threshold hardware envelope (depolarize_bound)
    # 5 rounds * 200 us/round = 1 ms storage at 25 Hz idle flip (~2.44% bare idle error) with 0.2% 2Q & 0.2% readout
    target_depol = verify_qec_gain_acceptance(
        distances=(3, 5),
        rounds=5,
        round_time_s=200e-6,
        idle_flip_rate_hz=25.0,
        p_2q=0.002,
        p_1q=0.0005,
        p_ro=0.002,
        p_leak_per_2q=0.0002,
        loss_handling="depolarize_bound",
        shots=shots,
        seed=seed + 100,
        label="model_conditional_target_0.2pct_2Q_depolarize_bound",
        calibrated_hardware=False,
    )

    # 3. Model-conditional sub-threshold hardware envelope with mid-circuit heralded loss post-selection
    target_heralded = verify_qec_gain_acceptance(
        distances=(3, 5),
        rounds=5,
        round_time_s=200e-6,
        idle_flip_rate_hz=25.0,
        p_2q=0.002,
        p_1q=0.0005,
        p_ro=0.002,
        p_leak_per_2q=0.0002,
        p_loss_per_meas=0.0002,
        loss_handling="heralded_postselect",
        shots=shots,
        seed=seed + 200,
        label="model_conditional_target_0.2pct_2Q_heralded_postselect",
        calibrated_hardware=False,
    )

    # 4. Track B: 5-logical-qubit (85 physical atoms) cross-patch transversal Clifford (current vs target)
    tx_current = five_logical_transversal_clifford(
        rounds=3,
        round_time_s=20e-6,
        idle_flip_rate_hz=20.0,
        pauli2=pauli2_base,
        p_1q=p_1q_base,
        p_ro=p_ro_base,
        shots=shots,
        seed=seed + 300,
        label=f"five_logical_transversal_current:{run_dir.name}",
    )
    tx_target = five_logical_transversal_clifford(
        rounds=3,
        round_time_s=200e-6,
        idle_flip_rate_hz=25.0,
        p_2q=0.001,
        p_1q=0.0002,
        p_ro=0.001,
        shots=shots,
        seed=seed + 400,
        label="five_logical_transversal_model_conditional_0.1pct_2Q",
    )

    summary = dict(
        schema="neutral_atom/qec-gain-acceptance-suite-v1",
        validation="physical_validation_pending",
        source_run=run_dir.as_posix(),
        shor_is_error_corrected=False,
        coupled_to_shor_circuit=False,
        leakage_in_source_run=p_leak_base,
        current_baseline_acceptance=cur_accept,
        model_conditional_target_depolarize=target_depol,
        model_conditional_target_heralded=target_heralded,
        five_logical_transversal_current=tx_current,
        five_logical_transversal_target=tx_target,
    )
    write(out_dir / "acceptance_report.json", summary)

    lines = [
        "# 纠错收益 5 条验收与五逻辑位跨 Patch 逻辑门核验报告",
        "",
        f"- 上游物理运行源：`{run_dir.as_posix()}`",
        "- 口径声明：`validation: physical_validation_pending`，`shor_is_error_corrected = False`，所有结论均为**模型条件下**仿真结果，非实物器件标定。",
        "",
        "## 1. 表面码 d=3 vs d=5 vs 等时长裸原子（5 条验收核查）",
        "",
        "| 场景 | 丢失处理 | 判定 | X: d=3 / d=5 / 裸原子 | Z: d=3 / d=5 / 裸原子 | d=5 接受率 |",
        "|---|---|---|---|---|---|",
    ]
    for rec in (cur_accept, target_depol, target_heralded):
        bx = rec["bases"]["x"]
        bz = rec["bases"]["z"]
        acc5 = bx["by_distance"]["d5"]["acceptance"]["rate"]
        lines.append(
            f"| {rec['label']} | `{rec['loss_handling']}` | **{rec['verdict']}** | "
            f"{_fmt_ci(bx['by_distance']['d3']['logical_error'])} / {_fmt_ci(bx['by_distance']['d5']['logical_error'])} / {_fmt_ci(bx['bare_idle_only'])} | "
            f"{_fmt_ci(bz['by_distance']['d3']['logical_error'])} / {_fmt_ci(bz['by_distance']['d5']['logical_error'])} / {_fmt_ci(bz['bare_idle_only'])} | "
            f"{100 * acc5:.2f}% |"
        )
    lines.extend([
        "",
        "## 2. 五逻辑位跨 Patch 横向逻辑门（85 物理原子：2 对逻辑 Bell + 1 逻辑存储，非 Shor 线路）",
        "",
        "| 场景 | 判定 | 核验码距 d_eff | X 联合编码 vs 5 裸原子 | Z 联合编码 vs 5 裸原子 |",
        "|---|---|---|---|---|",
    ])
    for rec in (tx_current, tx_target):
        bx = rec["bases"]["x"]
        bz = rec["bases"]["z"]
        lines.append(
            f"| {rec['label']} | **{rec['verdict']}** | X:{bx['effective_distance_verified']} / Z:{bz['effective_distance_verified']} | "
            f"{_fmt_ci(bx['joint_encoded'])} vs {_fmt_ci(bx['joint_bare'])} | "
            f"{_fmt_ci(bz['joint_encoded'])} vs {_fmt_ci(bz['joint_bare'])} |"
        )
    (out_dir / "acceptance_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Run 5-point QEC gain acceptance and 5-logical transversal Clifford verification.")
    parser.add_argument("--run", type=Path, default=Path("results/week2/d_handoff/ce"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--shots", type=int, default=4000)
    parser.add_argument("--seed", type=int, default=20261224)
    args = parser.parse_args()
    rep = run_acceptance_suite(args.run, args.out, shots=args.shots, seed=args.seed)
    print(f"Baseline verdict: {rep['current_baseline_acceptance']['verdict']}")
    print(f"Target depol verdict: {rep['model_conditional_target_depolarize']['verdict']}")
    print(f"Target heralded verdict: {rep['model_conditional_target_heralded']['verdict']}")
    print(f"5-logical transversal current: {rep['five_logical_transversal_current']['verdict']}")
    print(f"5-logical transversal target: {rep['five_logical_transversal_target']['verdict']}")


if __name__ == "__main__":
    main()
