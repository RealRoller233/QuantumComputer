"""Run 6-logical-qubit (102-physical-atom) syndrome-coupled Shor-21 across the real
apparatuses implemented in this repository (70S-CE, RB5000 native, RB5000 sub-threshold
gate sensitivity, and FT target envelope) into a fresh runs/<dir> output directory.

Usage:
  .venv/bin/python scripts/run_apparatus_encoded_shor21.py --out runs/apparatus-encoded-shor21
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "code") not in sys.path:
    sys.path.insert(0, str(ROOT / "code"))

from neutral_atom.io import write  # noqa: E402
from neutral_atom.layers.l5_circuit.shor.apparatus_bridge import (  # noqa: E402
    run_70s_ce_encoded_shor21,
    run_rb5000_encoded_shor21,
    run_upgraded_target_encoded_shor21,
)


def _fmt_rate(rec: dict | None) -> str:
    if not rec:
        return "N/A"
    lo, hi = rec["wilson95"]
    return f"{100 * rec['rate']:.2f}% ({rec['successes']}/{rec['total']}, 95% CI {100 * lo:.2f}%–{100 * hi:.2f}%)"


def _render_markdown(summary: dict) -> str:
    lines = [
        "# 6 逻辑位（102 物理原子）装置耦合逐轮纠错 Shor-21 对照报告",
        "",
        "- `validation`: `physical_validation_pending`（全部为模型输出，非实验标定实测）",
        "- **物理资源裸下限**：半经典 Shor-21（$N=21, a=2$）需 **6 逻辑位**（1 复用控制 + 5 工作），按 $d=3$ 旋转表面码每块 17 物理原子计，裸下限为 **$6 \\times 17 = 102$ 个物理原子**（**严格大于 100 原子目标**，且尚未计入跨 patch 路由辅助与魔态制备工厂）。",
        "- **混合仿真边界**：每轮 Shor 迭代运行真实 102 物理原子 Stim 综合征提取 + 跨 patch 横向 CNOT + 物理/泊松光子荧光读出 + PyMatching MWPM 解码，并将解码后的残余逻辑 Pauli 误差与控制位读出翻转直接注入 6 逻辑位态矢量与 $21 = 3 \\times 7$ 连分数恢复；受控模乘非 Clifford 算术在逻辑态矢量层执行（非 28,226 门全物理级 Stim 仿真）。",
        "",
        "## 各装置同随机种子对照（编码 102 原子 vs 裸 6 原子 vs 未解码 102 原子）",
        "",
        "| 装置 / 场景 | 能否实装 102 原子 | 编码 102q 直接分解 $3\\times 7$ | 裸 6q 直接分解 $3\\times 7$ | 未解码 102q 直接分解 | 编码/裸每轮错误率 | 判定 |",
        "|---|---|---|---|---|---|---|",
    ]
    for key in ("ce_70s", "rb5000_native", "rb5000_gate_0p001", "ft_shor21_target"):
        item = summary["scenarios"][key]
        enc_d = (
            item["encoded_102q"].get("direct_factor_success_full_process")
            or item["encoded_102q"].get("direct_factor_success_given_placement")
        )
        bare_d = (
            item["bare_6q"].get("direct_factor_success_full_process")
            or item["bare_6q"].get("direct_factor_success_given_placement")
        )
        raw_d = None
        if item.get("raw_102q_no_decoder"):
            raw_d = (
                item["raw_102q_no_decoder"].get("direct_factor_success_full_process")
                or item["raw_102q_no_decoder"].get("direct_factor_success_given_placement")
            )
        sd = item["syndrome_decoding_stats"]
        enc_r = sd["encoded_round_any_logical_error_rate"]["rate"]
        bare_r = sd["bare_round_any_error_rate"]["rate"]
        host = (
            f"是（{item['resource_accounting']['apparatus_available_main_sites']} 主位点）"
            if item["apparatus_can_physically_host_102_atoms"]
            else f"否（仅 {item['resource_accounting']['apparatus_available_main_sites']} 位点 < 102）"
        )
        lines.append(
            f"| {item['label']} | {host} | {_fmt_rate(enc_d)} | {_fmt_rate(bare_d)} | "
            f"{_fmt_rate(raw_d)} | {100 * enc_r:.2f}% / {100 * bare_r:.2f}% | `{item['verdict']}` |"
        )
    lines.append("")
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser(description="Run 6-logical-qubit encoded Shor-21 across repo apparatuses")
    parser.add_argument("--out", type=Path, required=True, help="Fresh output directory under runs/")
    parser.add_argument(
        "--ce-run",
        type=Path,
        default=ROOT / "results/week2/d_handoff/ce",
        help="70S-CE apparatus run directory",
    )
    parser.add_argument("--shots", type=int, default=200, help="Shots per scenario (default: 200)")
    parser.add_argument("--rb5000-trials", type=int, default=8, help="RB5000 physical trials (default: 8)")
    parser.add_argument("--seed", type=int, default=20261224, help="Base RNG seed")
    args = parser.parse_args()

    out_dir = Path(args.out)
    if out_dir.exists():
        raise FileExistsError(f"choose a fresh output directory: {out_dir}")
    out_dir.mkdir(parents=True, exist_ok=False)

    per_trial = max(1, (args.shots + args.rb5000_trials - 1) // args.rb5000_trials)

    ce_res = run_70s_ce_encoded_shor21(args.ce_run, shots=args.shots, seed=args.seed)
    rb_native = run_rb5000_encoded_shor21(
        n_apparatus_trials=args.rb5000_trials,
        shots_per_trial=per_trial,
        seed=args.seed,
    )
    rb_upgraded_gate = run_rb5000_encoded_shor21(
        n_apparatus_trials=args.rb5000_trials,
        shots_per_trial=per_trial,
        seed=args.seed,
        gate_p_override=0.001,
        idle_p_override=0.001,
        h_p_override=0.0002,
        label_override="RB5000 装置 + 亚阈值门假设 (gate_p=0.001, idle=0.001)",
    )
    ft_target = run_upgraded_target_encoded_shor21(
        ROOT / "configs/upgraded/ft_shor21_target.json",
        shots=args.shots,
        seed=args.seed,
    )

    summary = dict(
        schema="neutral_atom/apparatus-encoded-shor21-suite-v1",
        validation="physical_validation_pending",
        physical_qubits_bare_floor=102,
        exceeds_100_atom_target=True,
        shots_requested=int(args.shots),
        seed=int(args.seed),
        scenarios=dict(
            ce_70s=ce_res,
            rb5000_native=rb_native,
            rb5000_gate_0p001=rb_upgraded_gate,
            ft_shor21_target=ft_target,
        ),
    )
    write(out_dir / "summary.json", summary)
    md = _render_markdown(summary)
    (out_dir / "summary.md").write_text(md, encoding="utf-8")
    print(md)
    print(f"Saved: {(out_dir / 'summary.json').as_posix()}")


if __name__ == "__main__":
    main()
