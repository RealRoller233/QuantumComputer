"""Reproducible Shor-21 (N=21, a=2, work=5, control=11) audit, L1-L5 provenance, and 5-logical memory runner."""
from __future__ import annotations

import argparse
import math
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "code") not in sys.path:
    sys.path.insert(0, str(ROOT / "code"))

import numpy as np

from neutral_atom.io import read, write
from neutral_atom.layers.l5_circuit.shor.noise import execute_shor
from neutral_atom.qec import compare_multi_patch_memory
from neutral_atom.qec_mapping import build_extended_noise
from neutral_atom.runner import execute as execute_physics_run, write_run_metadata


def _fmt_rate(rec: dict | None, na_text: str = "未接入 / N/A") -> str:
    if rec is None:
        return na_text
    lo, hi = rec["wilson95"]
    num = rec["successes"] if "successes" in rec else rec["errors"]
    den = rec["total"] if "total" in rec else rec["shots"]
    return f"{num:,}/{den:,} = {rec['rate']:.2%} (Wilson 95%: {lo:.2%}–{hi:.2%})"


def _run_five_logical_memory(physics_run: Path, out_dir: Path, *, shots: int, seed: int) -> dict:
    """Run independent 5-patch d=3 rotated surface-code memory verification (85 physical qubits <= 100)."""
    mapping = read(physics_run / "L4/mapping.json")
    comp_ref_path = physics_run / "L5/comparison.json"
    comp_ref = read(comp_ref_path) if comp_ref_path.is_file() else {}
    rounds = int(comp_ref.get("rounds", 3))
    duration_s = float(comp_ref.get("duration_s", 60e-6))
    round_time_s = duration_s / rounds if rounds > 0 else 20e-6

    # Match upstream bare_exact if available; otherwise use standard 20 Hz foundation reference
    bare_exact = comp_ref.get("bare_exact")
    if bare_exact is not None and 0.0 < float(bare_exact) < 0.5 and duration_s > 0:
        idle_flip_rate_hz = -math.log1p(-2.0 * float(bare_exact)) / (2.0 * duration_s)
    else:
        idle_flip_rate_hz = 20.0

    physics = dict(rounds=rounds, idle_flip_rate_hz=idle_flip_rate_hz)
    machine = dict(round_time_s=round_time_s)
    precision = dict(shots=shots, seed=seed)

    out_dir.mkdir(parents=True, exist_ok=False)
    cond_dir = out_dir / "conditional_pauli"
    ext_dir = out_dir / "extended_leakage_bound"

    cond_report = compare_multi_patch_memory(
        cond_dir,
        physics,
        machine,
        precision,
        gate_p=dict(pauli2=mapping["cx_pauli_channel_2"]),
        n_patches=5,
    )

    optics = None
    for cand in (physics_run / "L4/raman_schedule.json", physics_run / "L1/optical_schedule.json"):
        if cand.is_file():
            optics = read(cand)
            break
    raman_npz = None
    npz_path = physics_run / "L4/raman_thermal.npz"
    if npz_path.is_file():
        with np.load(npz_path, allow_pickle=False) as z:
            raman_npz = {k: z[k].copy() for k in z.files}
    cam_path = physics_run / "L5/camera.json"
    camera = read(cam_path) if cam_path.is_file() else read(physics_run / "report.json").get("camera")

    ext_noise = build_extended_noise(
        mapping,
        optics=optics,
        raman_npz=raman_npz,
        camera=camera,
        loss_mode="depolarize_bound",
    )
    ext_report = compare_multi_patch_memory(
        ext_dir,
        physics,
        machine,
        precision,
        extended_noise=ext_noise,
        n_patches=5,
    )

    summary = dict(
        schema="neutral_atom/five-logical-memory-audit-v1",
        validation="physical_validation_pending",
        source_physics_run=physics_run.as_posix(),
        coupled_to_shor_circuit=False,
        shor_is_error_corrected=False,
        n_patches=5,
        distance=3,
        total_physical_qubits=85,
        fits_within_100_atom_target=True,
        conditional_pauli=cond_report,
        extended_leakage_bound=ext_report,
    )
    write(out_dir / "summary.json", summary)
    return summary


def _render_audit_markdown(audit: dict) -> str:
    ideal = audit["runs"]["ideal_5plus11"]["shor"]
    qft = audit["runs"]["noisy_qft_only"]["shor"]
    surr = audit["runs"]["noisy_beauregard_surrogate"]["shor"]
    prov = audit["runs"]["noisy_beauregard_surrogate"]["noise_profile"]["l1_l5_provenance"]
    mem = audit["five_logical_memory"]
    order_audit = ideal["order_and_bit_order_audit"]
    bit_audit = order_audit["bit_order_audit"]

    lines = [
        "# Shor-21（N=21, a=2, work=5, control=11）审计与 L1–L5 贯通报告",
        "",
        f"- **模型校验状态**：`validation = {audit['validation']}`（均为仿真模型输出，非实验实测）",
        f"- **上游 L1–L5 物理运行**：`{audit['physics_run']}`",
        f"- **Shor 纠错执行状态**：`shor_is_error_corrected = False`（Shor 线路为物理级仿真；五逻辑存储 patch 为独立存储验证，**未接入** Shor 逻辑门与跨 patch 译码）",
        "",
        "## 1. 目标线路数学核对（N=21, a=2, work=5, control=11）",
        "",
        f"- **乘法阶**：$r = {order_audit['base_order_r']}$（$2^6 = 64 \\equiv 1 \\pmod{{21}}$，$2^3 \\pm 1 = 7, 9 \\Rightarrow \\gcd(7,21)=7,\\ \\gcd(9,21)=3$）",
        f"- **寄存器与位序契约**：`{bit_audit['register_order']}`；`{bit_audit['control_bit_order']}`",
        f"- **逆 QFT 位序与校验**：`{bit_audit['iqft_bit_order']}`；与 `np.fft.fft / sqrt(2048)` 交叉校验最大误差 = `{bit_audit['fft_cross_check_max_abs_error']:.3e}`（`passed={bit_audit['passed']}`）",
        f"- **测量位序**：`{bit_audit['measurement_bit_order']}`",
        "",
        "### 11 级受控模乘因子（$k = 0 \\dots 10$）",
        "",
        "| 控制比特 $k$ | 位权 $2^{10-k}$ | 指数 $2^{10-k}$ | 模乘因子 $a^{2^{10-k}} \\bmod 21$ |",
        "|---:|---:|---:|---:|",
    ]
    for st in order_audit["stage_multipliers"]:
        lines.append(
            f"| {st['control_qubit']} | $2^{{{st['bit_weight']}}}$ | {st['exponent']} | {st['multiplier_mod_N']} |"
        )

    lines += [
        "",
        "## 2. 资源口径严格区分（算法位数 vs 编译器位数 vs 实际模拟）",
        "",
        "| 运行路径 | 算法线路总位数 | Beauregard 编译器资源位数 | 实际态矢量模拟位数 | 实际执行方式（是否 16 位逐门） |",
        "|---|---:|---:|---:|---|",
    ]
    for name, label in (
        ("ideal_5plus11", "理想 5+11 基准"),
        ("noisy_qft_only", "物理噪声（qft_only）"),
        ("noisy_beauregard_surrogate", "物理噪声（beauregard_gate_budget_surrogate）"),
    ):
        ra = audit["runs"][name]["shor"]["resource_accounting"]
        lines.append(
            f"| {label} | {ra['algorithm_circuit_qubits']} ({ra['algorithm_work_qubits']}+{ra['algorithm_control_qubits']}) | "
            f"{ra['compiler_resource_qubits']} (2n+3) | {ra['actually_simulated_statevector_qubits']} | "
            f"`{ra['simulation_execution_kind']}`（`is_gate_by_gate_algorithm_execution={ra['is_gate_by_gate_algorithm_execution']}`） |"
        )

    lines += [
        "",
        f"> **关键说明**：Beauregard (2003) 编译器在 13 比特（1 复用控制 + 5 工作 + 6 累加 + 1 进位辅助）上为 11 级受控模乘 + 11 位逆 QFT 给出原生门预算（CZ = `{surr['gate_budget_summary']['cz_count']:,}`，1Q = `{surr['gate_budget_summary']['single_qubit_count']:,}`）。该门预算**不是** 16 位 `5+11` 线路的逐门执行结果；在 `beauregard_gate_budget_surrogate` 路径中仅作为聚合门预算噪声代理作用在 11 位延迟测量态矢量上。",
        "",
        "## 3. L1–L5 输入溯源与接入状态（未接入层不以 1.0 掩盖）",
        "",
        "| 层级 | 是否进入 Shor shot 判定 | 接入状态 | 实际消费文件 | 消费字段与单位 | 默认假设 / 边界 |",
        "|---|---|---|---|---|---|",
    ]
    for key in (
        "L1_optics_and_control",
        "L2_preparation_and_loading",
        "L3_rearrangement",
        "L3_transport",
        "L4_single_qubit_gate",
        "L4_two_qubit_gate",
        "L5_readout",
        "L5_qec_memory",
    ):
        p = prov[key]
        files_s = ", ".join(f"`{f}`" for f in p["source_files"]) if p["source_files"] else "无"
        fields_s = "; ".join(p["fields_consumed"]) if p["fields_consumed"] else "未消费"
        lines.append(
            f"| `{key}` | {'是' if p['enters_shor_shot_decision'] else '**否（未接入）**'} | "
            f"`{p['connection_status']}` | {files_s} | {fields_s} | {p['default_assumptions']} |"
        )

    lines += [
        "",
        "## 4. 全过程 Shot 分母与 10 桶互斥计数（总和严格守恒）",
        "",
        "| 终态分类 | 理想 5+11 | 物理噪声 `qft_only` | 物理噪声 `beauregard_gate_budget_surrogate` |",
        "|---|---:|---:|---:|",
    ]
    buckets = [
        ("loading_insufficient", "装载不足（L2）"),
        ("rearrangement_failed", "重排失败（L3）"),
        ("transport_initially_unbound", "初态未束缚（L3）"),
        ("transport_loss", "运输损失（L3）"),
        ("gate_leakage", "门泄漏（L4）"),
        ("readout_loss", "读出丢失（L5）"),
        ("readout_error", "读数错误致未分解（L5）"),
        ("gate_error", "门错误致未分解（L4）"),
        ("continued_fraction_failed", "连分数/gcd 失败（无门/读出故障）"),
        ("factor_recovered", "因子恢复成功 (3, 7)"),
    ]
    for bk, label in buckets:
        lines.append(
            f"| {label} (`{bk}`) | {ideal['terminal_counts'][bk]:,} | "
            f"{qft['terminal_counts'][bk]:,} | {surr['terminal_counts'][bk]:,} |"
        )
    lines.append(
        f"| **总尝试数（总分母）** | **{ideal['attempts']:,}** (seed={ideal['seed']}) | "
        f"**{qft['attempts']:,}** (seed={qft['seed']}) | **{surr['attempts']:,}** (seed={surr['seed']}) |"
    )

    lines += [
        "",
        "### 条件分解率 vs 给定布局分解率 vs 全流程分解率（Wilson 95% 区间）",
        "",
        "| 指标 | 理想 5+11 | 物理噪声 `qft_only` | 物理噪声 `beauregard_gate_budget_surrogate` |",
        "|---|---|---|---|",
        f"| 条件直接分解率（÷ 可读样本） | {_fmt_rate(ideal['conditional_factor_success_direct'], '无可读样本')} | {_fmt_rate(qft['conditional_factor_success_direct'], '无可读样本')} | {_fmt_rate(surr['conditional_factor_success_direct'], '无可读样本')} |",
        f"| 条件扩展分解率（含 ≤4 倍 ÷ 可读样本） | {_fmt_rate(ideal['conditional_factor_success_extended'], '无可读样本')} | {_fmt_rate(qft['conditional_factor_success_extended'], '无可读样本')} | {_fmt_rate(surr['conditional_factor_success_extended'], '无可读样本')} |",
        f"| 给定布局直接分解率（÷ 布局就绪尝试） | {_fmt_rate(ideal['given_layout_factor_success_direct'], '无布局就绪样本')} | {_fmt_rate(qft['given_layout_factor_success_direct'], '无布局就绪样本')} | {_fmt_rate(surr['given_layout_factor_success_direct'], '无布局就绪样本')} |",
        f"| 给定布局扩展分解率（÷ 布局就绪尝试） | {_fmt_rate(ideal['given_layout_factor_success_extended'], '无布局就绪样本')} | {_fmt_rate(qft['given_layout_factor_success_extended'], '无布局就绪样本')} | {_fmt_rate(surr['given_layout_factor_success_extended'], '无布局就绪样本')} |",
        f"| 全流程扩展分解率（含 L2 装载 + L3 重排） | {_fmt_rate(ideal['full_process_factor_success_extended'], '不适用（理想基准）')} | {_fmt_rate(qft['full_process_factor_success_extended'], 'null（' + str(qft.get('full_process_not_available_reason')) + '）')} | {_fmt_rate(surr['full_process_factor_success_extended'], 'null（' + str(surr.get('full_process_not_available_reason')) + '）')} |",
        f"| 均匀随机猜测直接基线 | {ideal['random_baseline']['direct_factor_probability']:.2%} | {qft['random_baseline']['direct_factor_probability']:.2%} | {surr['random_baseline']['direct_factor_probability']:.2%} |",
        "",
        "## 5. 五逻辑存储 Patch 独立验证（未接入 Shor 线路）",
        "",
        f"- **配置**：`{mem['n_patches']}` 个独立 $d=3$ 旋转表面码存储 patch（每 patch 17 物理比特，合计 **{mem['total_physical_qubits']} 物理比特 ≤ 100 原子**），{mem['conditional_pauli']['rounds']} 轮（`{mem['conditional_pauli']['duration_s']*1e6:.1f} us`），每通道 `{mem['conditional_pauli']['shots']:,}` shots（seed={mem['conditional_pauli']['seed']}）。",
        "- **严格边界**：`coupled_to_shor_circuit = False`，`shor_is_error_corrected = False`。以下数据仅刻画独立存储循环，不能解读为 Shor-21 纠错执行结果。",
        "",
        "| 噪声通道 | 基底 | 单 patch 平均逻辑错误率 | 5-patch 联合逻辑错误率 (Wilson 95%) | 5 裸原子等时长联合错误率 (Wilson 95%) |",
        "|---|---|---:|---|---|",
    ]
    for ch_key, ch_label in (
        ("conditional_pauli", "条件 CZ Pauli-twirl（无泄漏）"),
        ("extended_leakage_bound", "扩展（CZ + Raman 1Q + 相机翻转 + 泄漏去极化上界）"),
    ):
        ch = mem[ch_key]
        for b in ("x", "z"):
            bd = ch["bases"][b]
            lines.append(
                f"| {ch_label} | {b.upper()} | {bd['mean_single_patch_encoded_rate']:.2%} | "
                f"{_fmt_rate(bd['joint_all_patches_error_encoded'])} | "
                f"{_fmt_rate(bd['joint_all_patches_error_bare'])} |"
            )

    lines += [
        "",
        "## 6. 仿真边界与不可直接比较声明",
        "",
        "1. **理想 5+11 基准 vs 物理噪声路径不可直接等同**：理想基准演化完整 16 位态矢量且采用精确受控模乘置换 Oracle、不含任何 L1–L5 物理损耗；物理噪声路径引入了 L3 运输、L4 门噪声/泄漏与 L5 相机丢失/误判。",
        "2. **`qft_only` vs `beauregard_gate_budget_surrogate` 不可直接等同**：`qft_only` 仅对 11 位逆 QFT（125 个原生 CZ）逐门注噪，忽略了模指数运算门误差；`beauregard_gate_budget_surrogate` 用 13 位 Beauregard 编译器的全部模乘门数作聚合代理（非 16 位逐门演化），反映深线路噪声瓶颈。",
        "3. **Shor 物理仿真 vs 五逻辑存储 patch 不可混为一体**：5-patch 存储仅验证独立静止存储循环（且在当前 70S-CE 参数下尚未出现相对裸原子的纠错收益），尚未接入逻辑 Shor 门、跨 patch 交互与实时综合征译码。",
        "4. **未覆盖物理项**：仍不含 L1 视场/功率/AOD 截断、16 原子专用 L3 几何重排求解、中间态散射、里德伯自发辐射、激光相位/强度噪声及全过程关联原子丢失。",
    ]
    return "\n".join(lines) + "\n"


def run_audit(
    *,
    config_path: Path,
    out_dir: Path,
    physics_run: Path | None = None,
    physics_config: Path = ROOT / "configs/week2/d_70s_ce.json",
    shor_shots: int | None = None,
    qec_shots: int = 5000,
    seed: int | None = None,
    loading_mode: str = "not_connected",
    reservoir_sites: int | None = None,
    rearrangement_mode: str = "not_connected",
    rearrangement_report: Path | None = None,
    rearrangement_scenario: str | None = None,
) -> dict:
    out_dir = Path(out_dir)
    if out_dir.exists():
        raise FileExistsError(f"choose a fresh output directory: {out_dir}")
    out_dir.mkdir(parents=True, exist_ok=False)
    start = time.monotonic()

    cfg = read(config_path)
    eff_shots = int(shor_shots) if shor_shots is not None else int(cfg["shots"])
    eff_seed = int(seed) if seed is not None else int(cfg["seed"])

    if physics_run is None:
        physics_dir = out_dir / "physics_ce"
        execute_physics_run(physics_config, physics_dir, validate=True)
    else:
        physics_dir = Path(physics_run).resolve()
        if not (physics_dir / "L4/mapping.json").is_file():
            raise FileNotFoundError(f"physics_run missing L4/mapping.json: {physics_dir}")

    # Build temporary per-path configs preserving reproducibility snapshots inside each run subdir
    ideal_dir = out_dir / "ideal_5plus11"
    qft_dir = out_dir / "noisy_qft_only"
    surr_dir = out_dir / "noisy_beauregard_surrogate"
    mem_dir = out_dir / "five_logical_memory"

    base_cfg = dict(cfg)
    base_cfg["shots"] = eff_shots
    base_cfg["seed"] = eff_seed
    base_cfg["loading_mode"] = loading_mode
    base_cfg["reservoir_sites"] = reservoir_sites
    base_cfg["rearrangement_mode"] = rearrangement_mode
    base_cfg["rearrangement_report"] = str(rearrangement_report.resolve()) if rearrangement_report else None
    base_cfg["rearrangement_scenario"] = rearrangement_scenario

    cfg_snapshot_path = out_dir / "audit_input_config.json"
    write(cfg_snapshot_path, base_cfg)

    r_ideal = execute_shor(
        cfg_snapshot_path,
        ideal_dir,
        ideal_only=True,
        shots_override=eff_shots,
        seed_override=eff_seed,
    )
    r_qft = execute_shor(
        cfg_snapshot_path,
        qft_dir,
        physics_run=physics_dir,
        noise_scope="qft_only",
        shots_override=eff_shots,
        seed_override=eff_seed,
    )
    r_surr = execute_shor(
        cfg_snapshot_path,
        surr_dir,
        physics_run=physics_dir,
        noise_scope="beauregard_gate_budget_surrogate",
        shots_override=eff_shots,
        seed_override=eff_seed,
    )
    five_mem = _run_five_logical_memory(physics_dir, mem_dir, shots=qec_shots, seed=eff_seed)

    audit = dict(
        schema="neutral_atom/shor21-5plus11-audit-v1",
        validation="physical_validation_pending",
        target_circuit=dict(modulus=cfg["modulus"], base=cfg["base"], work_qubits=5, control_qubits=cfg["counting_qubits"]),
        physics_run=physics_dir.as_posix(),
        shor_shots=eff_shots,
        qec_shots=qec_shots,
        seed=eff_seed,
        runs=dict(
            ideal_5plus11=r_ideal,
            noisy_qft_only=r_qft,
            noisy_beauregard_surrogate=r_surr,
        ),
        five_logical_memory=five_mem,
        subdirectories=dict(
            ideal_5plus11="ideal_5plus11",
            noisy_qft_only="noisy_qft_only",
            noisy_beauregard_surrogate="noisy_beauregard_surrogate",
            five_logical_memory="five_logical_memory",
        ),
    )
    write(out_dir / "audit_report.json", audit)
    (out_dir / "audit_report.md").write_text(_render_audit_markdown(audit), encoding="utf-8")
    write_run_metadata(out_dir, start, eff_seed)
    return audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=ROOT / "configs/shor21_5plus11.json")
    parser.add_argument("--physics-run", type=Path, default=None, help="Existing L1-L5 d_70s_ce run directory (if omitted, runs configs/week2/d_70s_ce.json into --out/physics_ce)")
    parser.add_argument("--physics-config", type=Path, default=ROOT / "configs/week2/d_70s_ce.json")
    parser.add_argument("--out", type=Path, required=True, help="Fresh output directory (must not exist)")
    parser.add_argument("--shots", type=int, default=None, help="Override Shor shots")
    parser.add_argument("--qec-shots", type=int, default=5000, help="Shots per basis for independent 5-logical-patch d=3 memory")
    parser.add_argument("--seed", type=int, default=None, help="Override RNG seed")
    parser.add_argument("--loading-mode", choices=("not_connected", "bernoulli_from_l2"), default="not_connected")
    parser.add_argument("--reservoir-sites", type=int, default=None)
    parser.add_argument("--rearrangement-mode", choices=("not_connected", "external_batch_report"), default="not_connected")
    parser.add_argument("--rearrangement-report", type=Path, default=None)
    parser.add_argument("--rearrangement-scenario", type=str, default=None)
    args = parser.parse_args()

    audit = run_audit(
        config_path=args.config,
        out_dir=args.out,
        physics_run=args.physics_run,
        physics_config=args.physics_config,
        shor_shots=args.shots,
        qec_shots=args.qec_shots,
        seed=args.seed,
        loading_mode=args.loading_mode,
        reservoir_sites=args.reservoir_sites,
        rearrangement_mode=args.rearrangement_mode,
        rearrangement_report=args.rearrangement_report,
        rearrangement_scenario=args.rearrangement_scenario,
    )
    print(
        f"completed Shor-21 (5+11) audit -> {args.out} "
        f"(ideal direct={audit['runs']['ideal_5plus11']['shor']['given_layout_factor_success_direct']['rate']:.2%}, "
        f"qft_only given_layout={audit['runs']['noisy_qft_only']['shor']['given_layout_factor_success_direct']['rate']:.2%}, "
        f"surrogate given_layout={audit['runs']['noisy_beauregard_surrogate']['shor']['given_layout_factor_success_direct']['rate']:.2%})"
    )


if __name__ == "__main__":
    main()
