"""Deep fault-tolerant Shor-21 & 1055 nm large-array physical study script.

Runs:
  1. Real Stim + PyMatching surface-code scaling across d = 3, 5, 7, 9 at p_2Q = 0.3%, 0.2%, 0.1%
  2. Full FT Shor-21 architectural resource ledger (Beauregard non-Clifford T-count, lattice-surgery
     routing patches, Litinski 15-to-1 magic-state distillation factories, total physical atoms, runtime)
  3. 850 nm Rb87 vs 1055 nm Rb87 vs 1055 nm Cs133 (Manetsch benchmark) optical trap power & scattering budget

Writes `ft_deep_study.json` and `ft_deep_study.md` into a fresh `--out runs/<dir>` directory.
"""
from __future__ import annotations

import argparse
from pathlib import Path

from neutral_atom.io import write
from neutral_atom.layers.l5_circuit.shor import (
    compare_850_vs_1055_architectures,
    estimate_ft_shor21_full_architecture,
    sample_stim_surface_code_scaling,
)


def _fmt_sci(v: float | None) -> str:
    return "—" if v is None else f"{v:.2e}"


def run_deep_study(out_dir: Path, *, shots: int = 4000, seed: int = 20261224) -> dict:
    out_dir = Path(out_dir)
    if out_dir.exists():
        raise FileExistsError(f"choose a fresh output directory: {out_dir}")
    out_dir.mkdir(parents=True)

    # 1. Real Stim d=3,5,7,9 scaling across 3 sub-threshold hardware milestones
    stim_sweeps = {}
    for idx, (tag, p2, p1, pro, pleak) in enumerate([
        ("p2q_0.3pct", 0.003, 0.0005, 0.003, 0.0003),
        ("p2q_0.2pct", 0.002, 0.0004, 0.002, 0.0002),
        ("p2q_0.1pct", 0.001, 0.0002, 0.001, 0.0001),
    ]):
        stim_sweeps[tag] = sample_stim_surface_code_scaling(
            distances=(3, 5, 7, 9),
            p_2q=p2,
            p_1q=p1,
            p_ro=pro,
            p_leak_per_2q=pleak,
            round_time_s=200e-6,
            idle_flip_rate_hz=25.0,
            shots=shots,
            seed=seed + idx * 1000,
        )

    # 2. Full FT Shor-21 architectural resource ledger at p_2Q = 0.2% vs 0.1%
    ft_02 = estimate_ft_shor21_full_architecture(
        21, 2, 11, p_2q=0.002, p_1q=0.0004, p_ro=0.002, p_leak_per_2q=0.0002, stim_shots=shots, seed=seed + 5000
    )
    ft_01 = estimate_ft_shor21_full_architecture(
        21, 2, 11, p_2q=0.001, p_1q=0.0002, p_ro=0.001, p_leak_per_2q=0.0001, stim_shots=shots, seed=seed + 6000
    )

    # 3. Dedicated 1055 nm / 100W+ large-array physics comparison (Rb87 vs Cs133)
    nir_cmp = compare_850_vs_1055_architectures(n_sites_list=(240, 2700, 12100), depth_mK=1.0, waist_um=1.0)

    report = dict(
        schema="neutral_atom/ft-shor21-deep-study-v1",
        validation="physical_validation_pending",
        shor_is_error_corrected=False,
        stim_scaling_sweeps=stim_sweeps,
        ft_architecture_02pct=ft_02,
        ft_architecture_01pct=ft_01,
        nir_wavelength_comparison=nir_cmp,
    )
    write(out_dir / "ft_deep_study.json", report)

    lines = [
        "# 升级方案 2 深化研究：容错 Shor-21 架构与 1055 nm 大阵列物理建模",
        "",
        "> 科学声明：`validation: physical_validation_pending`，`shor_is_error_corrected = False`。本报告结合真实 Stim `d=3..9` 表面码抽样、Beauregard 精确非 Clifford 计数、15-to-1 魔态蒸馏开销与含反旋波项的 1055 nm 光镊模型，属架构级与模型条件外推，非实物标定或物理级 Stim 容错 Shor 执行。",
        "",
        "## 1. 真实 Stim + PyMatching 旋转表面码距离压制（`d = 3, 5, 7, 9`，`rounds = d`）",
        "",
        "| 物理参数档 | 拟合压制比 Λ_Stim | d=3 每轮逻辑误差 | d=5 每轮逻辑误差 | d=7 每轮逻辑误差 (或 95% 上界) | d=9 每轮逻辑误差 (或 95% 上界) |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for tag, sc in stim_sweeps.items():
        rmap = {r["distance"]: r for r in sc["rows"]}
        def _cell(d: int) -> str:
            r = rmap[d]
            if r["zero_errors_upper_bound_only"]:
                return f"0/{r['combined_shots']} (< {r['per_round_logical_error_upper95']:.2e})"
            return f"{r['combined_errors']}/{r['combined_shots']} ({r['per_round_logical_error_est']:.2e})"
        lines.append(
            f"| `{tag}` | **{sc['lambda_stim']}** | {_cell(3)} | {_cell(5)} | {_cell(7)} | {_cell(9)} |"
        )

    lines.extend([
        "",
        "## 2. 容错 Shor-21 完整物理资源总账（含路由 + 15-to-1 魔态工厂 + 运行时长）",
        "",
        f"- Beauregard 精确非 Clifford 审计（$N=21, a=2, m=11, \\varepsilon=10^{{-6}}$）：CZ = **{ft_01['nonclifford_audit']['cz_count']:,}**，精确 $T$ 门 = **{ft_01['nonclifford_audit']['exact_t_rotations']:,}**，任意角旋转 = **{ft_01['nonclifford_audit']['arbitrary_angle_rotations']:,}**，Ross–Selinger 合成总 $T$ 门数 = **{ft_01['nonclifford_audit']['estimated_total_t_gates']:,}**。",
        "",
        "| 指标 | `p_2Q = 0.2%` 档 | `p_2Q = 0.1%` 档 |",
        "|---|---:|---:|",
    ])
    a2, a1 = ft_02["architecture_totals"], ft_01["architecture_totals"]
    lines.extend([
        f"| 所需数据码距 `d*`（由实测 Λ_Stim 确定） | **d = {a2['required_data_distance']}** | **d = {a1['required_data_distance']}** |",
        f"| 13 数据逻辑位物理原子数 | {a2['data_physical_qubits']:,} | {a1['data_physical_qubits']:,} |",
        f"| 晶格手术路由辅助物理原子数 | {a2['routing_physical_qubits']:,} | {a1['routing_physical_qubits']:,} |",
        f"| 15-to-1 魔态工厂级别与物理原子数 | {a2['distillation_levels']} 级 ({a2['magic_state_factory_physical_qubits']:,}) | {a1['distillation_levels']} 级 ({a1['magic_state_factory_physical_qubits']:,}) |",
        f"| **总物理原子数（数据 + 路由 + 魔态）** | **{a2['total_physical_qubits']:,}** | **{a1['total_physical_qubits']:,}** |",
        f"| 50% 装载所需静态阱数（含 15% 冗余） | {a2['required_static_traps_at_p50']:,} | {a1['required_static_traps_at_p50']:,} |",
        f"| 估算容错总运行时长（200 μs/轮，单工厂流） | {a2['estimated_ft_runtime_s']:,.1f} s | {a1['estimated_ft_runtime_s']:,.1f} s |",
        f"| 1055 nm $^{{87}}$Rb 对应源端激光功率 (η=35%) | {ft_02['nir_1055nm_rb87_budget']['required_source_power_W']:.1f} W | {ft_01['nir_1055nm_rb87_budget']['required_source_power_W']:.1f} W |",
        f"| 1055 nm $^{{133}}$Cs 对应源端激光功率 (η=35%) | {ft_02['nir_1055nm_cs133_budget']['required_source_power_W']:.1f} W | {ft_01['nir_1055nm_cs133_budget']['required_source_power_W']:.1f} W |",
        "",
        "## 3. 850 nm vs 1055 nm 大阵列光镊物理对比（1 mK 阱深，1 μm 束腰，含反旋波项）",
        "",
        "| 规模（阱数） | 方案 | 单阱功率 (mW) | 光子散射率 (Hz) | 超精细频移 (Hz) | 源端功率 (W) | 阵面跨度 (μm) |",
        "|---:|---|---:|---:|---:|---:|---:|",
    ])
    for r in nir_cmp["rows"]:
        t = r["trap"]
        lines.append(
            f"| {r['n_sites']:,} | {r['tag']} | {t['power_per_tweezer_mW']:.3f} | {t['scattering_rate_Hz']:.2f} | "
            f"{t['hyperfine_differential_shift_Hz']:.1f} | **{r['required_source_power_W']:.2f}** | {r['array_extent_um'][0]:.0f}×{r['array_extent_um'][1]:.0f} |"
        )
    (out_dir / "ft_deep_study.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description="Run deep FT Shor-21 & 1055 nm large-array physical study.")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--shots", type=int, default=4000)
    parser.add_argument("--seed", type=int, default=20261224)
    args = parser.parse_args()
    rep = run_deep_study(args.out, shots=args.shots, seed=args.seed)
    a1 = rep["ft_architecture_01pct"]["architecture_totals"]
    print(
        f"p_2Q=0.1%: Lambda_Stim={rep['stim_scaling_sweeps']['p2q_0.1pct']['lambda_stim']}, "
        f"T_count={rep['ft_architecture_01pct']['nonclifford_audit']['estimated_total_t_gates']:,}, "
        f"d*={a1['required_data_distance']}, total_phys={a1['total_physical_qubits']:,}, "
        f"runtime={a1['estimated_ft_runtime_s']}s, 1055nm_Rb={rep['ft_architecture_01pct']['nir_1055nm_rb87_budget']['required_source_power_W']}W"
    )


if __name__ == "__main__":
    main()
