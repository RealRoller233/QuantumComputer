"""第二周图表；只读取运行目录中的落盘数据。"""
import json

import numpy as np

from . import common, week1


def make_plots(out):
    common.use_headless_backend()
    import matplotlib.pyplot as plt

    config = json.loads((out / "config_used.json").read_text(encoding="utf-8"))
    runtime = config["runtime"]
    dpi = runtime["plot_dpi"]
    distribution = week1.read_csv(out / "loading_distribution.csv")
    baseline = json.loads((out / "preparation.json").read_text(encoding="utf-8"))["loading"]["baseline"]
    fig, ax = plt.subplots(figsize=(7.2, 4.5))
    x = [int(row["n_atoms"]) for row in distribution]
    ax.bar(x, [float(row["empirical_probability"]) for row in distribution], alpha=0.65,
           label=f"Monte Carlo（N={baseline['n_trials']}）")
    ax.plot(x, [float(row["theoretical_probability"]) for row in distribution], "o--",
            color="tab:red", label="Binomial(16, 0.5) 理论值")
    ax.axvline(4, color="grey", ls=":", label="四位门区资源下限")
    ax.set(xlabel="单次装载原子数", ylabel="出现概率", title="正式统计装载数分布（demo_input=0）")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25, axis="y")
    common.savefig(fig, out / "loading_distribution.png", dpi)
    plt.close(fig)

    scan = week1.read_csv(out / "loading_scan.csv")
    p = np.array([float(row["p_load"]) for row in scan])
    rate = np.array([float(row["resource_success_rate"]) for row in scan])
    low = np.array([float(row["resource_wilson_low"]) for row in scan])
    high = np.array([float(row["resource_wilson_high"]) for row in scan])
    theory = np.array([float(row["theoretical_resource_probability"]) for row in scan])
    fig, ax = plt.subplots(figsize=(7.4, 4.7))
    ax.plot(p, theory, "--", color="tab:blue", label="独立 Bernoulli 理论值")
    ax.errorbar(p, rate, yerr=np.vstack([rate-low, high-rate]), fmt="o", capsize=3,
                color="tab:blue", label="A 资源充足率（Wilson 95%）")
    d_path = out / "d_rearrangement_summary.json"
    if d_path.exists():
        d_summary = json.loads(d_path.read_text(encoding="utf-8"))
        points = d_summary.get("points", [])
        dp = np.array([row["p_load"] for row in points])
        dr = np.array([row["rearrangement_success_rate"] for row in points])
        dlow = np.array([row["wilson_low"] for row in points])
        dhigh = np.array([row["wilson_high"] for row in points])
        ax.errorbar(dp, dr, yerr=np.vstack([dr-dlow, dhigh-dr]), fmt="s", capsize=3,
                    color="tab:green", markerfacecolor="none", markeredgewidth=1.5,
                    label="D 几何重排成功率（模型，Wilson 95%）")
    ax.set(xlabel="外生单站装载概率 p_load", ylabel="成功比例", ylim=(-0.03, 1.03),
           title="装载资源与阵列准备成功率分开统计")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)
    common.savefig(fig, out / "loading_success_scan.png", dpi)
    plt.close(fig)

    optimization = json.loads((out / "optimization.json").read_text(encoding="utf-8"))
    trap = optimization["tweezer_candidates"]
    gate = optimization["gate_candidates"]
    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.4))
    depths = np.array([row["depth_mK"] for row in trap])
    power = np.array([row["total_power_all_sites_mW"] for row in trap])
    feasible = np.array([row["feasible"] for row in trap])
    axes[0].plot(depths, power, "o-", color="tab:blue", label="20 位点总功率")
    axes[0].scatter(depths[~feasible], power[~feasible], marker="x", s=80,
                    color="tab:red", label="不满足 kBT/U0≤0.2")
    selected = optimization["selected"]
    axes[0].scatter([selected["tweezer_depth_mK"]], [selected["tweezer_total_power_all_sites_mW"]],
                    marker="*", s=180, color="tab:green", label="约束内最小功率候选")
    axes[0].set(xlabel="阱深 U0/kB (mK)", ylabel="总功率 (mW)", title="固定 850 nm、1 μm 束腰")
    axes[0].grid(alpha=0.3)
    axes[0].legend(fontsize=8)
    gx = np.array([row["R_um"] for row in gate])
    gv = np.array([row["v_over_omega"] for row in gate])
    colors = ["tab:green" if row["feasible"] else "tab:red" for row in gate]
    axes[1].bar(gx, gv, width=0.28, color=colors, alpha=0.75)
    axes[1].axhline(20, color="grey", ls="--", label="工程参考线 V/Ω=20")
    axes[1].set(xlabel="门距候选 (μm)", ylabel="ARC 直接 V/Ω", title="只比较已保存直接失谐点")
    axes[1].grid(alpha=0.3, axis="y")
    axes[1].legend(fontsize=8)
    fig.suptitle("离散候选筛选，不代表全局物理最优", y=1.02)
    common.savefig(fig, out / "parameter_optimization.png", dpi)
    plt.close(fig)

    grid = optimization["temperature_depth_grid"]
    temperatures = sorted({row["temperature_uK"] for row in grid})
    depths = sorted({row["depth_mK"] for row in grid})
    ratio = np.array([[next(row["temperature_to_depth_ratio"] for row in grid
                            if row["temperature_uK"] == temp and row["depth_mK"] == depth)
                       for depth in depths] for temp in temperatures])
    fig, ax = plt.subplots(figsize=(7.4, 4.5))
    screen = config["optimization"]["tweezer"]
    image = ax.pcolormesh(depths, temperatures, ratio, shading="nearest", cmap="viridis")
    ax.set_xticks(depths)
    ax.set_yticks(temperatures)
    ax.contour(depths, temperatures, ratio, levels=[screen["max_temperature_to_depth_ratio"]],
               colors="white", linewidths=1.5)
    ax.scatter([selected["tweezer_depth_mK"]], [screen["screening_temperature_uK"]], marker="*", s=180,
               color="tab:red", label="当前筛选工作点")
    ax.set(xlabel="阱深 U0/kB (mK)", ylabel="外生平衡温度 (μK)", title="温度—阱深工程筛选（非高保真判据）")
    fig.colorbar(image, ax=ax, label="kBT/U0")
    ax.legend(fontsize=8)
    common.savefig(fig, out / "temperature_depth_screening.png", dpi)
    plt.close(fig)
