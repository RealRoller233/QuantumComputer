"""Read-only plotting and Markdown reporting for RSA5 (Shor) runs and scans."""
from __future__ import annotations

from pathlib import Path

import numpy as np

from ....io import read


def _fmt_rate(rec: dict | None) -> str:
    if rec is None:
        return "无可用可读样本"
    lo, hi = rec["wilson95"]
    return f"{rec['successes']:,} / {rec['total']:,} = {rec['rate']:.2%}（95% Wilson: {lo:.2%}–{hi:.2%}）"


def render_shor_run(run_dir: Path) -> tuple[Path, Path]:
    """Read persisted Shor outputs only (never recompute physics) and write summary PNG + Markdown."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    run_dir = Path(run_dir)
    report = read(run_dir / "report.json")
    shor = report["shor"]
    shor_dir = run_dir / "L5/shor"

    noisy_dist_path = shor_dir / "noisy_distribution.json"
    ideal_dist_path = shor_dir / "ideal_distribution.json"
    if noisy_dist_path.is_file():
        dist = read(noisy_dist_path)
        ideal_probs = np.asarray(dist["ideal_probabilities"], dtype=float)
        obs_counts = np.asarray(dist["observed_counts"], dtype=float)
        obs_probs = obs_counts / obs_counts.sum() if obs_counts.sum() > 0 else np.zeros_like(obs_counts)
    else:
        dist = read(ideal_dist_path)
        ideal_probs = np.asarray(dist["probabilities"], dtype=float)
        obs_probs = ideal_probs

    Q = len(ideal_probs)
    xs = np.arange(Q)

    fig, (ax_spec, ax_term) = plt.subplots(1, 2, figsize=(12.2, 4.8), layout="constrained")
    ax_spec.plot(xs, ideal_probs, color="#2f6690", lw=1.2, alpha=0.85, label="Ideal QFT theory")
    if noisy_dist_path.is_file():
        if obs_probs.sum() > 0:
            ax_spec.vlines(xs, 0, obs_probs, color="#d97724", lw=1.0, alpha=0.75, label="Observed readable freq.")
        else:
            ax_spec.text(
                0.5, 0.5, "No readable shots\n(all lost before readout)",
                transform=ax_spec.transAxes, ha="center", va="center",
                color="#b63a4c", fontsize=11, bbox=dict(facecolor="#fff3f3", edgecolor="#b63a4c"),
            )
    ax_spec.set_xlim(0, Q - 1)
    ax_spec.set_xlabel(f"Measured counting value y (0..{Q-1})")
    ax_spec.set_ylabel("Probability")
    ax_spec.set_title(f"N={shor['modulus']}, a={shor['base']} ({shor['scope']})")
    ax_spec.grid(alpha=0.25)
    ax_spec.legend(fontsize=8.5, loc="upper right")

    tc = shor["terminal_counts"]
    if "factor_recovered" in tc:
        labels_map = [
            ("factor_recovered", "Factor recovered", "#2d7d6f"),
            ("continued_fraction_failed", "CF/gcd failed", "#6c8ebf"),
            ("gate_error", "Gate error", "#457b9d"),
            ("readout_error", "Readout error", "#c97a2b"),
            ("readout_loss", "Readout loss", "#e09f3e"),
            ("gate_leakage", "Gate leakage", "#b63a4c"),
            ("transport_loss", "Transport loss", "#8e6c88"),
            ("transport_initially_unbound", "Initially unbound", "#5c677d"),
            ("rearrangement_failed", "Rearrangement failed", "#7f5539"),
            ("loading_insufficient", "Loading insufficient", "#3d405b"),
        ]
    else:
        labels_map = [
            ("factor_found", "Factor found", "#2d7d6f"),
            ("factor_failed", "Readable, no factor", "#6c8ebf"),
            ("readout_loss", "Readout loss", "#e09f3e"),
            ("gate_leakage", "Gate leakage", "#b63a4c"),
            ("transport_loss", "Transport loss", "#8e6c88"),
            ("transport_initially_unbound", "Initially unbound", "#5c677d"),
        ]
    names = [lbl for _, lbl, _ in labels_map]
    vals = [tc.get(k, 0) for k, _, _ in labels_map]
    cols = [c for _, _, c in labels_map]
    bars = ax_term.barh(names[::-1], vals[::-1], color=cols[::-1])
    for bar, v in zip(bars, vals[::-1], strict=True):
        if v > 0:
            ax_term.text(v + max(vals) * 0.015, bar.get_y() + bar.get_height() / 2,
                         f"{v:,}", va="center", fontsize=8.5)
    ax_term.set_xlim(0, max(1, max(vals) * 1.18))
    ax_term.set_xlabel(f"Attempts (total = {shor['attempts']:,})")
    ax_term.set_title("Attempt Terminal Breakdown")
    ax_term.grid(axis="x", alpha=0.25)

    fig.suptitle("RSA5 Shor Factoring · model output · physical validation pending")
    png_path = run_dir / "shor_summary.png"
    fig.savefig(png_path, dpi=150)
    plt.close(fig)

    res_est = report.get("resource_estimate", {})
    lines = [
        f"# RSA5 Shor 因子分解运行报告（N={shor['modulus']}, a={shor['base']}）",
        "",
        f"模型输出 · `validation: {report.get('validation', 'physical_validation_pending')}` · 口径 `{shor['scope']}`。",
        "",
        "## 三层统计口径（附 Wilson 95% 区间）",
        "",
        f"- **条件周期提取率**（分母为可读样本）：{_fmt_rate(shor.get('conditional_period_extraction'))}",
        f"- **条件直接分解率**（直接连分数命中 `3×7` ÷ 可读样本）：{_fmt_rate(shor.get('conditional_factor_success_direct'))}",
        f"- **给定布局端到端直接分解率**（直接连分数命中 `3×7` ÷ 总尝试数）：{_fmt_rate(shor.get('given_layout_factor_success_direct'))}",
        f"- **给定布局端到端扩展分解率**（含小倍数 `<= {shor.get('max_multiplier', 4)}` ÷ 总尝试数）：{_fmt_rate(shor.get('given_layout_factor_success_extended'))}",
        f"- **均匀随机猜测基线（直接分解）**：{shor['random_baseline']['direct_factor_probability']:.2%}",
        f"- **单次分解期望物理尝试数（直接）**："
        + (f"{shor['expected_attempts_to_factor_direct']:.2f} 次"
           if shor.get("expected_attempts_to_factor_direct") is not None else "不可达（本次无成功样本）"),
        "",
        "## 尝试终态计数守恒",
        "",
        "| 终态 | 次数 |",
        "|---|---:|",
    ]
    for k, lbl, _ in labels_map:
        lines.append(f"| {lbl} (`{k}`) | {tc.get(k, 0):,} |")
    lines.append(f"| **总尝试数** | **{shor['attempts']:,}** |")

    if res_est:
        lines += [
            "",
            "## 原生门级资源统计与 5 位十进制附录",
            "",
            f"- RSA5 ($N={shor['modulus']}$) Beauregard 编译器：13 比特（`{res_est.get('rsa5_beauregard_qubits')}`），"
            f"真实原生 CZ 门数 **`{res_est.get('rsa5_full_cz'):,}`**。",
            f"- 5 位十进制附录（$N={res_est.get('decimal_5digit_modulus')}$）：Beauregard 需 **`{res_est.get('decimal_5digit_beauregard_qubits')}`** 比特"
            f"（超越 20 比特全态矢量上限，仅做解析估算），原生 CZ 上界 **`{res_est.get('decimal_5digit_estimated_cz'):,}`**。",
        ]

    lines += [
        "",
        "![Shor 结果汇总](shor_summary.png)",
        "",
        "[逐次尝试记录](L5/shor/attempts.csv) · [资源估算](resource_estimate.json) · [机器可读报告](report.json)",
    ]
    md_path = run_dir / "Shor运行报告.md"
    md_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return png_path, md_path


def plot_shor_scan(scan_summary: dict, out_png: Path) -> Path:
    """Render 3-panel sensitivity scan figure: CZ error, readout retention, readout flip."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    rows = scan_summary["scan_rows"]
    ideal_direct = scan_summary["ideal_direct_factor_probability"]
    rand_direct = scan_summary["random_direct_factor_probability"]

    fig, axes = plt.subplots(1, 3, figsize=(14.2, 4.6), sharey=True, layout="constrained")

    def plot_curve(ax, subset, label, color, fmt, x_key="param_value", logx=False):
        xs = np.array([r[x_key] for r in subset], dtype=float)
        ys = np.array([r["e2e_direct_rate"] for r in subset], dtype=float)
        lo = np.maximum(0.0, ys - np.array([r["e2e_direct_wilson_low"] for r in subset], dtype=float))
        hi = np.maximum(0.0, np.array([r["e2e_direct_wilson_high"] for r in subset], dtype=float) - ys)
        if logx:
            # Map 0 -> leftmost display anchor for log axis clarity
            pos = xs[xs > 0]
            zero_x = (pos.min() / 3.0) if len(pos) else 1e-7
            x_plot = np.where(xs > 0, xs, zero_x)
            ax.set_xscale("log")
        else:
            x_plot = xs
        ax.errorbar(x_plot, ys, yerr=[lo, hi], fmt=fmt, color=color, capsize=3, lw=1.6, label=label)

    # Panel 1: CZ total error rate scan
    ax0 = axes[0]
    ax0.axhline(ideal_direct, color="#2d7d6f", ls="--", lw=1.2, label=f"Ideal theory ({ideal_direct:.1%})")
    ax0.axhline(rand_direct, color="#666666", ls=":", lw=1.2, label=f"Random guess ({rand_direct:.1%})")
    plot_curve(
        ax0,
        [r for r in rows if r["sweep"] == "cz_error_full"],
        "Full 25,765 CZ budget",
        "#b63a4c",
        "o-",
        logx=True,
    )
    plot_curve(
        ax0,
        [r for r in rows if r["sweep"] == "cz_error_qft_only"],
        "QFT-only (105 CZ)",
        "#2f6690",
        "s--",
        logx=True,
    )
    ax0.set_title("CZ Error Threshold (ideal readout)")
    ax0.set_xlabel("Per-CZ total error + leakage (leftmost = 0)")
    ax0.set_ylabel("End-to-end direct factor probability (95% Wilson)")
    ax0.grid(alpha=0.25)
    ax0.legend(fontsize=8, loc="upper right")

    # Panel 2: Per-atom bright readout retention scan
    ax1 = axes[1]
    ax1.axhline(ideal_direct, color="#2d7d6f", ls="--", lw=1.2)
    ax1.axhline(rand_direct, color="#666666", ls=":", lw=1.2)
    plot_curve(
        ax1,
        [r for r in rows if r["sweep"] == "readout_bright_retention"],
        "10-qubit bright retention",
        "#d97724",
        "o-",
    )
    ax1.axvline(0.501, color="#b63a4c", ls=":", lw=1.0, label="70S-CE 201.98 uK (~0.50)")
    ax1.axvline(0.841, color="#2f6690", ls=":", lw=1.0, label="70S-Cold 5 uK (~0.84)")
    ax1.set_title("Readout Bright Retention (ideal gates)")
    ax1.set_xlabel("Per-atom bright-state retention")
    ax1.grid(alpha=0.25)
    ax1.legend(fontsize=8, loc="upper left")

    # Panel 3: Per-atom readout flip rate scan
    ax2 = axes[2]
    ax2.axhline(ideal_direct, color="#2d7d6f", ls="--", lw=1.2)
    ax2.axhline(rand_direct, color="#666666", ls=":", lw=1.2)
    plot_curve(
        ax2,
        [r for r in rows if r["sweep"] == "readout_flip"],
        "10-qubit bit flip",
        "#6a4c93",
        "^-",
    )
    ax2.axvline(0.0608, color="#b63a4c", ls=":", lw=1.0, label="70S-CE camera (~6.1%)")
    ax2.axvline(0.02, color="#2f6690", ls=":", lw=1.0, label="Parametric ref (2.0%)")
    ax2.set_title("Readout Bit-Flip Tolerance (ideal gates)")
    ax2.set_xlabel("Per-atom readout bit-flip rate")
    ax2.grid(alpha=0.25)
    ax2.legend(fontsize=8, loc="upper right")

    fig.suptitle(
        f"RSA5 Shor (N={scan_summary['modulus']}, a={scan_summary['base']}) Sensitivity Scan · "
        f"{scan_summary['shots']:,} shots/point · physical validation pending"
    )
    fig.savefig(out_png, dpi=150)
    plt.close(fig)
    return out_png
