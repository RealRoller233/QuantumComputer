"""只读 Bell 报告出图，展示同样的 Z 概率为何不足以区分 Bell 与经典混合。"""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def plot_bell_report(report_path, output_path):
    report = json.loads(Path(report_path).read_text(encoding="utf-8"))
    bell = report["diagnostics"]
    mixture = report["classical_mixture_reference"]["diagnostics"]
    fig, axes = plt.subplots(2, 2, figsize=(11, 8), layout="constrained")
    positions = np.arange(4)
    for axis, basis in zip(axes[0], ["z", "x"]):
        axis.bar(positions - 0.18, bell[f"probabilities_{basis}"], width=0.36, color="#1876b8", label="Ideal Bell")
        axis.bar(positions + 0.18, mixture[f"probabilities_{basis}"], width=0.36, color="#d68b17", label="Classical mixture")
        labels = report["basis_order"] if basis == "z" else ["++", "+-", "-+", "--"]
        axis.set_xticks(positions, labels)
        axis.set(ylim=(0, 0.6), ylabel="Exact probability",
                 title=f"{basis.upper()} basis: " + ("same probabilities" if basis == "z" else "coherence separates the states"))
        axis.legend(fontsize=9)
        axis.grid(axis="y", alpha=0.2)
    matrices = [report["density_matrix"], report["classical_mixture_reference"]["density_matrix"]]
    for axis, matrix, title in zip(axes[1], matrices, ["Ideal Bell: Re(rho)", "Classical mixture: Re(rho)"]):
        values = np.asarray(matrix["real"])
        heatmap = axis.imshow(values, vmin=-0.5, vmax=0.5, cmap="RdBu_r")
        axis.set_xticks(positions, report["basis_order"])
        axis.set_yticks(positions, report["basis_order"])
        axis.set(title=title, xlabel="Column basis state", ylabel="Row basis state")
        for row in range(4):
            for column in range(4):
                value = values[row, column]
                axis.text(column, row, f"{value:.1f}", ha="center", va="center",
                          color="white" if abs(value) > 0.3 else "black")
        fig.colorbar(heatmap, ax=axis, shrink=0.8)
    fig.suptitle("Ideal Bell verification | H(q0), H(q1), CZ, H(q1)\n"
                 f"Bell: F={bell['phi_plus_fidelity']:.3f}, XX={bell['xx']:.3f}   |   "
                 f"Mixture: F={mixture['phi_plus_fidelity']:.3f}, XX={mixture['xx']:.3f}\n"
                 "Ideal reference only; physical gates, loss and readout validation pending", fontsize=12)
    fig.savefig(output_path, dpi=160)
    plt.close(fig)
