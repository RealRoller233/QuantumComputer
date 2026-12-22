"""Read-only d=3 surface-code sensitivity scan from a saved run directory."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from neutral_atom.io import read, write
from neutral_atom.qec import compare_extended
from neutral_atom.qec_mapping import build_extended_noise


def load_run_artifacts(run_dir: Path):
    mapping = read(run_dir / "L4/mapping.json")
    for ref_base in (run_dir / "inputs/reference", run_dir / "inputs"):
        if (ref_base / "physics.json").is_file() and (ref_base / "machine.json").is_file():
            physics = read(ref_base / "physics.json")
            machine = read(ref_base / "machine.json")
            precision = read(ref_base / "precision.json")
            break
    else:
        raise FileNotFoundError(f"physics/machine/precision inputs not found under {run_dir / 'inputs'}")

    optics = None
    for candidate in (run_dir / "L4/raman_schedule.json", run_dir / "L1/optical_schedule.json"):
        if candidate.is_file():
            optics = read(candidate)
            break

    raman_npz = None
    npz_path = run_dir / "L4/raman_thermal.npz"
    if npz_path.is_file():
        with np.load(npz_path, allow_pickle=False) as z:
            raman_npz = {k: z[k].copy() for k in z.files}

    camera = None
    cam_path = run_dir / "L5/camera.json"
    if cam_path.is_file():
        camera = read(cam_path)
    else:
        report_path = run_dir / "report.json"
        if report_path.is_file():
            camera = read(report_path).get("camera")

    return dict(mapping=mapping, physics=physics, machine=machine, precision=precision,
                optics=optics, raman_npz=raman_npz, camera=camera)


def run_scan(run_dir: Path, out_dir: Path, scales, *, shots=None, seed=None, plot=True):
    run_dir = Path(run_dir)
    out_dir = Path(out_dir)
    if out_dir.exists():
        raise FileExistsError(f"choose a fresh output directory: {out_dir}")
    out_dir.mkdir(parents=True)

    artifacts = load_run_artifacts(run_dir)
    precision = dict(artifacts["precision"])
    if shots is not None:
        precision["shots"] = int(shots)
    if seed is not None:
        precision["seed"] = int(seed)

    variants = [
        ("cz_conditional", dict(use_optics=False, use_camera=False, loss_mode="none")),
        ("cz_plus_1q_readout", dict(use_optics=True, use_camera=True, loss_mode="none")),
        ("cz_plus_1q_readout_loss_bound", dict(use_optics=True, use_camera=True, loss_mode="depolarize_bound")),
    ]

    rows = []
    records = []
    for variant_name, spec in variants:
        for scale in scales:
            noise = build_extended_noise(
                artifacts["mapping"],
                optics=artifacts["optics"] if spec["use_optics"] else None,
                raman_npz=artifacts["raman_npz"] if spec["use_optics"] else None,
                camera=artifacts["camera"] if spec["use_camera"] else None,
                loss_mode=spec["loss_mode"],
                gate_scale=scale,
                single_qubit_scale=scale if spec["use_optics"] else 0.0,
                readout_scale=scale if spec["use_camera"] else 0.0,
            )
            comparison = compare_extended(None, artifacts["physics"], artifacts["machine"], precision, noise)
            records.append(dict(variant=variant_name, scale=float(scale), comparison=comparison))
            for basis in ("x", "z"):
                enc = comparison["bases"][basis]["encoded"]
                bare = comparison["bases"][basis]["bare"]
                rows.append(dict(
                    variant=variant_name,
                    model_status=comparison["model_status"],
                    scale=float(scale),
                    basis=basis,
                    cx_total_error=comparison["cx_total_error_probability"],
                    leakage_applied=comparison["leakage_probability_applied"],
                    single_q_y_error=comparison["single_qubit_y_error"],
                    readout_flip=comparison["readout_flip_probability"],
                    encoded_rate=enc["rate"],
                    encoded_wilson_low=enc["wilson95"][0],
                    encoded_wilson_high=enc["wilson95"][1],
                    bare_rate=bare["rate"],
                    bare_exact=comparison["bare_exact"],
                    shots=enc["shots"],
                    below_bare_exact=bool(enc["wilson95"][1] < comparison["bare_exact"]),
                ))

    csv_path = out_dir / "qec_threshold_scan.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    summary = dict(
        schema="neutral_atom/qec-threshold-scan-v1",
        validation="physical_validation_pending",
        source_run=run_dir.as_posix(),
        scales=[float(s) for s in scales],
        precision=precision,
        physics=artifacts["physics"],
        machine=artifacts["machine"],
        variants=[name for name, _ in variants],
        rows=rows,
        notes=[
            "Model-only d=3 rotated surface code sensitivity scan; physical validation pending.",
            "cz_conditional matches L4/mapping.json (no leakage, ideal 1Q and readout).",
            "cz_plus_1q_readout_loss_bound converts excluded per-gate leakage into a conservative 2Q depolarizing bound.",
        ],
    )
    write(out_dir / "qec_threshold_scan.json", summary)

    if plot:
        render_plot(out_dir / "qec_threshold_scan.png", rows, artifacts["physics"]["rounds"], precision["shots"])
    return summary


def render_plot(path: Path, rows, rounds, shots):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    styles = {
        "cz_conditional": ("CZ conditional (no leakage)", "#2f6690", "o-"),
        "cz_plus_1q_readout": ("+ Raman 1Q & camera flip", "#d97724", "s--"),
        "cz_plus_1q_readout_loss_bound": ("+ leakage depol. bound", "#b63a4c", "^:"),
    }
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6), sharey=True, layout="constrained")
    for ax, basis in zip(axes, ("x", "z"), strict=True):
        sub = [r for r in rows if r["basis"] == basis]
        bare_exact = sub[0]["bare_exact"]
        ax.axhline(bare_exact, color="#555555", linestyle="-.", lw=1.4, label=f"Bare exact ({bare_exact:.4f})")
        for variant, (label, color, fmt) in styles.items():
            pts = [r for r in sub if r["variant"] == variant]
            xs = np.array([r["scale"] for r in pts])
            ys = np.array([r["encoded_rate"] for r in pts])
            lo = np.maximum(0.0, ys - np.array([r["encoded_wilson_low"] for r in pts]))
            hi = np.maximum(0.0, np.array([r["encoded_wilson_high"] for r in pts]) - ys)
            ax.errorbar(xs, ys, yerr=[lo, hi], fmt=fmt, color=color, capsize=3, label=label)
        ax.set_title(f"{basis.upper()} memory (d=3, {rounds} rounds)")
        ax.set_xlabel("Physical error scale factor (1.0 = source run)")
        ax.grid(alpha=0.25)
    axes[0].set_ylabel("Logical error probability (95% Wilson CI)")
    axes[1].legend(fontsize=8.5, loc="upper left")
    fig.suptitle(f"d=3 Surface-Code Sensitivity Scan · {shots:,} shots/point · physical validation pending")
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, required=True, help="Completed run directory with L4/mapping.json")
    parser.add_argument("--out", type=Path, required=True, help="Fresh output directory")
    parser.add_argument("--scales", default="0.0,0.05,0.1,0.2,0.5,1.0",
                        help="Comma-separated non-negative error scale factors")
    parser.add_argument("--shots", type=int, default=None)
    parser.add_argument("--seed", type=int, default=None)
    parser.add_argument("--no-plot", action="store_true")
    args = parser.parse_args()
    scales = [float(x.strip()) for x in args.scales.split(",") if x.strip()]
    summary = run_scan(args.run, args.out, scales, shots=args.shots, seed=args.seed, plot=not args.no_plot)
    print(f"completed scan ({len(summary['rows'])} rows) -> {args.out}")


if __name__ == "__main__":
    main()
