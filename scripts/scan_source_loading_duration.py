"""Scan loading duration using the existing illustrative cold-source model."""
import argparse
import json
import math
from pathlib import Path

from neutral_atom.io import read
from neutral_atom.source import evaluate_source


def scan_durations(config_path, geometry_path, out_dir, durations, seed):
    out_dir = Path(out_dir)
    if not durations or any(not math.isfinite(value) or value <= 0 for value in durations):
        raise ValueError("durations must contain positive finite values")
    if out_dir.exists():
        raise FileExistsError(f"choose a fresh output directory: {out_dir}")
    out_dir.mkdir(parents=True)
    config = read(Path(config_path))
    geometry = read(Path(geometry_path))
    rows = []
    for duration in durations:
        trial_dir = out_dir / "runs" / f"duration-{duration:g}s"
        result = evaluate_source(
            trial_dir,
            config,
            geometry,
            [{"duration_s": float(duration)}],
            seed,
        )
        rows.append({
            "load_duration_s": float(duration),
            "applied_load_per_atom": result["applied_load_per_atom"],
            "model_mot_population": result["model_mot_population"],
            "accepted_by_mot": result["accepted_by_mot"],
            "trajectory_samples": result["samples"],
            "seed": int(seed),
        })

    best = max(rows, key=lambda row: row["applied_load_per_atom"])
    best_exponent = config["per_mot_atom_capture"] * best["model_mot_population"]
    target_exponent = -math.log1p(-2.0 * 0.49)
    report = {
        "schema": "neutral_atom/source-loading-duration-scan-v1",
        "validation": "uncalibrated_model_sensitivity",
        "objective": "maximize modeled single-site loading probability by varying load duration",
        "optimization_variable": "load_duration_s",
        "algorithm": "deterministic grid scan with common random numbers",
        "constraints": {
            "source_and_capture_parameters": "fixed to the supplied configuration",
            "duration_range_s": [min(durations), max(durations)],
            "loading_probability_formal_ceiling": 0.5,
        },
        "assumptions": [
            config["source"],
            "Source flux, capture coefficient, apertures, and MOT loss rate are uncalibrated model inputs.",
            "No experimental loading trials or confidence interval are represented by this deterministic model scan.",
        ],
        "best_grid_point": best,
        "sensitivity_for_49_percent": {
            "target_probability": 0.49,
            "required_multiplier_on_source_flux_times_capture_coefficient": (
                target_exponent / best_exponent if best_exponent > 0 else None
            ),
            "status": "model sensitivity at the best grid point" if best_exponent > 0 else "no capture",
        },
        "results": rows,
    }
    (out_dir / "report.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--geometry", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--durations", type=float, nargs="+", default=[0.12, 0.25, 0.5, 1, 2, 5, 10, 30])
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    report = scan_durations(args.config, args.geometry, args.out, args.durations, args.seed)
    best = report["best_grid_point"]
    print(f"best modeled loading probability {best['applied_load_per_atom']:.6f} at {best['load_duration_s']:g} s")
    print(f"report -> {args.out / 'report.json'}")


if __name__ == "__main__":
    main()
