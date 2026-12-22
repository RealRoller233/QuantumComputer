"""Size Bernoulli-loaded tweezer reservoirs for a 100-atom resource target."""
import argparse
import json
from pathlib import Path

import numpy as np

from neutral_atom.layers.l2_preparation.statistics import resource_probability, wilson_interval


def minimum_site_count(probability, target_atoms, required_probability):
    if not 0 < probability <= 1:
        raise ValueError("loading probability must be in (0, 1]")
    if target_atoms < 1:
        raise ValueError("target_atoms must be positive")
    if not 0 < required_probability < 1:
        raise ValueError("required_probability must be in (0, 1)")

    site_count = target_atoms
    while resource_probability(site_count, probability, target_atoms) < required_probability:
        site_count += 1
    return site_count


def run_scan(probabilities, target_atoms, required_probability, trials, seed):
    if trials <= 0:
        raise ValueError("trials must be positive")

    rows = []
    for index, probability in enumerate(probabilities):
        site_count = minimum_site_count(probability, target_atoms, required_probability)
        rng = np.random.default_rng(np.random.SeedSequence([seed, index]))
        loaded_counts = rng.binomial(site_count, probability, size=trials)
        successes = int(np.count_nonzero(loaded_counts >= target_atoms))
        low, high = wilson_interval(successes, trials)
        rows.append({
            "loading_probability_assumption": probability,
            "reservoir_sites": site_count,
            "target_atoms": target_atoms,
            "expected_loaded_atoms": site_count * probability,
            "required_resource_probability": required_probability,
            "exact_binomial_resource_probability": resource_probability(
                site_count, probability, target_atoms),
            "monte_carlo_trials": trials,
            "monte_carlo_successes": successes,
            "monte_carlo_resource_rate": successes / trials,
            "monte_carlo_wilson95": [low, high],
            "seed": int(np.random.SeedSequence([seed, index]).generate_state(1)[0]),
        })

    return {
        "schema": "neutral_atom/100-atom-loading-capacity-v1",
        "validation": "model_only_resource_screen",
        "assumptions": {
            "occupancy_model": "independent Bernoulli per site",
            "transport_loss": "not modeled",
            "geometry_and_rearrangement": "not modeled",
            "optical_power_fov_and_aod_scan": "not modeled",
            "gate_and_readout": "not modeled",
        },
        "results": rows,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--target-atoms", type=int, default=100)
    parser.add_argument("--probabilities", type=float, nargs="+", default=[0.5, 0.06728])
    parser.add_argument("--required-probability", type=float, default=0.99)
    parser.add_argument("--trials", type=int, default=20000)
    parser.add_argument("--seed", type=int, default=20261215)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    report = run_scan(args.probabilities, args.target_atoms, args.required_probability,
                      args.trials, args.seed)
    args.out.mkdir(parents=True, exist_ok=False)
    destination = args.out / "report.json"
    destination.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    for row in report["results"]:
        print(row["loading_probability_assumption"], row["reservoir_sites"],
              row["monte_carlo_successes"], "/", row["monte_carlo_trials"], destination)


if __name__ == "__main__":
    main()
