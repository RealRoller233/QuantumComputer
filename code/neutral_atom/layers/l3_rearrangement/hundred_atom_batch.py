"""Offline 100-target validation. Run as a module with --config and a fresh --out."""
import argparse
import csv
import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import binom

from .array_transport import grids, plan, simulate_moves
from .transport import interval, validate_config

OUTCOMES = ("insufficient_atoms", "lane_clearance_failed", "initially_unbound",
            "transport_loss", "all_retained")


def summarize(records, target):
    totals = {name: sum(r["status"] == name for r in records) for name in OUTCOMES}
    n = len(records)
    if sum(totals.values()) != n:
        raise ValueError("unknown terminal state")
    enough = n - totals["insufficient_atoms"]
    full = enough - totals["lane_clearance_failed"]
    bound = full - totals["initially_unbound"]
    kept = totals["all_retained"]
    sent = [r for r in records if r["retained"] is not None]
    if len(sent) != full:
        raise ValueError("missing transport result")
    def stats(key):
        if not sent:
            return None
        values = [r[key] for r in sent]
        return dict(mean=float(np.mean(values)), min=min(values), max=max(values))
    initially = sum(r["initial_bound"] for r in sent)
    remaining = sum(r["retained"] for r in sent)
    return dict(terminal_counts=totals, trials=n,
                any_loss_after_pickup_given_filled=interval(
                    sum(r["lost_after_pickup"] > 0 for r in sent), full),
                loaded_enough=interval(enough, n), filled_given_enough=interval(full, enough),
                initially_all_bound_given_filled=interval(bound, full),
                kept_all_given_initially_all_bound=interval(kept, bound),
                kept_all_given_filled=interval(kept, full), kept_all_overall=interval(kept, n),
                target_atom_counts=dict(planned=full*target, initially_unbound=full*target-initially,
                                        lost_after_pickup=initially-remaining, retained=remaining),
                retained_per_filled_layout=stats("retained"), distance_um=stats("distance_um"),
                serial_time_s=stats("serial_time_s"))


def run_scenario(config, scenario, dynamics, out, batch_size=64):
    reservoir, targets = grids(config, scenario)
    n, k = config["trials"], len(targets)
    p = scenario["probability"]
    if not 0 < p <= 1 or n < 1 or batch_size < 1:
        raise ValueError("invalid probability, trials or batch_size")
    out.mkdir()
    records = []
    occupancy = np.empty((n, len(reservoir)), dtype=bool)
    sources = np.full((n, k), -1, dtype=np.int32)
    initial = np.zeros((n, k), dtype=bool)
    kept = np.zeros_like(initial)
    completed = np.zeros(n, dtype=bool)
    examples = set()
    for offset in range(0, n, batch_size):
        routes, noise, indices = [], [], []
        for i in range(offset, min(n, offset+batch_size)):
            seed = [config["root_seed"], scenario["stream"], i]
            load_seed, heat_seed = np.random.SeedSequence(seed).spawn(2)
            occupancy[i] = np.random.default_rng(load_seed).random(len(reservoir)) < p
            status, ids, path = plan(config, reservoir, targets, occupancy[i])
            row = dict(trial=i, stream=scenario["stream"], loaded=int(occupancy[i].sum()),
                       status=status, filled=0, initial_bound=None, lost_after_pickup=None,
                       retained=None, distance_um=None, serial_time_s=None)
            records.append(row)
            if path is None:
                continue
            sources[i] = ids
            row.update(filled=k, distance_um=float(np.linalg.norm(np.diff(path, axis=1), axis=2).sum()),
                       serial_time_s=k*config["move_duration_s"] + dynamics["schedule"]["gate_hold_s"])
            routes.append(path)
            indices.append(i)
            noise.append(np.random.default_rng(heat_seed).normal(size=(k, 4)))
        if not routes:
            continue
        before, after = simulate_moves(np.concatenate(routes), config, dynamics, np.concatenate(noise))
        initial[indices] = before.reshape(-1, k)
        kept[indices] = after.reshape(-1, k)
        completed[indices] = True
        for i, path in zip(indices, routes):
            a, b = int(initial[i].sum()), int(kept[i].sum())
            status = "initially_unbound" if a < k else "transport_loss" if b < k else "all_retained"
            records[i].update(initial_bound=a, lost_after_pickup=a-b, retained=b, status=status)
            if status not in examples:
                examples.add(status)
                sample = dict(trial=i, status=status, source_indices=sources[i].tolist(),
                              routes_um=path.tolist(), initially_bound=initial[i].tolist(),
                              retained=kept[i].tolist())
                save(out / (status + ".json"), sample)
    with (out / "trials.csv").open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=records[0].keys())
        writer.writeheader()
        writer.writerows(records)
    np.savez_compressed(out/"layouts.npz", reservoir_um=reservoir, targets_um=targets,
                        occupied=occupancy, source_index=sources, transport_executed=completed,
                        initially_bound=initial, retained=kept)
    result = summarize(records, k)
    result.update(scenario=scenario, target_sites=k,
                  exact_capacity=float(binom.sf(k-1, len(reservoir), p)),
                  capacity_one_less=float(binom.sf(k-1, len(reservoir)-1, p)),
                  span_um=np.ptp(np.vstack((reservoir, targets)), axis=0).tolist())
    save(out / "summary.json", result)
    return result


def save(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--trials", type=int, help="override per-scenario layout count")
    parser.add_argument("--steps-per-period", type=int, help="override integration precision")
    parser.add_argument("--move-us", type=float, help="duration per complete path in microseconds")
    args = parser.parse_args()
    config = json.loads(args.config.read_text(encoding="utf-8"))
    dynamics = json.loads((args.config.parent/config["transport"]).read_text(encoding="utf-8"))
    if args.trials is not None:
        config["trials"] = args.trials
    if args.move_us is not None:
        config["move_duration_s"] = args.move_us * 1e-6
    if args.steps_per_period is not None:
        dynamics["precision"]["steps_per_period"] = args.steps_per_period
    validate_config(dynamics)
    scenarios = config["scenarios"]
    if (not scenarios or len({s["stream"] for s in scenarios}) != len(scenarios)
            or len({s["name"] for s in scenarios}) != len(scenarios)
            or not all(s["name"].isalnum() for s in scenarios)):
        raise ValueError("require unique streams and alphanumeric scenario names")
    args.out.mkdir(parents=True, exist_ok=False)
    import scipy
    report = dict(schema="d-array-screen-v1", config=config, transport_reference=dynamics,
                  effective_schedule=dict(move_duration_s=config["move_duration_s"],
                                          hold_s=dynamics["schedule"]["gate_hold_s"],
                                          steps_per_period=dynamics["precision"]["steps_per_period"],
                                          draws_per_layout=1),
                  versions=dict(python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__),
                  scope="Model only. One pickup draw per atom. No gate, camera or hardware validation.",
                  seed_rule="SeedSequence([root_seed, stream, trial]).spawn(2) -> layout, pickup",
                  scenarios=[])
    for scenario in scenarios:
        result = run_scenario(config, scenario, dynamics, args.out/scenario["name"])
        report["scenarios"].append(result)
        print(scenario["name"], result["terminal_counts"], flush=True)
    save(args.out/"report.json", report)


if __name__ == "__main__":
    main()
