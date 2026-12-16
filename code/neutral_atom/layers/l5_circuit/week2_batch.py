"""Replay a single A loading point through the same validated D/B/E executor."""
import argparse
import csv
import hashlib
import io
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from ...io import read, write
from ...runner import execute
from ..l3_rearrangement.a_adapter import FIELDS
from ..l3_rearrangement.json_interface import create_input_json
from .d_thermal import CoverageError


def recover_trial(directory, row):
    """Recover the unpublished per-trial CSV only if it matches A's published digest."""
    data = create_input_json(directory)
    trial = row["trial_id"]
    p, seed = float(row["p_load"]), int(row["seed"])
    sites = data["occupancy"]
    mask = np.random.default_rng(seed).random(len(sites)) < p
    if int(row["n_sites"]) != len(sites) or int(mask.sum()) != int(row["n_atoms"]):
        raise ValueError("occupancy count mismatch")
    stream = io.StringIO()
    writer = csv.DictWriter(stream, fieldnames=FIELDS, lineterminator="\n")
    writer.writeheader()
    n = 0
    for site, loaded in zip(sites, mask, strict=True):
        site.update(occupied=int(loaded), atom_id=f"{trial}_A{n:04d}" if loaded else "")
        writer.writerow(site)
        n += int(loaded)
    digest = hashlib.sha256(stream.getvalue().encode()).hexdigest()
    if digest != row["occupancy_sha256"]:
        raise ValueError(f"occupancy SHA256 mismatch for {trial}")
    loading = data["preparation"]["loading"]
    sufficient = n >= loading["target_needed_atoms"]
    if int(row["target_needed_atoms"]) != loading["target_needed_atoms"] or str(sufficient) != row["resource_sufficient"]:
        raise ValueError("target resource mismatch")
    loading.update(n_atoms=n, n_available_atoms=n, occupancy_fraction=n / len(sites),
                   resource_sufficient=sufficient, trial_id=trial, seed=seed, p_load=p)
    data["upstream_report"] = dict(status="replayed_from_A_trial_index", trial_id=trial,
                                   validation="physical_validation_pending")
    data["provenance"] = dict(template=data["provenance"], trial=row, verified_sha256=digest)
    data["producer"] = "D replay of A loading index with shared machine and preparation template"
    return data


def single(args):
    config, row, destination, samples, shots = args
    options = read(config)["d_bell"]
    occupancy = recover_trial(config.parent / options["occupancy"], row)
    reference = (config.parent / options["reference"]).resolve()
    bundle = {k: str(reference.parent / v) for k, v in read(reference).items()}
    transport = read(config.parent / options["transport"])
    seeds = np.random.SeedSequence([int(row["seed"]), 20261218]).generate_state(2)
    transport["independent_validation"].update(samples=samples, seed=int(seeds[0]))
    with tempfile.TemporaryDirectory(dir=destination.parent) as tmp:
        path = Path(tmp)
        write(path / "occupancy.json", occupancy)
        write(path / "transport.json", transport)
        write(path / "precision.json", dict(shots=shots, seed=int(seeds[1])))
        write(path / "reference.json", dict(bundle, precision="precision.json"))
        if "thermal_70s" in options:
            options["thermal_70s"] = {k: str((config.parent/v).resolve())
                                       for k, v in options["thermal_70s"].items()}
        for key in ("devices", "nominal_70s", "ce_experiment"):
            if key in options:
                options[key] = str((config.parent / options[key]).resolve())
        write(path / "config.json", dict(d_bell=dict(options, occupancy="occupancy.json",
              reference="reference.json", transport="transport.json", loading_mode="preloaded")))
        report = execute(path / "config.json", destination, validate=True)
    result = dict(trial_id=row["trial_id"], status=report["status"], gate_mode=report["gate_mode"], n_atoms=int(row["n_atoms"]),
                  occupancy_sha256=row["occupancy_sha256"], geometry_success=report["geometry_success"],
                  resource_sufficient=report["resource_sufficient"], failure_reason=report["failure_reason"],
                  temperature_k=report["transport_parameters"]["temperature_k"])
    for name in ("bell", "grover"):
        stats = report[name]
        result[name] = dict(successes=stats["given_layout_success"]["successes"],
                            valid=sum(stats["observed_z"].values()), attempts=stats["attempts"],
                            terminals=stats["terminal_counts"])
    return result


def compact(args):
    """Keep all layout denominators, without retaining thousands of run directories."""
    config, row, destination, samples, shots = args
    options = read(config)["d_bell"]
    if row["resource_sufficient"] == "False":
        occupancy = recover_trial(config.parent/options["occupancy"], row)
        loading = occupancy["preparation"]["loading"]
        stats = dict(attempts=shots, valid=0, successes=0, terminals={"insufficient_atoms": shots})
        return dict(trial_id=row["trial_id"], status="insufficient_atoms", failure_reason="insufficient_atoms",
                    resource_sufficient=False, geometry_success=False, n_atoms=loading["n_atoms"],
                    occupancy_sha256=row["occupancy_sha256"], bell=stats, grover=stats)
    with tempfile.TemporaryDirectory(dir=destination.parent) as tmp:
        return single((config, row, Path(tmp)/"run", samples, shots))


def checked_job(job):
    args, summary_only = job
    try:
        return (compact if summary_only else single)(args)
    except CoverageError as exc:
        # No fabricated channels. Bound the entire unresolved layout conservatively.
        row = args[1]
        return dict(trial_id=row["trial_id"], status="unresolved_arc", missing=exc.missing,
                    resource_sufficient=True, geometry_success=True, n_atoms=int(row["n_atoms"]),
                    occupancy_sha256=row["occupancy_sha256"], attempts=args[-1])


def aggregate(rows, name):
    unresolved = sum(r["attempts"] for r in rows if r.get("status") == "unresolved_arc")
    if unresolved:
        known = [r[name] for r in rows if r.get("status") != "unresolved_arc"]
        total = unresolved + sum(r["attempts"] for r in known)
        successes = sum(r["successes"] for r in known)
        return dict(full_success=None, conditional_success=None, total=total, unresolved_attempts=unresolved,
                    full_success_bounds=[successes/total, (successes+unresolved)/total],
                    known_terminals={k: sum(r["terminals"].get(k, 0) for r in known)
                                     for k in sorted({k for r in known for k in r["terminals"]})})
    # A layout, not a shot reusing that layout, is the independent sampling unit.
    counts = np.array([[r[name][k] for k in ("successes", "valid", "attempts")] for r in rows])
    rng = np.random.default_rng(20261218)
    bootstrap = counts[rng.integers(len(rows), size=(2000, len(rows)))].sum(axis=1)
    totals = counts.sum(axis=0)
    def estimate(column):
        if not totals[column]:
            return None
        subset = bootstrap[bootstrap[:, column] > 0]
        return dict(successes=int(totals[0]), total=int(totals[column]), rate=float(totals[0]/totals[column]),
                    layout_bootstrap95=np.quantile(subset[:, 0]/subset[:, column], [.025, .975]).tolist()
                    if len(rows) > 1 and len(subset) else None)
    return dict(full_success=estimate(2), conditional_success=estimate(1),
                terminals={k: sum(r[name]["terminals"].get(k, 0) for r in rows)
                           for k in sorted({k for r in rows for k in r[name]["terminals"]})})


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", type=Path, default=Path("configs/week2/d_a5.json"))
    parser.add_argument("--index", type=Path, default=Path("examples/contracts/a_week2_p04_first64.csv"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--samples", type=int, default=64)
    parser.add_argument("--shots", type=int, default=512)
    parser.add_argument("--summary-only", action="store_true", help="keep layout summaries only")
    args = parser.parse_args()
    if min(args.workers, args.samples, args.shots) < 1:
        parser.error("workers, samples and shots must be positive")
    with args.index.open(encoding="utf-8-sig", newline="") as stream:
        trials = list(csv.DictReader(stream))
    if (len({r["p_load"] for r in trials}) != 1 or len({r["trial_id"] for r in trials}) != len(trials)
            or len({r["seed"] for r in trials}) != len(trials)):
        raise ValueError("use unique trials and seeds at one loading point")
    args.out.mkdir(parents=True, exist_ok=False)
    jobs = [(args.config, row, args.out / f"layout-{i:04d}", args.samples, args.shots)
            for i, row in enumerate(trials)]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        rows = list(pool.map(checked_job, ((job, args.summary_only) for job in jobs)))
    write(args.out / "layouts.json", rows)
    options = read(args.config)["d_bell"]
    gate_mode = "70S_thermal" if "thermal_70s" in options else "70S_nominal_control" if "nominal_70s" in options else "53S_thermal"
    result = dict(validation="physical_validation_pending", scope="A loading index subset", gate_mode=gate_mode,
                  temperature_override_uK=options.get("temperature_override_uK"), ce_experiment="ce_experiment" in options,
                  resource_sufficient=sum(r["resource_sufficient"] for r in rows),
                  unresolved_layouts=sum(r["status"] == "unresolved_arc" for r in rows),
                  p_load=float(trials[0]["p_load"]), layouts=len(rows), shots_per_layout=args.shots,
                  thermal_samples_per_layout=args.samples, geometry_successes=sum(r["geometry_success"] for r in rows),
                  bell=aggregate(rows, "bell"), grover=aggregate(rows, "grover"),
                  uncertainty="2000 layout bootstrap replicates (seed 20261218) if complete, otherwise worst-case layout bounds")
    write(args.out / "report.json", result)
    print(result)


if __name__ == "__main__":
    main()
