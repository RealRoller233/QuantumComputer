"""D to A/B: one signed ARC table per transport, with no speculative continuation."""
import csv
import hashlib
import math

import numpy as np
from scipy.interpolate import PchipInterpolator

from ...io import write
from .d_candidate import snapshot_candidate


class CoverageError(ValueError):
    """The transport is valid but B has no applicable interaction model."""

    def __init__(self, missing):
        self.missing = missing
        super().__init__(f"ARC range unavailable for {len(missing)} retained draws: {missing[:3]}")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def snapshot(parent, options, target):
    """Freeze the gate inputs, optionally including an explicit short-range candidate."""
    required = {"candidate", "direct", "spectra"}
    if not required <= set(options) or set(options) - required - {"short_range"}:
        raise ValueError("thermal_70s needs candidate, direct and spectra inputs")
    snapshot_candidate(parent / options["candidate"], target / "candidate")
    direct = parent / options["direct"]
    (target / "70S_direct.csv").write_bytes(direct.read_bytes())
    spectra = parent / options["spectra"]
    for field in ("r", "energyLevels", "highlight"):
        name = f"arc_theta90_{field}.csv"
        (target / name).write_bytes((spectra / name).read_bytes())
    result = dict(candidate="thermal/candidate", direct="thermal/70S_direct.csv", spectra="thermal")
    if "short_range" in options:
        (target / "70S_short_positive_surrogate.csv").write_bytes(
            (parent / options["short_range"]).read_bytes())
        result["short_range"] = "thermal/70S_short_positive_surrogate.csv"
    return result


def models(directory, direct):
    if any(float(x["theta_deg"]) != 90 for x in direct):
        raise ValueError("requires planar ARC data")
    core = {float(x["R_um"]): float(x["V1_over_hbar_rad_s"]) for x in direct}
    if len(core) != len(direct) or not all(np.isfinite(v) and v > 0 for v in core.values()):
        raise ValueError("invalid signed ARC reference")
    radii, energies, weights = (np.loadtxt(directory / f"arc_theta90_{name}.csv", delimiter=",")
                                 for name in ("r", "energyLevels", "highlight"))
    if (energies.shape != weights.shape or energies.shape != (len(radii), 200)
            or not np.isfinite(energies).all() or not np.isfinite(weights).all()
            or np.any((weights < 0) | (weights > 1))):
        raise ValueError("invalid n200 spectrum")
    # Keep A's n400 point and original PCHIP endpoint slopes inside its interval.
    values = energies[np.arange(len(radii)), weights.argmax(axis=1)] * (2 * np.pi * 1e9)
    extra = dict(zip(radii, values, strict=True))
    if any(not math.isclose(extra[r], v, rel_tol=1e-7) for r, v in core.items() if r in extra):
        raise ValueError("direct and n200 interaction disagree")
    extended = dict(core)
    for side in (sorted((r for r in extra if r < min(core)), reverse=True),
                 sorted(r for r in extra if r > max(core))):
        for r in side:
            if extra[r] <= 0:
                break
            extended[r] = float(extra[r])

    def curve(table):
        r = sorted(table)
        return PchipInterpolator(np.log(r), np.log([table[x] for x in r]), extrapolate=False)

    short_path = directory / "70S_short_positive_surrogate.csv"
    short_curve = None
    short_bounds = None
    if short_path.exists():
        with short_path.open(encoding="utf-8-sig", newline="") as stream:
            short_rows = list(csv.DictReader(stream))
        short = {float(row["R_um"]): float(row["V_over_h_MHz"]) * (2 * np.pi * 1e6)
                 for row in short_rows}
        short_radii = sorted(short)
        short_values = [short[r] for r in short_radii]
        if (len(short) != len(short_rows) or len(short) < 2
                or not all(np.isfinite(v) and v > 0 for v in short_values)
                or any(b >= a for a, b in zip(short_values, short_values[1:]))):
            raise ValueError("invalid short-range positive surrogate")
        if not (math.isclose(short_radii[-1], min(core), abs_tol=1e-12)
                and math.isclose(short[short_radii[-1]], core[min(core)], rel_tol=1e-9)):
            raise ValueError("short-range surrogate must meet the direct ARC table")
        short_curve = curve(short)
        short_bounds = (short_radii[0], short_radii[-1])
    return core, extended, curve(core), curve(extended), short_curve, short_bounds


def interactions(directory, handoff, direct):
    core, extended, primary, outer, short_curve, short_bounds = models(directory, direct)
    missing, rows = [], []
    for draw in handoff["draws"]:
        a, b = draw["atoms"]
        delta = (np.array(b["xyz_m"]) - a["xyz_m"]) * 1e6
        r = float(np.linalg.norm(delta))
        row = dict(draw_id=draw["draw_id"], atom_0=a["atom_id"], atom_1=b["atom_id"],
                   both_initially_bound=int(a["initially_bound"] and b["initially_bound"]),
                   both_retained=int(a["retained"] and b["retained"]), R_um=r,
                   V1_over_hbar_rad_s="", source="")
        if row["both_retained"]:
            short = (short_curve is not None and short_bounds[0] <= r < short_bounds[1])
            if abs(delta[2]) > 1e-10 or (not short and not min(extended) <= r <= max(extended)):
                missing.append(dict(draw_id=draw["draw_id"], R_um=r))
            else:
                inside = min(core) <= r <= max(core)
                if short:
                    row.update(source="A_short_positive_surrogate",
                               V1_over_hbar_rad_s=float(np.exp(short_curve(np.log(r)))))
                else:
                    row.update(source="A_direct" if inside else "A_n200_extension",
                               V1_over_hbar_rad_s=float(np.exp((primary if inside else outer)(np.log(r)))))
        rows.append(row)
    if missing:
        raise CoverageError(missing)
    return rows


def propagate(root, handoff, reference, candidate, retained_ids):
    from ...rydberg_70s import read_rows, thermal_candidate, write_draws
    folder = root / "inputs/thermal"
    direct = read_rows(folder / "70S_direct.csv")
    rows = interactions(folder, handoff, direct)
    path = root / "L4/70S_by_draw.csv"
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    result = thermal_candidate(candidate["fit"], handoff, rows, direct, reference["rydberg"],
                               reference["geometry"], reference["arrival"])
    if result["draw_indices"].tolist() != retained_ids:
        raise ValueError("B reordered the surviving draws")
    write_draws(root/"L4/thermal_by_draw.csv", result["rows"])
    # B's CLI consumes a directory with these exact names. Keep the matching hashes.
    packet = root/"L4/b_packet"
    (packet/"inputs").mkdir(parents=True)
    for source, dest in [(root/"L3/bell_handoff.json", packet/"inputs/bell_handoff.json"),
                         (folder/"70S_direct.csv", packet/"70S_direct.csv"),
                         (path, packet/path.name)]:
        dest.write_bytes(source.read_bytes())
    result["summary"]["extended_draws"] = sum(row["source"] == "A_n200_extension" for row in rows)
    result["summary"]["short_range_surrogate_draws"] = sum(
        row["source"] == "A_short_positive_surrogate" for row in rows)
    result["channel"].update(interaction_table_sha256=digest(path),
                             direct_spectrum_sha256=digest(folder/"70S_direct.csv"))
    write(root / "L4/thermal_inputs.json",
          {p.name: digest(p) for p in [*sorted(folder.glob("*.csv")), path, root/"L3/bell_handoff.json"]})
    return result
