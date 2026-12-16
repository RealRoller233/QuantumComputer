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
    """Freeze the signed direct points and the additional positive n200 knots."""
    if set(options) != {"candidate", "direct", "spectra"}:
        raise ValueError("thermal_70s needs candidate, direct and spectra inputs")
    snapshot_candidate(parent / options["candidate"], target / "candidate")
    direct = parent / options["direct"]
    (target / "70S_direct.csv").write_bytes(direct.read_bytes())
    spectra = parent / options["spectra"]
    for field in ("r", "energyLevels", "highlight"):
        name = f"arc_theta90_{field}.csv"
        (target / name).write_bytes((spectra / name).read_bytes())
    return dict(candidate="thermal/candidate", direct="thermal/70S_direct.csv", spectra="thermal")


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

    return core, extended, curve(core), curve(extended)


def interactions(directory, handoff, direct):
    core, extended, primary, outer = models(directory, direct)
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
            if abs(delta[2]) > 1e-10 or not min(extended) <= r <= max(extended):
                missing.append(dict(draw_id=draw["draw_id"], R_um=r))
            else:
                inside = min(core) <= r <= max(core)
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
    result["channel"].update(interaction_table_sha256=digest(path),
                             direct_spectrum_sha256=digest(folder/"70S_direct.csv"))
    write(root / "L4/thermal_inputs.json",
          {p.name: digest(p) for p in [*sorted(folder.glob("*.csv")), path, root/"L3/bell_handoff.json"]})
    return result
