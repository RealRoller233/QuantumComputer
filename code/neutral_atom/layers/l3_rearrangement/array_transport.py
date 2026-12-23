"""PR22: two separated rectangular grids, serial transfers through empty lanes.

Coordinates in micrometres for planning, SI for dynamics. This is a D-only
screening model, not the two-atom Bell handoff or a hardware feasibility test.
"""
import numpy as np

from .transport import KB, energy_above_bottom, validate_config


def grids(config, scenario):
    """Row-major reservoir, front row first; target order farthest row first."""
    rows, cols = config["target_rows"], config["target_cols"]
    sites, width = scenario["sites"], scenario["cols"]
    if any(type(n) is not int or n < 1 for n in (rows, cols, sites, width)):
        raise ValueError("positive integer array dimensions required")
    a, b, gap, margin = (config[key] for key in
                         ("reservoir_pitch_um", "target_pitch_um", "gap_um", "clearance_um"))
    if not all(np.isfinite(v) and v > 0 for v in (a, b, gap, margin)):
        raise ValueError("invalid array spacing or clearance")
    r = np.arange(sites)
    reservoir = np.column_stack((((r % width) - (width - 1) / 2) * a,
                                 -gap - (r // width) * a))
    t = np.arange(rows * cols)
    targets = np.column_stack((((t % cols) - (cols - 1) / 2) * b,
                               (rows - 1 - t // cols) * b))
    return reservoir, targets


def plan(config, reservoir, targets, occupied):
    """Keep extra atoms at home. Each route has four axis-aligned legs.

    Top row of storage borders the gap. Enter the nearest column aisle,
    travel up to the middle of the gap, then enter the target column from
    below. Farthest rows are filled first. During a move only one trap moves.
    """
    source_ids = np.flatnonzero(occupied)
    if len(source_ids) < len(targets):
        return "insufficient_atoms", None, None
    pitch = config["reservoir_pitch_um"]
    # Conservative clearance certificate for this grid construction, including
    # all stationary reservoirs and already placed targets. No route search.
    if min(pitch / 2, config["gap_um"] / 2, config["target_pitch_um"]) < config["clearance_um"]:
        return "lane_clearance_failed", None, None
    nearest = source_ids[:len(targets)]
    order = np.argsort(reservoir[nearest, 0], kind="stable")
    # Each column receives rows atoms; serialize in target row-major order.
    ids = nearest[order].reshape(config["target_cols"], config["target_rows"]).T.ravel()
    source = reservoir[ids]
    aisle = source.copy()
    aisle[:, 0] += np.where(targets[:, 0] >= source[:, 0], 1., -1.) * pitch / 2
    top = aisle.copy()
    top[:, 1] = -config["gap_um"] / 2
    base = top.copy()
    base[:, 0] = targets[:, 0]
    route = np.stack((source, aisle, top, base, targets), axis=1)
    return "planned", ids, route


def simulate_moves(routes_um, config, dynamics, thermal):
    """One independent thermal draw per selected atom at pickup.

    Independent traps: integrate each moving interval in parallel in the
    computation only. Static post-arrival holds conserve binding energy.
    No simulation of pre-pickup phase evolution, lifetime or recapture.
    """
    validate_config(dynamics)
    p = dynamics["physical_parameters"]
    duration = config["move_duration_s"]
    if not np.isfinite(duration) or duration <= 0:
        raise ValueError("move_duration_s must be positive")
    mass, waist = p["mass_kg"], p["waist_m"]
    depth = KB * p["trap_depth_k"]
    omega = np.sqrt(4 * depth / (mass * waist**2))
    sigma = np.sqrt(KB * p["temperature_k"] / mass)
    path = np.asarray(routes_um, dtype=float) * 1e-6
    if (path.ndim != 3 or path.shape[1:] != (5, 2) or thermal.shape != (len(path), 4)
            or not np.isfinite(path).all() or not np.isfinite(thermal).all()):
        raise ValueError("expected finite paths (n,5,2) and thermal draws (n,4)")
    pos = path[:, 0] + thermal[:, :2] * (sigma / omega)
    vel = thermal[:, 2:] * sigma
    initial = energy_above_bottom(pos, vel, path[:, 0], p) < depth
    # Same segment clock as transport.evaluate_transport without reference_distance_m.
    delta = np.diff(path, axis=1)
    weights = np.sqrt(np.linalg.norm(delta, axis=2))
    if np.any(weights.sum(axis=1) == 0):
        raise ValueError("empty route")
    periods = duration * weights / weights.sum(axis=1, keepdims=True)
    prec = dynamics["precision"]
    counts = np.ceil(periods * (omega / (2*np.pi)) * prec["steps_per_period"]).astype(int)
    if np.any(counts.sum(axis=1) > prec["max_steps"]):
        raise ValueError("single transfer exceeds step budget")

    # Velocity Verlet. Use separate x and y buffers for the batched Gaussian force.
    x, y = pos.T.copy()
    vx, vy = vel.T.copy()
    k, scale = -omega**2, -2 / waist**2
    dx, dy = (pos - path[:, 0]).T
    force = k * np.exp(scale * (dx*dx + dy*dy))
    ax, ay = force*dx, force*dy
    for leg in range(4):
        n = counts[:, leg]
        dt = periods[:, leg] / np.maximum(n, 1)
        x0, y0 = path[:, leg].T.copy()
        sx, sy = delta[:, leg].T.copy()
        for step in range(1, int(n.max()) + 1):
            h = np.where(n >= step, dt, 0.)
            u = np.minimum(step / np.maximum(n, 1), 1.)
            blend = u**3 * (10 + u * (-15 + 6*u))
            vx += 0.5*h*ax
            vy += 0.5*h*ay
            x += h*vx
            y += h*vy
            dx = x - (x0 + blend*sx)
            dy = y - (y0 + blend*sy)
            force = k * np.exp(scale * (dx*dx + dy*dy))
            ax, ay = force*dx, force*dy
            vx += 0.5*h*ax
            vy += 0.5*h*ay
    end_energy = energy_above_bottom(np.column_stack((x,y)), np.column_stack((vx,vy)), path[:, -1], p)
    if not np.isfinite(end_energy).all():
        raise FloatingPointError("nonfinite final energy")
    return initial, initial & (end_energy < depth)
