"""Representative cold-center transport in a moving transverse Gaussian well."""
import numpy as np
from scipy.constants import Boltzmann, atomic_mass
from scipy.integrate import solve_ivp

from .aod import compile_aod
from .fields import ray
from .io import table, write

RB87_MASS_KG = 86.909180531 * atomic_mass


def trajectory(length, duration, hold, waist, depth_k, samples=241, rtol=1e-9, extra_times=()):
    """Integrate laboratory motion for a minimum-jerk trap-center command."""
    depth = Boltzmann*depth_k
    omega = np.sqrt(4*depth/(RB87_MASS_KG*waist**2))

    def center(time):
        u = np.clip(time/duration,0.,1.)
        return length*u**3*(10+u*(-15+6*u))

    def rhs(time, state):
        offset = state[0]-center(time)
        return state[1], -omega**2*offset*np.exp(-2*(offset/waist)**2)

    t = np.linspace(0,duration+hold,samples)
    if extra_times:
        t = np.unique(np.r_[t, np.clip(extra_times, 0, t[-1])])
    solver = solve_ivp(rhs,(0,t[-1]),[0.,0.],t_eval=t,method="DOP853",
                       rtol=rtol,atol=[waist*rtol,waist*omega*rtol])
    if not solver.success:
        raise RuntimeError(solver.message)
    x,v = solver.y
    offset = x-center(t)
    # Energy above the trap bottom is meaningful at the stationary endpoint.
    energy_k = (RB87_MASS_KG*v**2/2-depth*np.expm1(-2*(offset/waist)**2))/Boltzmann
    return dict(t=t, center=center(t), position=x, velocity=v, offset=offset,
                final_energy_k=float(energy_k[-1]), omega_rad_s=float(omega))


def evaluate_transport(root, data, schedule, pulse_samples=None):
    config = data["transport"]
    beam = next((b for b in data["geometry"]["beams"] if b["id"] == config["beam_id"]),None)
    if beam is None:
        raise ValueError("transport beam_id missing from geometry")
    _, direction = ray(beam)
    move = schedule[1]
    cz = next(e for e in schedule if e["kind"]=="cz")
    hold = max(0., cz["start_s"]-move["start_s"]-move["duration_s"])
    initial = {atom["atom_id"]:np.asarray(atom["xyz_m"]) for atom in data["preparation"]["atoms"]}
    aod = None
    targets = data["arrival"]["atoms"]
    commanded = {a["atom_id"]:np.asarray(a["xyz_m"]) for a in targets}
    if "aod" in config:
        commanded,aod = compile_aod(root,config["aod"],data["geometry"],beam,direction,move,initial,targets)
    bindings = data.get("optics", {}).get("traps", {})
    beams = {b["id"]: b for b in data["geometry"]["beams"]}
    if bindings and set(bindings) != set(commanded):
        raise ValueError("trap bindings must match arrival atoms")
    if bindings and (sorted(bindings.values()) != sorted(["static_slm", config["beam_id"]])
                     or set(bindings.values()) - beams.keys()):
        raise ValueError("expected one static and one moving tweezer")
    sample_times = [move["duration_s"]] + [e["start_s"]-move["start_s"] for e in schedule
                                          if e["kind"]=="h" and e["start_s"] < cz["start_s"]]
    event_positions = {}
    final = []
    summaries = {}
    rows = []
    thermal_rows = []
    thermal_states = {}
    for index, atom in enumerate(data["arrival"]["atoms"]):
        atom_id = atom["atom_id"]
        target = commanded[atom_id]
        beam = beams[bindings.get(atom_id, config["beam_id"])]
        depth_k = config["depth_k"]
        if "trap_models" in data:
            depth_k = data["trap_models"][beam["id"]]["depth_k"]
        elif "depth_reference" in config:
            reference = config["depth_reference"]
            depth_k *= beam["power_w"]/reference["power_w"]*(reference["waist_m"]/beam["waist_m"])**2
        if bindings:
            moving = beam["id"] == config["beam_id"]
            if not moving:
                if np.linalg.norm(target-initial[atom_id]) > 1e-12:
                    raise ValueError("static trap cannot move an atom")
                vertices, static_axis = ray(beam)
                focus = vertices[-1] + static_axis*beam["waist_distance_m"]
                if np.linalg.norm(focus-target) > 1e-10:
                    raise ValueError("static trap must be centered at initial site")
            else:
                moving_depth = depth_k
        delta = target-initial[atom_id]
        if abs(delta @ direction) > 1e-12:
            raise ValueError("transport reference requires motion transverse to the moving beam")
        length = np.linalg.norm(delta)
        if length:
            axis = delta/length
        else:
            base = np.eye(3)[np.argmin(abs(direction))]
            axis = base-(base @ direction)*direction
            axis /= np.linalg.norm(axis)
        result = trajectory(length,move["duration_s"],hold,beam["waist_m"],depth_k,
                            extra_times=sample_times if bindings else ())
        if bindings:
            for e in schedule:
                if e["kind"] == "h":
                    distance = np.interp(e["start_s"]-move["start_s"],result["t"],result["position"])
                    event_positions.setdefault(e["event_id"], {})[atom_id] = (
                        initial[atom_id]+axis*distance).tolist()
        energy = result["final_energy_k"]
        summaries[atom_id] = dict(path_length_m=float(length), energy_above_bottom_k=energy,
                                  waist_m=beam["waist_m"], depth_k=depth_k,
                                  trap_frequency_hz=result["omega_rad_s"]/(2*np.pi),
                                  peak_lag_m=float(np.max(abs(result["offset"]))),
                                  gate_offset_m=float(result["offset"][-1]),
                                  gate_speed_m_s=float(result["velocity"][-1]))
        if bindings:
            summaries[atom_id]["beam_id"] = beam["id"]
        if "thermal" in config:
            thermal = config["thermal"]
            snapshots = {e["event_id"]: e["start_s"]-move["start_s"]-move["duration_s"]
                         for e in schedule if e["kind"] == "h" and pulse_samples is not None}
            bound, offsets, velocities, energies = thermal_ensemble(
                length,move["duration_s"],hold,beam["waist_m"],depth_k,
                thermal["temperature_k"],thermal["samples"],data["precision"]["seed"]+index,
                hold_snapshots=snapshots)
            for event_id, distance in snapshots.items():
                pulse_samples.setdefault(event_id, {})[atom_id] = initial[atom_id]+distance[:,None]*axis
            retained = bound & (energies < depth_k)
            summaries[atom_id]["thermal_reference"] = dict(
                temperature_k=thermal["temperature_k"], samples=len(bound),
                initially_bound=int(bound.sum()), retained=int(retained.sum()),
                offset_rms_m=float(np.sqrt(np.mean(offsets[retained]**2))) if retained.any() else None,
                velocity_rms_m_s=float(np.sqrt(np.mean(velocities[retained]**2))) if retained.any() else None)
            thermal_states[atom_id] = (target + offsets[:,None]*axis,
                                        velocities[:,None]*axis,retained,bound)
            for draw, (b,o,v,e,r) in enumerate(zip(bound,offsets,velocities,energies,retained)):
                thermal_rows.append(dict(atom_id=atom_id,draw=draw,initially_bound=bool(b),
                                         gate_offset_m=o,gate_velocity_m_s=v,energy_k=e,retained=bool(r)))
        if energy >= depth_k:
            raise ValueError(f"{atom_id}: representative trajectory above trap depth at gate time")
        final.append(dict(atom,xyz_m=(target+axis*result["offset"][-1]).tolist(),
                          velocity_m_s=(axis*result["velocity"][-1]).tolist()))
        for t,center,x,v,offset in zip(*(result[key] for key in ("t","center","position","velocity","offset"))):
            rows.append(dict(atom_id=atom_id,t_s=move["start_s"]+t,
                             center_along_path_m=center,atom_along_path_m=x,
                             velocity_along_path_m_s=v,offset_along_path_m=offset))
    summary = dict(event_ref=move["event_id"], gate_event_ref=cz["event_id"], source=config["source"],
                   atoms=summaries, gate_time_s=cz["start_s"], travel_duration_s=move["duration_s"])
    if aod is not None:
        summary["aod"] = aod
    if "depth_reference" in config:
        summary["effective_trap_depth_k"] = moving_depth if bindings else depth_k
    if bindings:
        summary["pulse_positions_m"] = event_positions
    write(root/"L3"/"transport.json",summary)
    table(root/"L3"/"trajectory.csv",list(rows[0]),rows)
    if thermal_rows:
        table(root/"L3"/"thermal_samples.csv",list(thermal_rows[0]),thermal_rows)
    return dict(data["arrival"], atoms=final, source="computed cold-center transport at CZ start"), summary, thermal_states


def thermal_ensemble(length, duration, hold, waist, depth_k, temperature, samples, seed,
                     steps_per_period=160, hold_snapshots=None):
    """Integrate a classical 1D Gaussian well for harmonic thermal initial draws."""
    depth = Boltzmann*depth_k
    omega = np.sqrt(4*depth/(RB87_MASS_KG*waist**2))
    rng = np.random.default_rng(seed)
    sigma_v = np.sqrt(Boltzmann*temperature/RB87_MASS_KG)
    x = rng.normal(0,sigma_v/omega,samples)
    v = rng.normal(0,sigma_v,samples)

    def energy(x,v):
        return RB87_MASS_KG*v*v/2-depth*np.expm1(-2*(x/waist)**2)

    def force(offset):
        return -omega**2*offset*np.exp(-2*(offset/waist)**2)

    def advance(span, moving, x, v):
        steps = max(1,int(np.ceil(span*omega*steps_per_period/(2*np.pi))))
        if steps > 100_000:
            raise ValueError("thermal transport time exceeds integration limit")
        dt = span/steps
        u = np.linspace(0,1,steps+1)
        centers = length*u**3*(10+u*(-15+6*u)) if moving else np.full(steps+1,length)
        # Record within the existing Verlet drift without changing the trajectory.
        captures = {}
        if not moving and hold_snapshots:
            for key, t in hold_snapshots.items():
                step = min(steps-1, max(0, int(t/dt))) if dt else 0
                captures.setdefault(step, []).append((key, np.clip(t-step*dt, 0., dt)))
        for j,(center,next_center) in enumerate(zip(centers,centers[1:])):
            v += .5*dt*force(x-center)
            for key, delta in captures.get(j, ()):
                hold_snapshots[key] = x + delta*v
            x += dt*v
            v += .5*dt*force(x-next_center)
        return x,v

    initially_bound = energy(x,v) < depth
    x,v = advance(duration,True,x,v)
    x,v = advance(hold,False,x,v)
    offset = x-length
    final_energy = energy(offset,v)
    return initially_bound, offset, v, final_energy/Boltzmann
