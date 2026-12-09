"""Paraxial crossed-AOD relay mapping for a frequency-commanded move."""
import numpy as np

from .io import table, write


def compile_aod(root, config, geometry, beam, direction, move, initial, targets):
    parts = {part["label"]:part for part in geometry["components"]}
    relay = parts.get(config["relay_component"])
    if relay is None or "effective_focal_length_m" not in relay:
        raise ValueError("AOD relay component requires effective_focal_length_m")
    axes = np.asarray(config["axes_lab"])
    if (not np.allclose(axes @ axes.T,np.eye(2),atol=1e-10)
            or not np.allclose(axes @ direction,0.,atol=1e-10)):
        raise ValueError("AOD axes must be orthonormal and transverse to the beam")
    focal = relay["effective_focal_length_m"]
    gain = focal*beam["wavelength_m"]*np.asarray(config["angular_magnification"])/config["acoustic_velocity_m_s"]
    commands = config["offsets_hz"]
    if commands.keys()-initial.keys():
        raise ValueError("AOD command references unknown atom")
    if set(commands)-set(move["atom_ids"]):
        raise ValueError("AOD command references an atom outside the move event")
    if sum(bool(np.any(offset)) for offset in commands.values()) > 1:
        raise ValueError("single moving beam supports one nonzero frequency command per event")
    rows = []
    positions = {}
    endpoints = {}
    fractions = np.linspace(0.,1.,121)
    ramp = fractions**3*(10+fractions*(-15+6*fractions))
    for atom in targets:
        atom_id = atom["atom_id"]
        offset = np.asarray(commands.get(atom_id,[0.,0.]))
        if np.any(abs(offset)>config["max_abs_offset_hz"]):
            raise ValueError(f"{atom_id}: AOD command exceeds range")
        start = initial[atom_id]
        displacement = (gain*offset) @ axes
        endpoint = start+displacement
        positions[atom_id] = endpoint
        endpoints[atom_id] = dict(offsets_hz=offset.tolist(),commanded_xyz_m=endpoint.tolist(),
                                   nominal_xyz_m=atom["xyz_m"])
        for u,s in zip(fractions,ramp):
            xyz = start+s*displacement
            df = s*offset
            rows.append(dict(atom_id=atom_id,t_s=move["start_s"]+u*move["duration_s"],
                             x_offset_hz=df[0],y_offset_hz=df[1],x_m=xyz[0],y_m=xyz[1],z_m=xyz[2]))
    report = dict(event_ref=move["event_id"],relay_component=config["relay_component"],
                  focal_length_m=focal,linear_gain_m_per_hz=gain.tolist(),endpoints=endpoints,
                  source=config["source"])
    write(root/"L3"/"aod_mapping.json",report)
    table(root/"L3"/"aod_commands.csv",
          ["atom_id","t_s","x_offset_hz","y_offset_hz","x_m","y_m","z_m"],rows)
    return positions,report
