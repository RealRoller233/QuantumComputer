"""Paraxial 795 nm relay. Chief ray in lab coordinates, circular Gaussian q in SI."""
import numpy as np

from .fields import unit


def trace_relay(geometry, config, offsets):
    parts = {p["label"]: p for p in geometry["components"]}
    beam = next(b for b in geometry["beams"] if b["id"] == "local_raman")
    if beam.get("launch_component") != "Raman fiber" or len(beam["mirrors"]) != 1:
        raise ValueError("relay requires a fiber and a single fold")
    offset = np.asarray(offsets, float)
    if not np.isfinite(offset).all() or np.max(abs(offset)) > config["max_offset_hz"]:
        raise ValueError("Raman AOD command outside calibrated range")
    wavelength = beam["wavelength_m"]
    q = complex(-beam["waist_distance_m"], np.pi*beam["waist_m"]**2/wavelength)
    point = np.asarray(beam["launch_m"], float)
    axis = unit(beam["direction"])
    surfaces = []

    def record(name, clearance=None):
        radius = np.sqrt(-wavelength / (np.pi*(1/q).imag))
        item = dict(label=name, xyz_m=point.tolist(), radius_m=float(radius),
                    axis_out=axis.tolist(), q_m=[float(q.real), float(q.imag)])
        if clearance is not None:
            if clearance <= 0:
                raise ValueError(f"{name}: chief ray outside aperture")
            if radius > clearance:
                raise ValueError(f"{name}: aperture clips 1/e² beam; diffraction model required")
            item.update(clearance_m=float(clearance), margin_m=float(clearance-radius))
        surfaces.append(item)

    record("Raman fiber")
    for label in ("Raman collimating lens", "Local Raman AOD", "Raman L1", "Raman L2",
                  "Dichroic", "Trapping objective"):
        part = parts[label]
        center = np.asarray(part["xyz_m"], float)
        fold = label == "Dichroic"
        normal = np.array([0.,0.,1.]) if label == "Trapping objective" else np.array([1.,0.,0.])
        if fold:
            mirror = beam["mirrors"][0]
            if mirror.get("component") != label:
                raise ValueError("relay requires a bound Dichroic")
            normal = unit(mirror["normal"])
        cosine = axis @ normal
        if abs(cosine) < 1e-10 or (not fold and cosine < .95):
            raise ValueError(f"{label}: ray outside paraxial domain")
        travel = (center-point) @ normal / cosine
        if travel <= 0:
            raise ValueError(f"{label}: wrong optical order")
        point = point + travel*axis
        q += travel
        delta = point-center
        if fold:
            radius = mirror["radius_m"]
            axis = axis-2*cosine*normal
        elif label == "Local Raman AOD":
            radius = min(part["envelope_m"][1:])/2
            theta = offset*wavelength/config["acoustic_velocity_m_s"]
            axis = unit(axis/cosine + np.array([0.,theta[1],theta[0]]))
        else:
            f = part["effective_focal_length_m"]
            radius = part["clear_radius_m"]
            axis = unit(axis/cosine - delta/f)
            q = 1/(1/q - 1/f)
        record(label, (radius-np.linalg.norm(delta))*abs(cosine))
    if q.real >= 0 or axis[2] < .95:
        raise ValueError("relay has no downstream paraxial focus")
    if not np.isfinite([q.real,q.imag,*point]).all():
        raise ValueError("nonfinite relay solution")
    return dict(surfaces=surfaces, offsets_hz=list(offsets), final_direction=axis.tolist(),
                waist_xyz_m=(point-axis*q.real).tolist(), waist_distance_m=float(-q.real),
                power_w=beam["power_w"]*config["efficiency"],
                waist_m=float(np.sqrt(wavelength*q.imag/np.pi)), wavelength_m=wavelength)


def prepare_relay(geometry, config):
    """Keep incident beam parameters for RF scans and a zero-offset path for field maps."""
    reference = trace_relay(geometry, config, [0.,0.])
    return dict(geometry, raman_reference=reference)
