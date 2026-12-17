"""Effective load and fluorescence models for the C bench. No experimental calibration."""
import math

import numpy as np
from scipy.stats import poisson


def capture_response(config, fields, source):
    # Effective stopping distance is fixed. Scale v² with the weaker restoring force.
    values = [fields["mot_origin"][f"mot_{axis}_{sign}"] for axis in "xyz" for sign in "mp"]
    weakest = min(values)
    ref = config["reference_w_m2"]
    sat = config["sat_w_m2"]
    light = (weakest / (weakest+sat)) / (ref / (ref+sat))
    gradient = max(0., fields["mot_axial_gradient_t_m"]/config["reference_gradient_t_m"])
    scale = min(light, gradient)
    return dict(model="phenomenological weakest beam and axial gradient cutoff",
                weakest_w_m2=weakest, relative_scattering=light, relative_gradient=gradient,
                capture_speed_m_s=source["capture_speed_m_s"]*math.sqrt(scale))


def photon_readout(config, geometry, fields, event, ids):
    """Poisson threshold classifier. Bit 0 dark, bit 1 bright, isotropic emission."""
    parts = {c["label"]:c for c in geometry["components"]}
    lens = parts["Imaging objective"]
    radius = lens["clear_radius_m"]
    camera = np.asarray(parts["CMOS camera"]["xyz_m"])
    center = np.asarray(lens["xyz_m"])
    if camera[2] <= center[2] or np.linalg.norm(camera[:2]-center[:2]) > 1e-9:
        raise ValueError("collection model requires coaxial objective and CMOS along +z")
    duration = event["duration_s"]
    background = duration*config["background_hz"]
    threshold = config["threshold"]
    false_positive = float(poisson.sf(threshold-1,background))
    sites = {}
    for atom in ids:
        field = fields["gate_site_fields"][atom]
        displacement = center - [field[f"{a}_m"] for a in "xyz"]
        if displacement[2] <= 0 or np.linalg.norm(displacement[:2]) > radius*.1:
            raise ValueError("collection model requires near-axis atoms below objective")
        na = radius/math.hypot(radius, displacement[2])
        collection = (1-math.sqrt(1-na*na))/2
        intensity = field["local_imaging"]
        rate = config["max_rate_hz"]*intensity/(intensity+config["sat_w_m2"])
        signal = rate*duration*collection*config["transmission"]*config["qe"]
        false_negative = float(poisson.cdf(threshold-1,background+signal))
        sites[atom] = dict(na=na, collection_fraction=collection, intensity_w_m2=intensity,
                           bright_electrons=signal+background, dark_electrons=background,
                           error_given_bit=[false_positive,false_negative])
    return dict(model="Poisson ROI threshold, bright=1, independent sites",
                sites=sites, threshold=threshold, exposure_s=duration)
