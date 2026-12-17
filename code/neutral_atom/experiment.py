"""Resolve the C/E front panel into SI inputs. No dependence on a previous run."""
import math

from scipy.constants import c, k

from .layers.l2_preparation.levels import D2, MASS_KG
from .layers.l2_preparation.tweezer import GaussianTweezer
from .io import check


def dipole_trap(beam):
    """Linear polarization, alkali scalar D lines, rotating wave approximation."""
    wavelength, waist = beam["wavelength_m"], beam["waist_m"]
    intensity = 2*beam["power_w"]/(math.pi*waist**2)
    coefficient, rate = GaussianTweezer.scalar_coefficients(wavelength)
    depth, scatter = intensity*coefficient, intensity*rate
    zr = math.pi*waist**2/wavelength
    return dict(depth_k=depth/k, peak_w_m2=intensity, scattering_s=scatter,
                radial_hz=math.sqrt(4*depth/MASS_KG)/waist/(2*math.pi),
                axial_hz=math.sqrt(2*depth/MASS_KG)/zr/(2*math.pi))


def resolve(data):
    cfg = data["experiment"]
    if not {"transport","optics","geometry","bell","source","rydberg"} <= data.keys():
        raise ValueError("experiment requires the complete C/E bundle")
    geom, transport, optics = data["geometry"], data["transport"], data["optics"]
    camera, control, traps = cfg["camera"], cfg["control"], cfg["traps"]
    if not {"relay","traps","mot_response"} <= optics.keys():
        raise ValueError("experiment requires C bench optics")
    optics.pop("detection", None)
    optics["relay"]["efficiency"] = control["raman_efficiency"]
    optics["relay"]["offsets_hz"]["a1"][0] = control["raman_a1_khz"]*1e3
    transport["aod"]["offsets_hz"]["a1"][0] = control["move_a1_khz"]*1e3
    transport["thermal"]["temperature_k"] = traps["after_cooling_uk"]*1e-6
    parts = {p["label"]:p for p in geom["components"]}
    for i in (1,2):
        parts[f"Raman L{i}"]["effective_focal_length_m"] = control[f"relay_f{i}_mm"]*1e-3
    parts["Imaging objective"]["clear_radius_m"] = camera["objective_radius_mm"]*1e-3
    for coil, sign in zip(geom["coils"],(-1,1),strict=True):
        coil["ampere_turns"] = sign*cfg["coil"]["turns"]*cfg["coil"]["current_a"]
    budget, potentials = {}, {}
    for b in geom["beams"]:
        name = b["id"]
        laser = cfg["lasers"]["mot_each" if b["role"]=="mot" else name]
        b["power_w"] = laser["power_mw"]*1e-3*laser["transmission"]
        b["waist_m"] = laser["waist_um"]*1e-6
        if name in ("moving_aod","static_slm"):
            b["wavelength_m"] = traps["moving_nm" if name=="moving_aod" else "static_nm"]*1e-9
            potentials[name] = dipole_trap(b)
        if name=="local_imaging":
            b["wavelength_m"] = c/(c/D2.wavelength_m + camera["detuning_mhz"]*1e6)
        eta = control["raman_efficiency"] if name=="local_raman" else 1.
        budget[name] = dict(source_mw=laser["power_mw"], delivered_mw=b["power_w"]*1e3*eta,
                            wavelength_nm=b["wavelength_m"]*1e9, waist_input_um=laser["waist_um"])
    t = 0.
    for event in data["control"]:
        event["start_s"] = t
        event["duration_s"] = {"h": control["raman_pulse_ns"]*1e-9,
                               "move": control["move_us"]*1e-6,
                               "readout": camera["exposure_us"]*1e-6}.get(event["kind"],event["duration_s"])
        t += event["duration_s"]
    for key in ("geometry","control","transport","optics"):
        check(key,data[key])
    data["trap_models"] = potentials
    return dict(lasers=budget, traps=potentials, duration_s=t,
                model="scalar D1/D2 trap, effective optical throughput; physical validation pending")
