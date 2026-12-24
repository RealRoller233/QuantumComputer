"""Far-detuned NIR (1055 nm / 1064 nm) large-array optical tweezer physical model.

Strictly separated from `l2_preparation/tweezer.py` (which is restricted to 810-950 nm
for 87Rb) so 1055 nm / 100 W+ large-array architectures never reuse 850 nm polarizability.

Physics basis (Grimm, Weidemüller & Ovchinnikov, Adv. At. Mol. Opt. Phys. 42, 95 (2000)):
Includes BOTH rotating-wave 1/(omega_j - omega) AND counter-rotating 1/(omega_j + omega)
terms summed over the D1 (weight 1/3) and D2 (weight 2/3) doublet for linear polarization.
Omits higher excited states (e.g. 5P->5D/6S or 6P->6D/7S), so results are ~10% engineering
order-of-magnitude budgets (`validation: physical_validation_pending`) requiring full ARC
or Safronova polarizability calibration before hardware procurement.
"""
from __future__ import annotations

import math

from scipy import constants as sc

# Standard alkali D-line data (Steck)
ALKALI_SPECIES = {
    "Rb87": dict(
        label="⁸⁷Rb",
        mass_kg=86.909180527 * sc.u,
        hyperfine_hz=6.83468261090429e9,
        d1_wavelength_m=794.978851156e-9,
        d1_gamma_rad_s=2.0 * math.pi * 5.746e6,
        d2_wavelength_m=780.241209686e-9,
        d2_gamma_rad_s=2.0 * math.pi * 6.065e6,
    ),
    "Cs133": dict(
        label="¹³³Cs (Manetsch 6,100-atom reference species)",
        mass_kg=132.905451933 * sc.u,
        hyperfine_hz=9.192631770e9,
        d1_wavelength_m=894.59295986e-9,
        d1_gamma_rad_s=2.0 * math.pi * 4.5612e6,
        d2_wavelength_m=852.34727582e-9,
        d2_gamma_rad_s=2.0 * math.pi * 5.2227e6,
    ),
}


def compute_far_detuned_trap(
    species: str,
    *,
    wavelength_nm: float,
    waist_um: float = 1.0,
    depth_mK: float = 1.0,
) -> dict:
    """Compute single-tweezer power, scattering rate, trap frequencies, and differential light shift.

    Valid for far-red-detuned wavelengths (wavelength_nm > D1 wavelength + 20 nm).
    """
    if species not in ALKALI_SPECIES:
        raise ValueError(f"unsupported species {species!r}; choose from {sorted(ALKALI_SPECIES)}")
    sp = ALKALI_SPECIES[species]
    lam = float(wavelength_nm) * 1e-9
    w0 = float(waist_um) * 1e-6
    depth_J = float(depth_mK) * 1e-3 * sc.k

    d1_lam = sp["d1_wavelength_m"]
    d2_lam = sp["d2_wavelength_m"]
    if lam <= max(d1_lam, d2_lam) + 20e-9:
        raise ValueError(f"wavelength {wavelength_nm} nm must be far red-detuned from D1/D2 lines")

    omega = 2.0 * math.pi * sc.c / lam
    lines = (
        (d1_lam, sp["d1_gamma_rad_s"], 1.0 / 3.0),
        (d2_lam, sp["d2_gamma_rad_s"], 2.0 / 3.0),
    )

    # Scalar dipole potential coefficient U / I = -u_coef (u_coef > 0 for red detuning)
    # and photon scattering coefficient Gamma_sc / I = sc_coef
    u_coef = 0.0
    sc_coef = 0.0
    for lam_j, gamma_j, weight in lines:
        omega_j = 2.0 * math.pi * sc.c / lam_j
        inv_sum = (1.0 / (omega_j - omega)) + (1.0 / (omega_j + omega))
        pref = 1.5 * math.pi * (sc.c ** 2) * weight * (gamma_j / (omega_j ** 3))
        u_coef += pref * inv_sum
        sc_coef += (pref / sc.hbar) * ((omega / omega_j) ** 3) * gamma_j * (inv_sum ** 2)

    peak_intensity_w_m2 = depth_J / u_coef
    power_w = peak_intensity_w_m2 * math.pi * (w0 ** 2) / 2.0
    scattering_hz = sc_coef * peak_intensity_w_m2

    rayleigh_m = math.pi * (w0 ** 2) / lam
    omega_r = math.sqrt(4.0 * depth_J / (sp["mass_kg"] * (w0 ** 2)))
    omega_z = math.sqrt(2.0 * depth_J / (sp["mass_kg"] * (rayleigh_m ** 2)))
    delta_nu_d2 = abs(sc.c * (1.0 / lam - 1.0 / d2_lam))
    diff_hfs_hz = (depth_J / sc.h) * (sp["hyperfine_hz"] / delta_nu_d2)

    return dict(
        species=species,
        species_label=sp["label"],
        wavelength_nm=float(wavelength_nm),
        waist_um=float(waist_um),
        depth_mK=float(depth_mK),
        power_per_tweezer_mW=round(power_w * 1e3, 4),
        peak_intensity_W_m2=peak_intensity_w_m2,
        scattering_rate_Hz=round(scattering_hz, 4),
        scattering_lifetime_s=round(1.0 / scattering_hz, 3) if scattering_hz > 0 else None,
        radial_frequency_kHz=round(omega_r / (2.0 * math.pi) / 1e3, 2),
        axial_frequency_kHz=round(omega_z / (2.0 * math.pi) / 1e3, 2),
        rayleigh_um=round(rayleigh_m * 1e6, 3),
        hyperfine_differential_shift_Hz=round(diff_hfs_hz, 2),
    )


def evaluate_large_array_architecture(
    species: str,
    *,
    wavelength_nm: float,
    n_sites: int,
    pitch_um: float = 6.0,
    waist_um: float = 1.0,
    depth_mK: float = 1.0,
    optical_throughput: float = 0.35,
    p_load: float = 0.5,
) -> dict:
    """Evaluate total source laser power, FOV span, and expected loaded atoms for a large NIR array."""
    if not (0.0 < optical_throughput <= 1.0):
        raise ValueError("optical_throughput must be in (0, 1]")
    trap = compute_far_detuned_trap(
        species, wavelength_nm=wavelength_nm, waist_um=waist_um, depth_mK=depth_mK
    )
    cols = max(1, int(math.ceil(math.sqrt(n_sites))))
    rows = max(1, int(math.ceil(n_sites / cols)))
    span_x_um = (cols - 1) * pitch_um
    span_y_um = (rows - 1) * pitch_um
    diag_um = math.hypot(span_x_um, span_y_um)

    delivered_array_W = n_sites * trap["power_per_tweezer_mW"] * 1e-3
    required_source_W = delivered_array_W / float(optical_throughput)
    return dict(
        schema="neutral_atom/nir-large-array-budget-v1",
        validation="physical_validation_pending",
        trap=trap,
        n_sites=int(n_sites),
        grid=[rows, cols],
        pitch_um=float(pitch_um),
        array_extent_um=[round(span_x_um, 1), round(span_y_um, 1)],
        array_diagonal_um=round(diag_um, 1),
        expected_loaded_atoms=round(n_sites * float(p_load), 1),
        optical_throughput=float(optical_throughput),
        delivered_array_power_W=round(delivered_array_W, 3),
        required_source_power_W=round(required_source_W, 3),
        caveat=(
            "Two-doublet far-detuned RWA + counter-rotating approximation (Grimm 2000); "
            "omits higher excited-state polarizability, SLM diffraction non-uniformity, and thermal lensing."
        ),
    )


def compare_850_vs_1055_architectures(
    n_sites_list: tuple[int, ...] = (240, 2700, 12100),
    *,
    depth_mK: float = 1.0,
    waist_um: float = 1.0,
    throughput_850: float = 0.25,
    throughput_1055: float = 0.35,
) -> dict:
    """Compare 850 nm Rb87 vs 1055 nm Rb87 vs 1055 nm Cs133 (Manetsch benchmark) across array scales."""
    rows = []
    for n_sites in n_sites_list:
        for species, lam, thr, tag in (
            ("Rb87", 850.0, throughput_850, "850 nm ⁸⁷Rb (现行波长路线)"),
            ("Rb87", 1055.0, throughput_1055, "1055 nm ⁸⁷Rb (高功率远失谐改造)"),
            ("Cs133", 1055.0, throughput_1055, "1055 nm ¹³³Cs (Manetsch 6,100 原子文献参照)"),
        ):
            ev = evaluate_large_array_architecture(
                species,
                wavelength_nm=lam,
                n_sites=n_sites,
                waist_um=waist_um,
                depth_mK=depth_mK,
                optical_throughput=thr,
            )
            rows.append(dict(tag=tag, **ev))
    return dict(
        schema="neutral_atom/nir-wavelength-comparison-v1",
        validation="physical_validation_pending",
        depth_mK=depth_mK,
        waist_um=waist_um,
        rows=rows,
    )
