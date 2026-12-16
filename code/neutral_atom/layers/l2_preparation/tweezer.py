"""高斯光镊：阱深、功率预算、谐振频率、散射加热、超精细差分光频移。

偶极势采用远失谐二能级形式并对 D1/D2 双线求和：
    U = (3*pi*c^2/2) * sum_j (Gamma_j/omega_j^3) * I/Delta_j
    Delta_j = omega - omega_j（红失谐为负，U<0 为吸引势）
该式由 U = hbar*Omega_R^2/(4*Delta) 与 Gamma = omega^3*d^2/(3*pi*eps0*hbar*c^3) 联立得到。

注意：双线模型忽略了更高激发态贡献，属**由公式推导（近似）**，
不能当作精密极化率计算；结论只用于功率与频移的量级预算。
"""
import numpy as np
from scipy import constants as sc

from .levels import D1, D2, MASS_KG, HYPERFINE_SPLITTING_HZ


class GaussianTweezer:
    def __init__(self, wavelength_m, waist_m, depth_K, lines=(D2, D1)):
        self.wavelength_m = wavelength_m
        self.waist_m = waist_m
        self.depth_J = depth_K * sc.k  # U0 取正值表示阱深大小
        self.lines = lines

    @staticmethod
    def scalar_coefficients(wavelength_m):
        """Linear polarization, SI depth and scattering per W/m² (D1:D2 = 1:2).

        Separate from the original unweighted week-one budget for reproducibility.
        """
        if not 810e-9 <= wavelength_m <= 950e-9:
            raise ValueError("scalar trap model restricted to 810–950 nm")
        depth = scattering = 0.
        for line, weight in ((D1,1/3), (D2,2/3)):
            omega = 2*np.pi*sc.c/line.wavelength_m
            delta = 2*np.pi*sc.c/wavelength_m - omega
            shift = weight*1.5*np.pi*sc.c**2*line.linewidth_rad_s/(omega**3*delta)
            depth -= shift
            scattering += shift*line.linewidth_rad_s/(sc.hbar*delta)
        return depth, scattering

    @property
    def scalar_power_W(self):
        depth, _ = self.scalar_coefficients(self.wavelength_m)
        return self.depth_J*np.pi*self.waist_m**2/(2*depth)

    @property
    def rayleigh_m(self):
        return np.pi * self.waist_m**2 / self.wavelength_m

    @property
    def peak_intensity_for_depth(self):
        """达到给定阱深所需的焦点光强 I0（W/m^2）。"""
        omega = 2 * np.pi * sc.c / self.wavelength_m
        coef = 0.0
        for line in self.lines:
            omega_j = 2 * np.pi * sc.c / line.wavelength_m
            delta = omega - omega_j
            coef += (3 * np.pi * sc.c**2 / 2) * (line.linewidth_rad_s / omega_j**3) / delta
        # U(0) = coef * I0，红失谐时 coef<0，阱深 = |coef|*I0
        return self.depth_J / abs(coef)

    @property
    def power_W(self):
        """单个光镊所需激光功率 P = I0 * pi*w0^2/2。"""
        return self.peak_intensity_for_depth * np.pi * self.waist_m**2 / 2

    def radial_frequency_rad_s(self):
        """谐振近似径向频率 omega_r = sqrt(4*U0/(m*w0^2))。"""
        return np.sqrt(4 * self.depth_J / (MASS_KG * self.waist_m**2))

    def axial_frequency_rad_s(self):
        return np.sqrt(2 * self.depth_J / (MASS_KG * self.rayleigh_m**2))

    def harmonic_length_m(self):
        """径向谐振子特征长度 x_ho = sqrt(hbar/(m*omega_r))。"""
        return np.sqrt(sc.hbar / (MASS_KG * self.radial_frequency_rad_s()))

    def scattering_rate_s(self):
        """阱内光子散射率 Gamma_sc = |U|/hbar * Gamma/Delta（对双线求和）。"""
        omega = 2 * np.pi * sc.c / self.wavelength_m
        total = 0.0
        for line in self.lines:
            omega_j = 2 * np.pi * sc.c / line.wavelength_m
            delta = omega - omega_j
            total += line.linewidth_rad_s / delta
        return abs(self.depth_J) / sc.hbar * abs(total)

    def hyperfine_differential_shift_Hz(self):
        """超精细比特两流形的差分光频移（量级估计）。

        两个基态超精细流形对同一激发态的失谐相差 omega_hfs，
        而光频移正比于 1/Delta，故差分频移 ~ (U0/h) * (nu_hfs/|Delta_nu|)。
        取 D2 线失谐为代表。
        """
        delta_nu = sc.c * (1 / self.wavelength_m - 1 / D2.wavelength_m)
        return (self.depth_J / sc.h) * (HYPERFINE_SPLITTING_HZ / abs(delta_nu))

    def summary(self):
        return {
            "wavelength_nm": self.wavelength_m * 1e9,
            "waist_um": self.waist_m * 1e6,
            "depth_mK": self.depth_J / sc.k * 1e3,
            "rayleigh_um": self.rayleigh_m * 1e6,
            "power_per_tweezer_mW": self.power_W * 1e3,
            "radial_frequency_kHz": self.radial_frequency_rad_s() / (2 * np.pi) / 1e3,
            "axial_frequency_kHz": self.axial_frequency_rad_s() / (2 * np.pi) / 1e3,
            "harmonic_length_nm": self.harmonic_length_m() * 1e9,
            "scattering_rate_Hz": self.scattering_rate_s(),
            "hyperfine_differential_shift_Hz": self.hyperfine_differential_shift_Hz(),
        }
