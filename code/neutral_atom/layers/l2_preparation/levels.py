"""Rb-87 原子数据与第一性原理导出量。

数据分层（对应 docs/parameters.csv 的 status 字段）：
  - 文献值：直接取自 Steck《Rubidium 87 D Line Data》
  - 由公式推导：本模块用文献值 + 公式算得，并附参考值做交叉校验
  - 演示假设：为启动软件而设，不代表已实现的制备性能
  - 待核实：尚未找到可靠依据

单位约定：模块内部一律 SI；角频率字段以 _rad_s 结尾。
"""
from dataclasses import dataclass

import numpy as np
from scipy import constants as sc


@dataclass(frozen=True)
class DLine:
    name: str
    wavelength_m: float
    linewidth_rad_s: float  # Gamma（角频率，衰减速率）

    @property
    def wavelength_nm(self):
        return self.wavelength_m * 1e9

    @property
    def linewidth_MHz(self):
        return self.linewidth_rad_s / (2 * np.pi) / 1e6


# ---- 文献值：Steck, Rubidium 87 D Line Data ----
MASS_KG = 86.9091805310 * sc.atomic_mass
D2 = DLine("D2 (5S1/2 -> 5P3/2)", 780.241368e-9, 2 * np.pi * 6.0666e6)
D1 = DLine("D1 (5S1/2 -> 5P1/2)", 794.978850e-9, 2 * np.pi * 5.746e6)
HYPERFINE_SPLITTING_HZ = 6.834682610e9  # 5S1/2 基态 F=1 <-> F=2

# Steck 参考值，仅用于交叉校验，不参与计算
REFERENCE = {
    "I_sat_D2_mW_cm2": 1.669,     # 二能级（sigma+ 循环跃迁）饱和光强
    "T_doppler_uK": 145.5,
    "T_recoil_D2_nK": 181.0,
    "nu_recoil_D2_kHz": 3.771,
}


def saturation_intensity(line: DLine) -> float:
    """二能级饱和光强 I_sat = pi*h*c*Gamma / (3*lambda^3)，单位 W/m^2。"""
    return np.pi * sc.h * sc.c * line.linewidth_rad_s / (3 * line.wavelength_m**3)


def doppler_temperature(line: DLine) -> float:
    """多普勒极限温度 T_D = hbar*Gamma/(2*k_B)，单位 K。"""
    return sc.hbar * line.linewidth_rad_s / (2 * sc.k)


def recoil_energy(line: DLine) -> float:
    """单光子反冲能 E_r = (hbar*k)^2/(2m)，单位 J。"""
    k = 2 * np.pi / line.wavelength_m
    return (sc.hbar * k) ** 2 / (2 * MASS_KG)


def recoil_temperature(line: DLine) -> float:
    return recoil_energy(line) / sc.k


def recoil_frequency(line: DLine) -> float:
    return recoil_energy(line) / sc.h


def cross_check() -> list[dict]:
    """把导出量与 Steck 参考值逐项对账，返回相对偏差。"""
    rows = [
        # W/m^2 -> mW/cm^2 需乘 0.1（1 W/m^2 = 1000 mW / 10000 cm^2）
        ("I_sat(D2)", saturation_intensity(D2) * 0.1, REFERENCE["I_sat_D2_mW_cm2"], "mW/cm^2"),
        ("T_D(D2)", doppler_temperature(D2) * 1e6, REFERENCE["T_doppler_uK"], "uK"),
        ("T_recoil(D2)", recoil_temperature(D2) * 1e9, REFERENCE["T_recoil_D2_nK"], "nK"),
        ("nu_recoil(D2)", recoil_frequency(D2) / 1e3, REFERENCE["nu_recoil_D2_kHz"], "kHz"),
    ]
    out = []
    for name, got, ref, unit in rows:
        out.append({
            "quantity": name,
            "derived": got,
            "steck_reference": ref,
            "unit": unit,
            "relative_deviation": abs(got - ref) / ref,
        })
    return out


if __name__ == "__main__":
    for row in cross_check():
        print("%-14s derived=%10.4f  steck=%10.4f %-8s  rel.dev=%.2e"
              % (row["quantity"], row["derived"], row["steck_reference"],
                 row["unit"], row["relative_deviation"]))
