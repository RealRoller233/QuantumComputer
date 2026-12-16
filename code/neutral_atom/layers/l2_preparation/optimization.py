"""第二周离散设计筛选；只在声明的候选范围和工程约束内选择。"""
import math

from . import tweezer


def select_gate_candidate(assessment, waist_um, config):
    candidates = []
    for item in assessment["direct_blockade"]:
        spacing = float(item["R_um"])
        direct = float(item["v_over_omega"])
        clearance = 2 * waist_um < spacing
        clearance_ok = clearance or not config["require_strict_two_waist_clearance"]
        strong = direct >= config["min_direct_v_over_omega"]
        candidates.append({
            **item,
            "two_waist_clearance": clearance,
            "clearance_required": config["require_strict_two_waist_clearance"],
            "meets_direct_blockade_reference": strong,
            "feasible": clearance_ok and strong,
        })
    feasible = [item for item in candidates if item["feasible"]]
    if not feasible:
        raise ValueError("没有满足约束的 ARC 直接失谐门距候选")
    selected = max(feasible, key=lambda item: item["v_over_omega"])
    return selected, candidates


def screen_tweezer_depths(machine, config):
    fixed = machine["tweezer"]
    wavelength_nm = config["fixed_wavelength_nm"]
    waist_um = config["fixed_waist_um"]
    if not math.isclose(wavelength_nm, fixed["wavelength_nm"]) or not math.isclose(waist_um, fixed["waist_um"]):
        raise ValueError("本周只筛选固定波长和束腰下的阱深，不隐式改变其他设计变量")
    temperature_K = config["screening_temperature_uK"] * 1e-6
    n_sites = sum(zone["rows"] * zone["cols"] for zone in machine["zones"])
    gate_spacing = min(zone["spacing_um"] for zone in machine["zones"] if zone["name"] == "gate")
    rows = []
    for depth_mK in config["depth_candidates_mK"]:
        trap = tweezer.GaussianTweezer(wavelength_nm * 1e-9, waist_um * 1e-6, depth_mK * 1e-3)
        summary = trap.summary()
        ratio = temperature_K / (depth_mK * 1e-3)
        total_power_mW = summary["power_per_tweezer_mW"] * n_sites
        rows.append({
            **summary,
            "temperature_uK": config["screening_temperature_uK"],
            "temperature_to_depth_ratio": ratio,
            "total_power_all_sites_mW": total_power_mW,
            "two_waist_clearance": 2 * waist_um < gate_spacing,
            "feasible": ratio <= config["max_temperature_to_depth_ratio"] and 2 * waist_um < gate_spacing,
        })
    feasible = [row for row in rows if row["feasible"]]
    if not feasible:
        raise ValueError("没有满足热深比和几何约束的阱深候选")
    selected = min(feasible, key=lambda row: (row["total_power_all_sites_mW"], row["depth_mK"]))
    return selected, rows


def temperature_depth_grid(machine, config):
    wavelength_nm = config["fixed_wavelength_nm"]
    waist_um = config["fixed_waist_um"]
    rows = []
    for temperature_uK in config["temperature_scenarios_uK"]:
        for depth_mK in config["depth_candidates_mK"]:
            trap = tweezer.GaussianTweezer(wavelength_nm * 1e-9, waist_um * 1e-6, depth_mK * 1e-3)
            summary = trap.summary()
            rows.append({
                "temperature_uK": temperature_uK,
                "depth_mK": depth_mK,
                "temperature_to_depth_ratio": temperature_uK * 1e-6 / (depth_mK * 1e-3),
                "scattering_rate_Hz": summary["scattering_rate_Hz"],
                "radial_frequency_kHz": summary["radial_frequency_kHz"],
                "power_per_tweezer_mW": summary["power_per_tweezer_mW"],
                "meets_screening_ratio": temperature_uK * 1e-6 / (depth_mK * 1e-3) <= config["max_temperature_to_depth_ratio"],
            })
    return rows


def build_optimization(machine, assessment, config):
    gate_selected, gate_candidates = select_gate_candidate(
        assessment, machine["tweezer"]["waist_um"], config["gate"])
    trap_selected, trap_candidates = screen_tweezer_depths(machine, config["tweezer"])
    return {
        "schema": "neutral_atom/l2-week2-optimization-result-v1",
        "method": "exhaustive_discrete_screening_within_declared_candidates",
        "selected": {
            "gate_spacing_um": gate_selected["R_um"],
            "gate_direct_v_over_omega": gate_selected["v_over_omega"],
            "tweezer_wavelength_nm": machine["tweezer"]["wavelength_nm"],
            "tweezer_waist_um": machine["tweezer"]["waist_um"],
            "tweezer_depth_mK": trap_selected["depth_mK"],
            "tweezer_total_power_all_sites_mW": trap_selected["total_power_all_sites_mW"],
        },
        "gate_candidates": gate_candidates,
        "tweezer_candidates": trap_candidates,
        "temperature_depth_grid": temperature_depth_grid(machine, config["tweezer"]),
        "not_optimized": [
            "p_load 是外生性能假设；扫描最高值不能冒称已实现的机器最优值",
            "平衡温度是外生性能假设；当前模型不含可优化的冷却光控制量",
            "850 nm 波长和 1 um 束腰在缺少成像及多能级约束时保持固定",
            "储备区几何未以搬运时间或损失为目标优化",
        ],
        "limitations": [
            "离散选择只在已保存候选中成立，不证明连续或全局物理最优",
            "kBT/U0<=0.2 是工程筛选假设，不是高保真捕获判据",
            "ARC 直接失谐和配对态混合仍需 B 的 Hamiltonian 与脉冲验证",
            "双线光镊模型未包含多能级极化率、像差和串扰",
        ],
        "validation": "physical_validation_pending",
    }
