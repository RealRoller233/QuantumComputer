"""A/L2 第一周：参数、冷却与装载最小层、接口 stub 和里德堡间距复核。"""
import argparse
import csv
import hashlib
import json
import math
import shutil
import time
from pathlib import Path

import numpy as np
from scipy import constants as sc

from . import common, cooling, levels, loading, rydberg, tweezer

ROOT = Path(__file__).resolve().parents[4]
CONFIG_PATHS = {
    "machine": ROOT / "configs" / "machine" / "l2_preparation.json",
    "models": ROOT / "configs" / "knobs" / "l2_preparation_models.json",
    "precision": ROOT / "configs" / "knobs" / "l2_preparation_precision.json",
    "runtime": ROOT / "configs" / "knobs" / "l2_preparation_runtime.json",
}


def write_csv(path, rows, fieldnames=None):
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames or list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read_csv(path):
    with open(path, encoding="utf-8") as f:
        return list(csv.DictReader(f))


def zone_from_config(config):
    return loading.Zone(config["name"], config["rows"], config["cols"],
                        config["spacing_um"], tuple(config["origin_um"]))


def write_parameters(path, machine, models, level_rows, tweezer_summary, c6_anchor):
    atom = machine["atom"]
    tw = machine["tweezer"]
    cl = models["cooling"]
    ld = models["loading"]
    ry = machine["rydberg"]
    derived = {row["quantity"]: row["derived"] for row in level_rows}
    rows = [
        ("atom.species", atom["species"], "-", "Steck Rb87 D line data", "I=3/2", "文献值"),
        ("atom.hyperfine_splitting_Hz", atom["hyperfine_splitting_Hz"], "Hz",
         "Steck Rb87 D line data", "5S1/2 F=1 与 F=2 间距", "文献值"),
        ("atom.D1_wavelength_nm", levels.D1.wavelength_nm, "nm", "Steck Rb87 D line data", "D1", "文献值"),
        ("atom.D2_wavelength_nm", levels.D2.wavelength_nm, "nm", "Steck Rb87 D line data", "D2", "文献值"),
        ("atom.D1_linewidth_MHz", levels.D1.linewidth_MHz, "MHz", "Steck Rb87 D line data", "Gamma/2pi", "文献值"),
        ("atom.D2_linewidth_MHz", levels.D2.linewidth_MHz, "MHz", "Steck Rb87 D line data", "Gamma/2pi", "文献值"),
        ("atom.bias_field_G", atom["bias_field_G"], "G", "第一周演示输入", "沿阵列法向 z", "演示假设"),
        ("levels.I_sat_D2", derived["I_sat(D2)"], "mW/cm^2", "pi*h*c*Gamma/(3*lambda^3)", "二能级饱和光强", "由公式推导"),
        ("levels.T_doppler_D2", derived["T_D(D2)"], "uK", "hbar*Gamma/(2*k_B)", "低于此值需额外冷却机制", "由公式推导"),
        ("levels.T_recoil_D2", derived["T_recoil(D2)"], "nK", "(hbar*k)^2/(2*m*k_B)", "单光子反冲", "由公式推导"),
        ("levels.nu_recoil_D2", derived["nu_recoil(D2)"], "kHz", "E_r/h", "单光子反冲", "由公式推导"),
        ("zone.reservoir.spacing_um", machine["zones"][0]["spacing_um"], "um", "第一周几何候选", "仅初始装载", "演示假设"),
        ("zone.gate.spacing_um", machine["zones"][1]["spacing_um"], "um", "A+B 阻塞复核候选", "门位实际距离", "演示假设"),
        ("tweezer.wavelength_nm", tw["wavelength_nm"], "nm", "设计候选", "D1+D2 红失谐", "演示假设"),
        ("tweezer.waist_um", tw["waist_um"], "um", "设计候选", "高斯束腰", "演示假设"),
        ("tweezer.depth_mK", tw["depth_mK"], "mK", "设计候选", "U0/k_B", "演示假设"),
        ("tweezer.power_per_tweezer_mW", tweezer_summary["power_per_tweezer_mW"], "mW", "D1+D2 远失谐偶极势", "量级预算；忽略更高激发态", "由公式推导"),
        ("tweezer.radial_frequency_kHz", tweezer_summary["radial_frequency_kHz"], "kHz", "sqrt(4*U0/(m*w0^2))/(2*pi)", "阱底谐振近似", "由公式推导"),
        ("tweezer.axial_frequency_kHz", tweezer_summary["axial_frequency_kHz"], "kHz", "sqrt(2*U0/(m*zR^2))/(2*pi)", "阱底谐振近似", "由公式推导"),
        ("tweezer.harmonic_length_nm", tweezer_summary["harmonic_length_nm"], "nm", "sqrt(hbar/(m*omega_r))", "径向运动尺度", "由公式推导"),
        ("tweezer.scattering_rate_Hz", tweezer_summary["scattering_rate_Hz"], "Hz", "abs(U)/hbar*sum(Gamma/Delta)", "双线近似", "由公式推导"),
        ("tweezer.hyperfine_differential_shift_Hz", tweezer_summary["hyperfine_differential_shift_Hz"], "Hz", "(U0/h)*(nu_hfs/Delta_nu)", "仅量级估计", "待核实"),
        ("cooling.mot_loading_rate_s", cl["mot_loading_rate_s"], "s^-1", "现象学输入", "未由冷却光参数推导", "演示假设"),
        ("cooling.mot_loss_rate_s", cl["mot_loss_rate_s"], "s^-1", "现象学输入", "忽略密度相关损失", "演示假设"),
        ("cooling.temperature_equilibrium_uK", cl["temperature_equilibrium_K"] * 1e6, "uK", "现象学输入", "高于多普勒极限", "演示假设"),
        ("cooling.temperature_tau_c_ms", cl["temperature_tau_c_s"] * 1e3, "ms", "现象学输入", "非多能级求解", "演示假设"),
        ("loading.p_load", ld["p_load"], "-", "独立 Bernoulli 演示输入", "非实验装载性能", "演示假设"),
        ("loading.seed", ld["seed"], "-", "固定接口样例", "统计试验须另用种子序列", "演示假设"),
        ("rydberg.omega_rabi_Hz", ry["omega_rabi_Hz"], "Hz", "第一周门接口候选", "Omega/2pi", "演示假设"),
        ("rydberg.c6_GHz_um6_ARC_theta90", ry["c6_GHz_um6"], "GHz*um^6", "ARC baseline_n400，6–8 um 局部拟合", "基组变化<10%；区间敏感性约7.22%；物理验证待完成", "由公式推导"),
        ("rydberg.c6_GHz_um6_anchor", c6_anchor, "GHz*um^6", "参考工作点反推", "仅作对照", "待核实"),
    ]
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["parameter", "value", "unit", "source_or_formula", "applicability", "owner", "status"])
        for name, value, unit, source, applicability, status in rows:
            writer.writerow([name, value, unit, source, applicability, "A", status])


def make_plots(out):
    import matplotlib.pyplot as plt

    preparation = json.loads((out / "preparation.json").read_text(encoding="utf-8"))
    config_used = json.loads((out / "config_used.json").read_text(encoding="utf-8"))
    runtime = config_used["runtime"]
    dpi = runtime["plot_dpi"]
    mot = read_csv(out / "mot_loading.csv")
    temp = read_csv(out / "temperature_relaxation.csv")
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.2))
    axes[0].plot([float(r["t_s"]) for r in mot], [float(r["N_analytic"]) / 1e6 for r in mot], lw=2.2, label="解析解")
    axes[0].plot([float(r["t_s"]) for r in mot][::12], [float(r["N_numeric"]) / 1e6 for r in mot][::12], "o", ms=4, label="数值解")
    axes[0].set(xlabel="装载时间 t (s)", ylabel="MOT 原子数 (×10$^6$)", title="MOT 数率方程对照")
    axes[0].legend()
    axes[0].grid(alpha=0.3)
    axes[1].plot([float(r["t_ms"]) for r in temp], [float(r["temperature_uK"]) for r in temp], lw=2.2)
    axes[1].axhline(preparation["cooling"]["doppler_temperature_uK"], color="tab:red", ls="--", label="多普勒极限")
    axes[1].set(xlabel="冷却时间 (ms)", ylabel="温度 (μK)", title="现象学温度弛豫")
    axes[1].legend()
    axes[1].grid(alpha=0.3)
    common.savefig(fig, out / "cooling_validation.png", dpi)
    plt.close(fig)

    initial = read_csv(out / "occupancy_initial.csv")
    pair = read_csv(out / "gate_pair_stub.csv")
    fig, ax = plt.subplots(figsize=(6.8, 5.2))
    for occupied, label, color in [(0, "储备区空位点", "grey"), (1, "储备区已装载", "tab:red")]:
        selected = [r for r in initial if int(r["occupied"]) == occupied]
        ax.scatter([float(r["x_um"]) for r in selected], [float(r["y_um"]) for r in selected],
                   s=70, facecolors="none" if not occupied else color,
                   edgecolors=color, label=label)
    ax.scatter([float(r["x_um"]) for r in pair], [float(r["y_um"]) for r in pair],
               s=150, marker="*", c="tab:blue", label="门区两原子 stub")
    ax.set(xlabel="x (μm)", ylabel="y (μm)", title="同源坐标的初始占据与门接口样例")
    ax.set_aspect("equal")
    ax.legend(fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.14))
    ax.grid(alpha=0.3)
    common.savefig(fig, out / "occupancy_stub.png", dpi)
    plt.close(fig)

    rows = read_csv(out / "blockade_vs_spacing.csv")
    R = np.array([float(r["R_um"]) for r in rows])
    ry = preparation["rydberg"]
    fig, ax = plt.subplots(figsize=(6.8, 4.4))
    ax.semilogy(R, [float(r["V_over_Omega_anchor"]) for r in rows], "--", lw=1.8,
                label="锚定标定外推（C$_6$/h=%.0f）" % ry["c6_anchor_GHz_um6"])
    fit_range = ry.get("c6_fit_range_um", [2.0, 8.0])
    local = (R >= fit_range[0]) & (R <= fit_range[1])
    ax.semilogy(R[local], [float(r["V_over_Omega_ARC"]) for r in np.array(rows, dtype=object)[local]], lw=2.2,
                label="ARC 局部 C$_6$ 拟合 %.1f–%.1f μm（%.0f）" % (fit_range[0], fit_range[1], ry["c6_GHz_um6"]))
    if ry.get("direct_blockade"):
        direct = ry["direct_blockade"]
        ax.semilogy([item["R_um"] for item in direct], [item["v_over_omega"] for item in direct],
                    "s", ms=7, color="tab:green", ls="None", label="ARC 直接失谐（实际距离）")
    ax.axhline(ry["strong_blockade_threshold"], color="grey", ls="--", lw=1, label="强阻塞参考线 V/Ω=20")
    ax.axvline(ry["gate_pair_distance_um"], color="tab:green", ls=":", lw=1.4)
    ax.axvline(6.0, color="tab:red", ls=":", lw=1.4)
    ax.set(xlabel="原子间距 R (μm)", ylabel="V/Ω（无量纲）", title="Rb 70S$_{1/2}$ 里德堡阻塞复核")
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=8)
    common.savefig(fig, out / "blockade_vs_spacing.png", dpi)
    plt.close(fig)

    rows = read_csv(out / "tweezer_power.csv")
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    ax.plot([float(r["depth_mK"]) for r in rows], [float(r["power_mW"]) for r in rows], "o-", lw=1.6)
    ax.set(xlabel="阱深 U$_0$/k$_B$ (mK)", ylabel="单光镊所需功率 (mW)", title="850 nm、束腰 1 μm 光镊功率预算")
    ax.grid(alpha=0.3)
    common.savefig(fig, out / "tweezer_power.png", dpi)
    plt.close(fig)


def export_results(out, export_dir, parameter_path):
    export_dir.mkdir(parents=True, exist_ok=True)
    files = []
    for source in sorted(out.iterdir()):
        if source.is_file():
            destination = export_dir / source.name
            shutil.copy2(source, destination)
            files.append({"file": source.name, "sha256": hashlib.sha256(destination.read_bytes()).hexdigest()})
    parameter_path.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(out / "parameters.csv", parameter_path)
    manifest = {
        "schema": "neutral_atom/selected-results-v1",
        "source_run": out.parent.parent.name + "/" + out.parent.name,
        "files": files,
        "parameter_table": parameter_path.relative_to(ROOT).as_posix(),
    }
    (export_dir / "manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--run-id", default="week1-a-preparation-" + time.strftime("%Y%m%dT%H%M%S"))
    args = parser.parse_args()
    t0 = time.time()
    common.use_headless_backend()
    configs = {name: common.load_config(path) for name, path in CONFIG_PATHS.items()}
    machine, models, precision, runtime = (configs[name] for name in ("machine", "models", "precision", "runtime"))
    seed = models["loading"]["seed"]
    out = common.begin_run(ROOT / runtime["run_root"] / args.run_id / "l2_preparation",
                           ROOT, CONFIG_PATHS, seed, configs,
                           {"week": 1, "owner": "A", "layer": "L2", "run_id": args.run_id,
                            "threads": runtime["threads"], "validation": "physical_validation_pending"})

    level_rows = levels.cross_check()
    write_csv(out / "levels_crosscheck.csv", level_rows)

    cl = models["cooling"]
    mp = precision["mot"]
    t_mot = np.linspace(0.0, mp["t_max_s"], mp["n_points"])
    n_numeric = cooling.mot_numeric(t_mot, cl["mot_loading_rate_s"], cl["mot_loss_rate_s"],
                                    cl["mot_initial_atoms"], mp["rtol"], mp["atol"])
    n_analytic = cooling.mot_analytic(t_mot, cl["mot_loading_rate_s"], cl["mot_loss_rate_s"],
                                      cl["mot_initial_atoms"])
    n_ss = cl["mot_loading_rate_s"] / cl["mot_loss_rate_s"]
    mot_error = float(np.max(np.abs(n_numeric - n_analytic)) / n_ss)
    write_csv(out / "mot_loading.csv",
              [{"t_s": float(t), "N_numeric": float(nn), "N_analytic": float(na)}
               for t, nn, na in zip(t_mot, n_numeric, n_analytic)])
    tp = precision["temperature"]
    t_temp_ms = np.linspace(0.0, tp["t_max_ms"], tp["n_points"])
    temperatures = cooling.temperature(t_temp_ms * 1e-3, cl["temperature_initial_K"],
                                       cl["temperature_equilibrium_K"], cl["temperature_tau_c_s"])
    write_csv(out / "temperature_relaxation.csv",
              [{"t_ms": float(t), "temperature_uK": float(T * 1e6)}
               for t, T in zip(t_temp_ms, temperatures)])

    tw = machine["tweezer"]
    trap = tweezer.GaussianTweezer(tw["wavelength_nm"] * 1e-9, tw["waist_um"] * 1e-6,
                                   tw["depth_mK"] * 1e-3)
    tweezer_summary = trap.summary()
    n_sites = sum(zone["rows"] * zone["cols"] for zone in machine["zones"])
    tweezer_summary["total_power_all_sites_W"] = trap.power_W * n_sites
    tweezer_summary["power_scaling_mW_per_1000_sites"] = trap.power_W * 1e6
    depths = np.linspace(0.2, 2.0, 19) * 1e-3
    write_csv(out / "tweezer_power.csv",
              [{"depth_mK": float(depth * 1e3),
                "power_mW": float(tweezer.GaussianTweezer(tw["wavelength_nm"] * 1e-9,
                                                           tw["waist_um"] * 1e-6, depth).power_W * 1e3)}
               for depth in depths])

    reservoir = zone_from_config(machine["zones"][0])
    gate = zone_from_config(machine["zones"][1])
    initial = loading.load_zone(reservoir, models["loading"]["p_load"], seed)
    for record in initial:
        record["demo_input"] = 1
    loading.write_occupancy_csv(initial, out / "occupancy_initial.csv")
    pair = loading.hardcoded_pair(gate)
    loading.write_occupancy_csv(pair, out / "gate_pair_stub.csv")
    pair_distance = loading.pair_distance_um(pair)
    occupancy = loading.occupancy_stats(initial, models["loading"]["target_zone"],
                                        models["loading"]["target_needed_atoms"])

    ry_cfg = machine["rydberg"]
    arc_path = ROOT / ry_cfg["arc_record"]
    arc_data = json.loads(arc_path.read_text(encoding="utf-8"))
    arc_record = next(record for record in arc_data["arc"] if record["tag"] == ry_cfg["arc_preferred_tag"])
    assessment = None
    assessment_path = ROOT / ry_cfg["arc_assessment"]
    if assessment_path.exists():
        assessment = json.loads(assessment_path.read_text(encoding="utf-8"))
        c6_arc = float(assessment["c6_candidate_GHz_um6"])
    else:
        c6_arc = float(arc_record["c6_GHz_um6"])
    c6_matches = math.isclose(c6_arc, ry_cfg["c6_GHz_um6"], rel_tol=1e-12)
    if not c6_matches:
        raise ValueError("机器配置与 ARC 收敛评估/原始记录不一致")
    (out / "rydberg_c6.json").write_text(json.dumps(arc_data, indent=2, ensure_ascii=False), encoding="utf-8")
    for record in arc_data["arc"]:
        for name in record.get("artifacts", []):
            shutil.copy2(arc_path.parent / name, out / name)
        fit_record = arc_path.parent / ("arc_fit_%s.json" % record["tag"])
        if fit_record.exists():
            shutil.copy2(fit_record, out / fit_record.name)
    if (arc_path.parent / "arc_run.json").exists():
        shutil.copy2(arc_path.parent / "arc_run.json", out / "arc_run.json")
    if assessment is not None:
        assessment_files = ["arc_convergence.json", "arc_convergence.csv", "arc_local_fit_ranges.png",
                            "arc_basis_convergence.png", "arc_assessment.json"]
        for variant in assessment["basis_convergence"]["variants"]:
            if variant["status"] == "computed":
                assessment_files.extend(["arc_convergence_%s_fit.csv" % variant["label"],
                                         "arc_convergence_%s.json" % variant["label"]])
        for name in assessment_files:
            shutil.copy2(assessment_path.parent / name, out / name)
    ry_model = models["rydberg"]
    omega_Hz = ry_cfg["omega_rabi_Hz"]
    c6_anchor = rydberg.implied_c6_GHz_um6(ry_model["anchor_reference_R_um"],
                                           ry_model["anchor_reference_v_over_omega"], omega_Hz)
    bp = precision["blockade"]
    R = np.linspace(bp["r_min_um"], bp["r_max_um"], bp["n_points"])
    direct_by_r = {item["R_um"]: item["v_over_omega"] for item in assessment["direct_blockade"]} if assessment else {}
    R = np.array(sorted(set(R.tolist()) | set(direct_by_r)))
    write_csv(out / "blockade_vs_spacing.csv",
              [{"R_um": float(r), "V_over_Omega_anchor": float(rydberg.v_over_omega(r, c6_anchor, omega_Hz)),
                "V_over_Omega_ARC": float(rydberg.v_over_omega(r, c6_arc, omega_Hz)),
                "V_over_Omega_ARC_direct": direct_by_r.get(float(r), "")} for r in R])

    doppler_K = levels.doppler_temperature(levels.D2)
    missing_sources = [
        "experimental_mot_loading_rate",
        "experimental_mot_loss_rate",
        "measured_load_probability",
        "multilevel_tweezer_polarizability",
    ]
    if assessment is None or assessment["c6_status"] != "numerically_converged_within_10pct":
        missing_sources.append("arc_basis_convergence")
    preparation = {
        "schema": "neutral_atom/preparation-v1",
        "layer": "L2",
        "week": 1,
        "validation": "physical_validation_pending",
        "atom": {
            "species": machine["atom"]["species"],
            "qubit_states": machine["atom"]["qubit_states"],
            "hyperfine_splitting_Hz": machine["atom"]["hyperfine_splitting_Hz"],
            "D1_wavelength_nm": levels.D1.wavelength_nm,
            "D2_wavelength_nm": levels.D2.wavelength_nm,
        },
        "cooling": {
            **cooling.cooling_summary(cl["mot_loading_rate_s"], cl["mot_loss_rate_s"],
                                      cl["temperature_equilibrium_K"], cl["temperature_tau_c_s"],
                                      cl["temperature_initial_K"]),
            "doppler_temperature_uK": doppler_K * 1e6,
            "mot_evaluation_duration_s": mp["t_max_s"],
            "mot_final_numeric_atoms": float(n_numeric[-1]),
            "mot_final_analytic_atoms": float(n_analytic[-1]),
            "temperature_evaluation_duration_ms": tp["t_max_ms"],
            "temperature_final_uK": float(temperatures[-1] * 1e6),
            "mot_normalized_max_error": mot_error,
            "assumptions": [
                "MOT 速率方程忽略密度相关损失、光助碰撞和多能级结构",
                "温度弛豫的 T_eq 与 tau_c 为现象学输入",
                "温度与装载概率之间无推导关系",
            ],
            "interface": "现象学接口；温度与装载概率之间无推导关系",
        },
        "tweezer": {
            **tweezer_summary,
            "temperature_to_depth_ratio": cl["temperature_equilibrium_K"] / (tw["depth_mK"] * 1e-3),
            "harmonic_length_over_waist": trap.harmonic_length_m() / (tw["waist_um"] * 1e-6),
            "status": "双线量级预算；温度低于阱深不等于高保真捕获",
        },
        "loading": {
            **occupancy,
            "p_load": models["loading"]["p_load"],
            "seed": seed,
            "demo_input": 1,
            "initial_zone": "reservoir",
            "gate_zone_filled_by": "L3_rearrangement",
        },
        "rydberg": {
            "state": ry_cfg["state"],
            "omega_rabi_Hz": omega_Hz,
            "omega_rabi_rad_s": 2 * np.pi * omega_Hz,
            "c6_GHz_um6": c6_arc,
            "c6_anchor_GHz_um6": c6_anchor,
            "c6_theta_deg": float(np.rad2deg(arc_record["config"]["theta"])),
            "arc_config": arc_record["config"],
            "arc_fit": arc_record.get("fit"),
            "c6_fit_range_um": assessment["c6_fit_range_um"] if assessment else [2.0, 8.0],
            "c6_status": assessment["c6_status"] if assessment else "candidate_not_converged",
            "arc_local_fit": assessment["c6_fit"] if assessment else None,
            "basis_convergence": assessment["basis_convergence"] if assessment else {"status": "pending"},
            "direct_blockade": assessment["direct_blockade"] if assessment else [],
            "gate_pair_distance_um": pair_distance,
            "gate_v_over_omega_ARC": float(rydberg.v_over_omega(pair_distance, c6_arc, omega_Hz)),
            "reservoir_v_over_omega_ARC": float(rydberg.v_over_omega(reservoir.spacing_um, c6_arc, omega_Hz)),
            "blockade_radius_um": float(rydberg.blockade_radius_um(c6_arc, omega_Hz)),
            "strong_blockade_threshold": ry_model["strong_blockade_threshold"],
            "validation": "physical_validation_pending",
        },
        "missing_sources": missing_sources,
    }
    (out / "preparation.json").write_text(json.dumps(preparation, indent=2, ensure_ascii=False), encoding="utf-8")
    write_parameters(out / "parameters.csv", machine, models, level_rows, tweezer_summary, c6_anchor)

    if runtime["save_plots"]:
        make_plots(out)

    extremes = {p: sum(r["occupied"] for r in loading.load_zone(reservoir, p, seed)) for p in (0.0, 1.0)}
    all_zones = loading.load_config([reservoir, gate], 1.0, seed)
    all_ids = [r["atom_id"] for r in all_zones]
    checks = {
        "levels_match_reference": {"pass": max(r["relative_deviation"] for r in level_rows) < 1e-2,
                                    "max_relative_deviation": max(r["relative_deviation"] for r in level_rows)},
        "mot_matches_analytic": {"pass": mot_error <= mp["normalized_error_threshold"],
                                  "normalized_max_error": mot_error, "threshold": mp["normalized_error_threshold"]},
        "loading_p0_p1_limits": {"pass": extremes[0.0] == 0 and extremes[1.0] == reservoir.rows * reservoir.cols,
                                  "observed": extremes},
        "seed_reproducible": {"pass": loading.load_zone(reservoir, models["loading"]["p_load"], seed) == loading.load_zone(reservoir, models["loading"]["p_load"], seed)},
        "atom_id_unique_across_zones": {"pass": len(all_ids) == len(set(all_ids)), "count": len(all_ids)},
        "single_trial_resource_check": {"pass": occupancy["resource_sufficient"] == (occupancy["n_atoms"] >= models["loading"]["target_needed_atoms"]),
                                         "n_atoms": occupancy["n_atoms"], "resource_sufficient": occupancy["resource_sufficient"]},
        "pair_coordinates_match_gate_zone": {"pass": math.isclose(pair_distance, gate.spacing_um, rel_tol=1e-12),
                                              "distance_um": pair_distance},
        "tweezers_do_not_overlap": {"pass": 2 * tw["waist_um"] < gate.spacing_um},
        "temperature_above_doppler_limit": {"pass": cl["temperature_equilibrium_K"] >= doppler_K},
        "arc_real_geometry_record": {"pass": arc_record["tag"] == "theta90" and math.isclose(preparation["rydberg"]["c6_theta_deg"], 90.0) and c6_matches},
        "arc_fit_evidence_complete": {
            "pass": bool(arc_record.get("fit")) and all((out / name).is_file() for name in arc_record.get("artifacts", []))
                    and arc_data.get("elapsed_s", 0) >= max(arc_data.get("per_angle_elapsed_s", {"missing": 0}).values()),
            "n_artifacts": len(arc_record.get("artifacts", [])),
        },
    }
    passed = all(check["pass"] for check in checks.values())
    warnings = []
    if assessment is None or assessment["c6_status"] != "numerically_converged_within_10pct":
        warnings.append({"code": "arc_basis_convergence_pending",
                         "message": "ARC 基组收敛性尚未通过，C6 仍是待复核候选值。"})
    if arc_record.get("fit") and arc_record["fit"]["min_pair_state_weight"] < 0.99:
        warnings.append({
            "code": "arc_full_range_state_mixing",
            "message": "原始 2–8 μm 全程拟合存在明显混合，已不再作为默认值；当前采用局部拟合并优先交接直接失谐。" if assessment else "2–8 μm 全程拟合包含明显配对态混合；C6 不得当作已验证的纯 R^-6 常数。",
            "min_pair_state_weight": arc_record["fit"]["min_pair_state_weight"],
            "rms_residual_GHz": arc_record["fit"]["rms_residual_GHz"],
        })
    direct_gate = next((item for item in preparation["rydberg"]["direct_blockade"] if item["R_um"] == 3.6), None)
    direct_reservoir = next((item for item in preparation["rydberg"]["direct_blockade"] if item["R_um"] == 6.0), None)
    report = {
        "schema": "neutral_atom/layer-report-v1",
        "layer": "L2",
        "week": 1,
        "run_id": args.run_id,
        "status": ("passed_with_warnings" if warnings else "passed") if passed else "failed",
        "validation": "physical_validation_pending",
        "checks": checks,
        "key_results": {
            "power_per_tweezer_mW": tweezer_summary["power_per_tweezer_mW"],
            "initial_stub_atoms": occupancy["n_atoms"],
            "c6_ARC_theta90_GHz_um6": c6_arc,
            "gate_v_over_omega_ARC": preparation["rydberg"]["gate_v_over_omega_ARC"],
            "reservoir_v_over_omega_ARC": preparation["rydberg"]["reservoir_v_over_omega_ARC"],
            "gate_v_over_omega_ARC_direct": direct_gate["v_over_omega"] if direct_gate else None,
            "reservoir_v_over_omega_ARC_direct": direct_reservoir["v_over_omega"] if direct_reservoir else None,
        },
        "limitations": preparation["missing_sources"],
        "warnings": warnings,
    }
    common.finish_run(out, t0, report)
    if not passed:
        raise RuntimeError("第一周数值验收未通过；结果保留在 %s，未导出选定结果" % out)
    export_results(out, ROOT / runtime["export_dir"], ROOT / runtime["parameter_table"])
    print("L2 week1 %s: %s" % (report["status"].upper(), out))
    print("MOT error = %.3e; tweezer power = %.4f mW; gate V/Omega = %.2f; 6um V/Omega = %.2f"
          % (mot_error, tweezer_summary["power_per_tweezer_mW"],
             preparation["rydberg"]["gate_v_over_omega_ARC"],
             preparation["rydberg"]["reservoir_v_over_omega_ARC"]))
    if direct_gate and direct_reservoir:
        print("ARC direct: gate V/Omega = %.2f; 6um V/Omega = %.2f"
              % (direct_gate["v_over_omega"], direct_reservoir["v_over_omega"]))


if __name__ == "__main__":
    main()
