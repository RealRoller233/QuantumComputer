"""Rb 70S1/2 里德堡阻塞参数：锚定标定 + ARC 独立计算。

两条互相独立的路径：
  A. 锚定标定（演示标定）：用参考工作点 R=3.6 um 时 V/Omega=34 反推 C6，再按 R^-6 外推。
  B. ARC 独立计算：用 ARC（Alkali Rydberg Calculator）的配对态相互作用直接算 C6。

两条路径结果一致，间距结论才算定稿；不一致时以 ARC 为准并回写参数台账。
"""
import numpy as np

# 参考工作点（课程参考演示采用）
ANCHOR_R_UM = 3.6
ANCHOR_V_OVER_OMEGA = 34.0
ANCHOR_OMEGA_HZ = 4.51e6  # 双光子拉比频率 Omega/2pi


def implied_c6_GHz_um6(anchor_R_um=ANCHOR_R_UM,
                       anchor_v_over_omega=ANCHOR_V_OVER_OMEGA,
                       omega_hz=ANCHOR_OMEGA_HZ) -> float:
    """由参考工作点反推的 C6/h，单位 GHz*um^6。

    V/Omega = C6_h / (R^6 * Omega_h)，其中 C6_h=C6/h、Omega_h=Omega/2pi。
    """
    return (anchor_v_over_omega * anchor_R_um**6 * omega_hz) / 1e9


def v_over_omega(R_um, c6_GHz_um6, omega_hz=ANCHOR_OMEGA_HZ):
    """阻塞强度 V/Omega（无量纲）。R 单位 um，C6/h 单位 GHz*um^6。"""
    R = np.asarray(R_um, dtype=float)
    return c6_GHz_um6 * 1e9 / (R**6 * omega_hz)


def blockade_radius_um(c6_GHz_um6, omega_hz=ANCHOR_OMEGA_HZ):
    """V/Omega = 1 对应的距离，即阻塞半径 R_b = (C6_h/Omega_h)^(1/6)。"""
    return (c6_GHz_um6 * 1e9 / omega_hz) ** (1 / 6)


def fit_c6_curve(r_um, detuning_GHz):
    """独立重拟合 |E|=C6/R^6+offset，返回拟合摘要与逐点拟合值。"""
    from scipy.optimize import curve_fit

    r = np.asarray(r_um, dtype=float)
    detuning = np.asarray(detuning_GHz, dtype=float)
    if r.ndim != 1 or detuning.shape != r.shape or len(r) < 3:
        raise ValueError("C6 拟合至少需要三个一维配对点")
    if np.any(r <= 0) or np.any(detuning <= 0) or not np.all(np.isfinite(detuning)):
        raise ValueError("C6 拟合要求距离与失谐均为有限正值")

    def log_model(radius, c6, offset):
        return np.log(c6 / radius**6 + offset)

    popt, pcov = curve_fit(log_model, r, np.log(detuning), [1, 0])
    fitted = popt[0] / r**6 + popt[1]
    residual = detuning - fitted
    summary = {
        "model": "abs_detuning_GHz = c6_GHz_um6 / R_um^6 + offset_GHz",
        "c6_GHz_um6": float(popt[0]),
        "offset_GHz": float(popt[1]),
        "c6_standard_error_GHz_um6": float(np.sqrt(pcov[0, 0])),
        "offset_standard_error_GHz": float(np.sqrt(pcov[1, 1])),
        "n_fit_points": len(r),
        "rms_residual_GHz": float(np.sqrt(np.mean(residual**2))),
        "max_abs_residual_GHz": float(np.max(np.abs(residual))),
        "max_abs_log_residual": float(np.max(np.abs(np.log(detuning) - np.log(fitted)))),
    }
    return summary, fitted


def c6_from_arc_with_diagnostics(n=70, theta=0.0, n_range=3, l_range=3, energy_delta_Hz=25e9,
                                 r_min_um=2.0, r_max_um=8.0, n_points=25, n_eigenvectors=200,
                                 export_base=None, r_grid_um=None):
    """计算 C6，并保存 ARC 原始能级/权重及独立拟合诊断。"""
    from importlib.metadata import version
    from pathlib import Path
    from arc import Rubidium87, PairStateInteractions

    atom = Rubidium87()
    calc = PairStateInteractions(atom, n, 0, 0.5, n, 0, 0.5, 0.5, 0.5)
    calc.defineBasis(theta, 0.0, n_range, l_range, energy_delta_Hz)
    r_grid = (np.linspace(r_min_um, r_max_um, n_points) if r_grid_um is None
              else np.asarray(r_grid_um, dtype=float))
    if r_grid.ndim != 1 or len(r_grid) < 3 or np.any(r_grid <= 0) or not np.all(np.isfinite(r_grid)):
        raise ValueError("ARC 距离网格至少需要三个有限正值")
    if np.min(r_grid) < r_min_um or np.max(r_grid) > r_max_um:
        raise ValueError("ARC 距离网格必须位于拟合区间内")
    calc.diagonalise(r_grid, n_eigenvectors)
    c6 = calc.getC6fromLevelDiagram(r_min_um, r_max_um)
    if isinstance(c6, (bool, np.bool_)) or not np.isfinite(c6) or c6 <= 0:
        raise RuntimeError("ARC 未能给出有限、正的 C6 拟合结果")

    fit_summary, fitted = fit_c6_curve(calc.fitX, np.exp(calc.fitY))
    if not np.isclose(fit_summary["c6_GHz_um6"], c6, rtol=1e-10, atol=0):
        raise RuntimeError("独立 C6 重拟合与 ARC 返回值不一致")
    arc_fit_difference = float(np.max(np.abs(np.log(fitted) - calc.fittedCurveY)))
    if arc_fit_difference > 1e-10:
        raise RuntimeError("独立拟合曲线与 ARC 拟合曲线不一致")

    rows = []
    for r, detuning, fit in zip(calc.fitX, np.exp(calc.fitY), fitted):
        r_index = int(np.argmin(np.abs(calc.r - r)))
        if not np.isclose(calc.r[r_index], r, rtol=0, atol=1e-12):
            raise RuntimeError("拟合点无法回溯到 ARC 距离网格")
        weights = np.abs(calc.highlight[r_index])
        eigenstate_index = int(np.argmax(weights))
        rows.append({
            "R_um": float(r),
            "detuning_GHz": float(detuning),
            "fitted_detuning_GHz": float(fit),
            "residual_GHz": float(detuning - fit),
            "pair_state_weight": float(weights[eigenstate_index]),
            "eigenstate_index": eigenstate_index,
        })
    fit_summary["min_pair_state_weight"] = min(row["pair_state_weight"] for row in rows)
    fit_summary["max_pair_state_weight"] = max(row["pair_state_weight"] for row in rows)
    fit_summary["arc_fit_log_curve_max_difference"] = arc_fit_difference

    raw_files = []
    if export_base is not None:
        export_base = Path(export_base)
        export_base.parent.mkdir(parents=True, exist_ok=True)
        calc.exportData(str(export_base))
        raw_files = [export_base.name + suffix for suffix in
                     ("_r.csv", "_energyLevels.csv", "_highlight.csv")]

    config = {
        "n": n,
        "l": 0,
        "j": 0.5,
        "m1": 0.5,
        "m2": 0.5,
        "theta": theta,
        "phi": 0.0,
        "n_range": n_range,
        "l_range": l_range,
        "energy_delta_Hz": energy_delta_Hz,
        "r_min_um": r_min_um,
        "r_max_um": r_max_um,
        "r_grid_um": [float(r) for r in r_grid],
        "n_points": len(r_grid),
        "n_eigenvectors_requested": n_eigenvectors,
        "n_eigenvectors_actual": calc.noOfEigenvectors,
        "basis_dimension": len(calc.basisStates),
        "min_state_contribution": 0.0,
        "arc_version": version("ARC-Alkali-Rydberg-Calculator"),
    }
    return float(c6), config, {"fit": fit_summary, "rows": rows, "raw_files": raw_files}


def c6_from_arc(n=70, theta=0.0, n_range=3, l_range=3, energy_delta_Hz=25e9,
                r_min_um=2.0, r_max_um=8.0, n_points=25, n_eigenvectors=200):
    """保留首周标量接口；完整证据由 c6_from_arc_with_diagnostics 提供。"""
    c6, config, _ = c6_from_arc_with_diagnostics(
        n, theta, n_range, l_range, energy_delta_Hz,
        r_min_um, r_max_um, n_points, n_eigenvectors)
    return c6, config
