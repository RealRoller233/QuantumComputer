"""冷却与 MOT 装载的有效模型。

边界声明（重要）：
  * 数率方程 dN/dt = R - gamma*N 是**现象学模型**，忽略密度相关损失、光助碰撞、
    多能级结构；不与任何具体冷却光参数建立推导关系。
  * 温度弛豫 T(t) = T_eq + (T0 - T_eq)*exp(-t/tau_c) 同样是**现象学模型**，
    T_eq 与 tau_c 为输入参数，本模块不求解多能级激光冷却。
  * 冷却模型与装载概率之间**没有推导关系**，二者在报告中标注为"现象学接口"。
"""
import numpy as np
from scipy.integrate import solve_ivp


def mot_analytic(t, rate_s, loss_rate_s, n0=0.0):
    """dN/dt = R - gamma*N 的解析解；N_ss = R/gamma。"""
    t = np.asarray(t, dtype=float)
    n_ss = rate_s / loss_rate_s
    return n_ss + (n0 - n_ss) * np.exp(-loss_rate_s * t)


def mot_numeric(t_eval, rate_s, loss_rate_s, n0=0.0, rtol=1e-10, atol=1e-8):
    """同一方程的数值解，用于与解析解对照。"""
    def rhs(t, y):
        return [rate_s - loss_rate_s * y[0]]

    sol = solve_ivp(rhs, [t_eval[0], t_eval[-1]], [n0], t_eval=t_eval,
                    rtol=rtol, atol=atol, dense_output=True)
    return sol.y[0]


def mot_max_error(t_eval, rate_s, loss_rate_s, n0=0.0, rtol=1e-10, atol=1e-8):
    """归一化最大偏差：|N_num - N_ana| / N_ss 的最大值。"""
    num = mot_numeric(t_eval, rate_s, loss_rate_s, n0, rtol, atol)
    ana = mot_analytic(t_eval, rate_s, loss_rate_s, n0)
    n_ss = rate_s / loss_rate_s
    return float(np.max(np.abs(num - ana)) / n_ss)


def temperature(t, t0_K, t_eq_K, tau_c_s):
    """现象学温度弛豫模型。"""
    t = np.asarray(t, dtype=float)
    return t_eq_K + (t0_K - t_eq_K) * np.exp(-t / tau_c_s)


def cooling_summary(rate_s, loss_rate_s, t_eq_K, tau_c_s, t0_K):
    """制备阶段摘要：稳态原子数、时间常数、温度条件。"""
    return {
        "mot_steady_state_atoms": rate_s / loss_rate_s,
        "mot_time_constant_s": 1 / loss_rate_s,
        "mot_loading_rate_s": rate_s,
        "mot_loss_rate_s": loss_rate_s,
        "temperature_initial_K": t0_K,
        "temperature_equilibrium_K": t_eq_K,
        "temperature_tau_c_s": tau_c_s,
        "model_class": "phenomenological",
    }
