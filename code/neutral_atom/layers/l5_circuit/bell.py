"""理想 Bell 验证。基序固定为 |q0 q1> = [00, 01, 10, 11]。

q0 是左侧（高位）比特，CNOT 的控制为 q0、目标为 q1。
采用列向量，矩阵左乘；调用顺序与物理时间顺序相同。
"""

import numpy as np

BASIS = ["00", "01", "10", "11"]
H = np.array([[1, 1], [1, -1]], dtype=complex) / np.sqrt(2)
I = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.diag([1, -1]).astype(complex)
CZ = np.diag([1, 1, 1, -1]).astype(complex)
CONTROL_H = np.kron(H, I)
TARGET_H = np.kron(I, H)


def cnot_from_cz():
    """先 H(q1)，再 CZ(q0,q1)，最后 H(q1)。"""
    return TARGET_H @ CZ @ TARGET_H


def pack_complex(array):
    """JSON 不支持复数，实部和虚部分开保存，形状不变。"""
    array = np.asarray(array, dtype=complex)
    return {"real": array.real.tolist(), "imag": array.imag.tolist()}


def prepare_ideal_bell(*, phase_rad=None, before_first_h=False):
    """返回最终态与逐步态记录，不读写文件，不静默重新归一化。"""
    state = np.array([1, 0, 0, 0], dtype=complex)
    steps = [{"index": 0, "operation": "initialize |00>", "statevector": pack_complex(state)}]
    operations = [
        ("H(q0)", CONTROL_H),
        ("H(q1) [CNOT part 1/3]", TARGET_H),
        ("CZ(q0,q1) [CNOT part 2/3]", CZ),
        ("H(q1) [CNOT part 3/3]", TARGET_H),
    ]
    if phase_rad is not None:
        if not np.isfinite(phase_rad):
            raise ValueError("测试相位必须为有限弧度数")
        phase_gate = np.kron(np.diag([1, np.exp(1j * phase_rad)]), I)
        operations.insert(0 if before_first_h else 1, ("phase(q0) [fixture]", phase_gate))
    for index, (label, operator) in enumerate(operations, start=1):
        state = operator @ state
        steps.append({"index": index, "operation": label, "statevector": pack_complex(state)})
    return state, steps


def diagnose_density_matrix(density):
    """计算逻辑两比特密度矩阵的精确期望值；不含损失或读出模型。

    拒绝未归一化输入，避免把泄漏/丢失后的次归一化结果悄悄改成条件态。
    B 后续可提供满足同一基序的逻辑态，但含损失时需与 E 先定义统计口径。
    """
    density = np.asarray(density, dtype=complex)
    if density.shape != (4, 4) or not np.all(np.isfinite(density)):
        raise ValueError("density 必须是有限元素的 4×4 复矩阵")
    if not np.allclose(density, density.conj().T, atol=1e-10, rtol=0):
        raise ValueError("density 必须满足 Hermitian 条件")
    if not np.isclose(np.trace(density), 1, atol=1e-10, rtol=0):
        raise ValueError("density 的迹必须为 1；不能自动归一化隐藏损失")
    eigenvalues = np.linalg.eigvalsh(density)
    if eigenvalues.min() < -1e-10:
        raise ValueError("density 必须是半正定矩阵")
    target = np.array([1, 0, 0, 1], dtype=complex) / np.sqrt(2)
    x_rotation = np.kron(H, H)
    density_x = x_rotation @ density @ x_rotation.conj().T
    return {
        "probabilities_z": np.diag(density).real.tolist(),
        "probabilities_x": np.diag(density_x).real.tolist(),
        "phi_plus_fidelity": float(np.vdot(target, density @ target).real),
        "xx": float(np.trace(density @ np.kron(X, X)).real),
        "yy": float(np.trace(density @ np.kron(Y, Y)).real),
        "zz": float(np.trace(density @ np.kron(Z, Z)).real),
        "coherence_00_11": pack_complex(density[0, 3]),
        "trace": float(np.trace(density).real),
        "purity": float(np.trace(density @ density).real),
        "minimum_eigenvalue": float(eigenvalues.min()),
    }


def build_bell_report():
    """生成理想线路和经典混合对照的可序列化报告。"""
    state, steps = prepare_ideal_bell()
    density = np.outer(state, state.conj())
    # 数学对照：00/11 各半但没有相干性，不代表任何已标定的噪声通道。
    mixture = np.diag([0.5, 0, 0, 0.5]).astype(complex)
    diagnostics = diagnose_density_matrix(density)
    phase_controls = {}
    for name, phase, before_h in (("zero_after_first_h", 0., False),
                                  ("pi_after_first_h", np.pi, False),
                                  ("pi_before_first_h", np.pi, True)):
        phase_state, phase_steps = prepare_ideal_bell(phase_rad=phase, before_first_h=before_h)
        phase_controls[name] = {
            "phase_rad": phase, "steps": phase_steps,
            "diagnostics": diagnose_density_matrix(np.outer(phase_state, phase_state.conj())),
        }
    checks = {
        "state_norm_is_one": bool(np.isclose(np.vdot(state, state).real, 1, atol=1e-10, rtol=0)),
        "bell_fidelity_is_one": bool(np.isclose(diagnostics["phi_plus_fidelity"], 1, atol=1e-10, rtol=0)),
        "xx_is_one": bool(np.isclose(diagnostics["xx"], 1, atol=1e-10, rtol=0)),
        "yy_is_minus_one": bool(np.isclose(diagnostics["yy"], -1, atol=1e-10, rtol=0)),
        "zz_is_one": bool(np.isclose(diagnostics["zz"], 1, atol=1e-10, rtol=0)),
    }
    for name, expected in (("zero_after_first_h", (1, 1, 1)),
                           ("pi_after_first_h", (-1, 1, 0)),
                           ("pi_before_first_h", (1, 1, 1))):
        diag = phase_controls[name]["diagnostics"]
        checks[name] = bool(np.allclose([diag["xx"], diag["zz"], diag["phi_plus_fidelity"]],
                                        expected, atol=1e-10, rtol=0))
    return {
        "schema_version": "d_bell_prototype_v0.1",
        "input_kind": "ideal_reference",
        "validation": "physical_validation_pending",
        "basis_order": BASIS,
        "qubit_order": "|q0 q1>; q0 is the most significant bit",
        "initial_state": "|00>",
        "target_state": "(|00> + |11>)/sqrt(2)",
        "circuit": ["H(q0)", "CNOT(control=q0,target=q1)"],
        "cnot_decomposition": ["H(q1)", "CZ(q0,q1)", "H(q1)"],
        "gate_model": "ideal_unitary",
        "measurement_model": "exact_Born_probabilities_without_readout_errors",
        "shot_count": None,
        "statevector": pack_complex(state),
        "density_matrix": pack_complex(density),
        "diagnostics": diagnostics,
        "steps": steps,
        "phase_controls": phase_controls,
        "classical_mixture_reference": {
            "description": "0.5 |00><00| + 0.5 |11><11|; mathematical counterexample only",
            "density_matrix": pack_complex(mixture),
            "diagnostics": diagnose_density_matrix(mixture),
        },
        "checks": checks,
        "ideal_reference_passed": all(checks.values()),
        "physical_metrics": {"gate_duration_us": None, "loss_probability": None,
                             "readout_error_probability": None, "end_to_end_success_probability": None},
        "missing_sources": ["physical_gate_evolution", "transport_state", "atom_loss", "readout_model"],
        "assumptions": [
            "Exactly two logical qubits; no leakage or loss state in this ideal reference.",
            "H and CZ are ideal unitaries, not Hamiltonian/pulse simulation results from B.",
            "No connection to the L3 geometric prototype or physical event timing yet.",
            "Exact state diagnostics; no experimental shots or statistical confidence intervals.",
            "The classical mixture illustrates missing coherence, not a calibrated noise model.",
        ],
    }
