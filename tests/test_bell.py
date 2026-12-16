"""用解析态、CNOT 真值表和无相干反例验证 Bell 线路。"""

import json
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
from neutral_atom.layers.l5_circuit.bell import (
    build_bell_report, cnot_from_cz, diagnose_density_matrix,
    pack_complex, prepare_ideal_bell,
)


class BellTests(unittest.TestCase):
    def test_cnot_basis_action_and_unitarity(self):
        gate = cnot_from_cz()
        basis = np.eye(4, dtype=complex)
        # 独立真值表：00->00, 01->01, 10->11, 11->10。
        for source, destination in enumerate([0, 1, 3, 2]):
            np.testing.assert_allclose(gate @ basis[:, source], basis[:, destination], atol=1e-12)
        np.testing.assert_allclose(gate.conj().T @ gate, np.eye(4), atol=1e-12)

    def test_bell_matches_analytic_target_and_all_steps_preserve_norm(self):
        state, steps = prepare_ideal_bell()
        target = np.array([1, 0, 0, 1]) / np.sqrt(2)
        np.testing.assert_allclose(state, target, atol=1e-12)
        self.assertEqual(len(steps), 5)
        for step in steps:
            snapshot = np.asarray(step["statevector"]["real"]) + 1j * np.asarray(step["statevector"]["imag"])
            self.assertAlmostEqual(float(np.vdot(snapshot, snapshot).real), 1)

    def test_bell_diagnostics(self):
        report = build_bell_report()
        diagnostics = report["diagnostics"]
        np.testing.assert_allclose(diagnostics["probabilities_z"], [0.5, 0, 0, 0.5], atol=1e-12)
        np.testing.assert_allclose(diagnostics["probabilities_x"], [0.5, 0, 0, 0.5], atol=1e-12)
        for key, expected in [("phi_plus_fidelity", 1), ("xx", 1), ("yy", -1), ("zz", 1), ("purity", 1)]:
            self.assertAlmostEqual(diagnostics[key], expected)
        self.assertTrue(report["ideal_reference_passed"])
        self.assertIsNone(report["physical_metrics"]["end_to_end_success_probability"])

    def test_classical_mixture_same_z_probabilities_but_no_coherence(self):
        report = build_bell_report()
        reference = report["classical_mixture_reference"]["diagnostics"]
        np.testing.assert_allclose(reference["probabilities_z"], report["diagnostics"]["probabilities_z"], atol=1e-12)
        np.testing.assert_allclose(reference["probabilities_x"], [0.25] * 4, atol=1e-12)
        self.assertAlmostEqual(reference["phi_plus_fidelity"], 0.5)
        self.assertAlmostEqual(reference["xx"], 0)
        self.assertAlmostEqual(reference["purity"], 0.5)
        self.assertEqual(reference["coherence_00_11"], {"real": 0.0, "imag": 0.0})

    def test_wrong_relative_phase_is_detected(self):
        phi_minus = np.array([1, 0, 0, -1], dtype=complex) / np.sqrt(2)
        diagnostics = diagnose_density_matrix(np.outer(phi_minus, phi_minus.conj()))
        np.testing.assert_allclose(diagnostics["probabilities_z"], [0.5, 0, 0, 0.5], atol=1e-12)
        self.assertAlmostEqual(diagnostics["phi_plus_fidelity"], 0)
        self.assertAlmostEqual(diagnostics["xx"], -1)

    def test_phase_fixture_checks_the_actual_insertion_point(self):
        report = build_bell_report()
        for name, operation_index, expected in (
            ("zero_after_first_h", 2, (1, 1, 1)),
            ("pi_after_first_h", 2, (-1, 1, 0)),
            ("pi_before_first_h", 1, (1, 1, 1)),
        ):
            with self.subTest(control=name):
                control = report["phase_controls"][name]
                self.assertEqual(control["steps"][operation_index]["operation"], "phase(q0) [fixture]")
                diagnostics = control["diagnostics"]
                np.testing.assert_allclose(
                    [diagnostics[k] for k in ("xx", "zz", "phi_plus_fidelity")], expected, atol=1e-12,
                )
                self.assertTrue(report["checks"][name])

    def test_x_probabilities_agree_with_xx_expectation(self):
        state = np.array([1, 2j, 3, -4j], dtype=complex) / np.sqrt(30)
        diagnostics = diagnose_density_matrix(np.outer(state, state.conj()))
        pp, pm, mp, mm = diagnostics["probabilities_x"]
        self.assertAlmostEqual(pp - pm - mp + mm, diagnostics["xx"])

    def test_json_preserves_imaginary_parts(self):
        state = np.array([1, 0, 0, 1j]) / np.sqrt(2)
        density = np.outer(state, state.conj())
        packed = json.loads(json.dumps(pack_complex(density), allow_nan=False))
        restored = np.asarray(packed["real"]) + 1j * np.asarray(packed["imag"])
        np.testing.assert_allclose(restored, density, atol=1e-12)
        diagnostics = diagnose_density_matrix(restored)
        self.assertAlmostEqual(diagnostics["coherence_00_11"]["imag"], -0.5)
        # 整份运行报告也必须可被标准 JSON 无损表达。
        json.dumps(build_bell_report(), allow_nan=False)

    def test_invalid_density_is_rejected_without_renormalizing(self):
        non_hermitian = np.eye(4, dtype=complex) / 4
        non_hermitian[0, 1] = 0.1j
        invalid = [np.eye(2) / 2, np.eye(4) / 8, np.diag([1.1, -0.1, 0, 0]),
                   non_hermitian, np.full((4, 4), np.nan)]
        for density in invalid:
            with self.subTest(density=density), self.assertRaises(ValueError):
                diagnose_density_matrix(density)


if __name__ == "__main__":
    unittest.main()
