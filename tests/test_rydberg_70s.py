import copy
import hashlib
from pathlib import Path

import numpy as np
import pytest

from neutral_atom.io import read
from neutral_atom.rydberg import LOGICAL, expand_logical_correction
from neutral_atom.rydberg_70s import (candidate_records, fit_candidate, propagate_candidate,
                                      read_rows, thermal_candidate, thermal_candidate_from_paths,
                                      write_draws)
from test_rydberg import independent_global_propagator

ROOT = Path(__file__).resolve().parents[1]
RESULT = ROOT/"results/week2/l4_70s_candidate"
THERMAL_PACKET = ROOT/"results/week2/a_thermal_handoff"
THERMAL_RESULT = ROOT/"results/week2/l4_70s_thermal"
GEOMETRY = ROOT/"configs/machine/aod_bench_geometry.json"
REFERENCE_ARRIVAL = ROOT/"examples/foundation/arrival.json"


def inputs():
    return (read(ROOT/"results/week1/l2_preparation/arc_assessment.json"),
            read(ROOT/"configs/machine/l2_preparation.json"),
            read(ROOT/"configs/machine/global_rydberg.json"))


def assert_nested_close(actual, expected, *, path="snapshot", rel=1e-12, abs_tol=1e-12):
    if isinstance(actual, (float, np.floating)) and isinstance(expected, (float, np.floating)):
        assert float(actual) == pytest.approx(float(expected), rel=rel, abs=abs_tol), path
        return
    if isinstance(actual, (int, np.integer)) and not isinstance(actual, bool) and isinstance(expected, int) and not isinstance(expected, bool):
        assert int(actual) == expected, path
        return
    assert type(actual) is type(expected), path
    if isinstance(actual, dict):
        assert actual.keys() == expected.keys(), path
        for key in actual:
            assert_nested_close(actual[key], expected[key], path=f"{path}.{key}",
                                rel=rel, abs_tol=abs_tol)
    elif isinstance(actual, list):
        assert len(actual) == len(expected), path
        for index, (left, right) in enumerate(zip(actual, expected, strict=True)):
            assert_nested_close(left, right, path=f"{path}[{index}]", rel=rel, abs_tol=abs_tol)
    else:
        assert actual == expected, path


def test_fit_is_deterministic_and_matches_saved_parameters():
    fit, _, _, _ = fit_candidate(*inputs())
    repeat, _, _, _ = fit_candidate(*inputs())
    assert fit == repeat
    saved = read(RESULT/"fit.json")
    assert fit["interaction"] == saved["interaction"]
    # Least-squares near a ~1e-18 flat minimum can differ by ~1e-7 in detuning across BLAS platforms.
    for key in ("area_rad", "detuning_over_omega", "detuning_rad_s", "duration_s",
                "total_duration_s", "phase_jump_rad"):
        assert fit["pulse"][key] == pytest.approx(saved["pulse"][key], rel=1e-6, abs=1e-9)
    assert fit["pulse"]["local_phase_correction_rad"] == pytest.approx(
        saved["pulse"]["local_phase_correction_rad"], rel=1e-6, abs=1e-6)
    assert fit["optimizer"]["cost"] < 1e-15
    block = propagate_candidate(fit)[np.ix_(LOGICAL, LOGICAL)]
    assert np.max(np.abs(block - np.diag([1., 1., 1., -1.]))) < 2e-9


def test_candidate_matches_independent_dimensionful_expm():
    fit = read(RESULT/"fit.json")
    gate = read(RESULT/"rydberg_gate.json")
    pulse = fit["pulse"]
    omega = 2*np.pi*fit["omega_rabi_Hz"]
    interaction = 2*np.pi*fit["interaction"]["detuning_GHz"]*1e9
    full = independent_global_propagator(np.array([omega, omega]), interaction,
                                         np.full(2, pulse["detuning_rad_s"]),
                                         pulse["duration_s"], pulse["phase_jump_rad"])
    assert full.conj().T@full == pytest.approx(np.eye(9), abs=1e-12)
    correction = np.diag(np.exp(1j*np.asarray(pulse["local_phase_correction_rad"])))
    expanded = np.eye(9, dtype=complex)
    expanded[np.ix_(LOGICAL, LOGICAL)] = correction
    block = (expanded@full)[np.ix_(LOGICAL, LOGICAL)]
    saved = np.asarray(gate["logical_block_real"])+1j*np.asarray(gate["logical_block_imag"])
    assert block == pytest.approx(saved, abs=1e-12)
    assert gate["interaction_rad_s"] == pytest.approx(interaction, rel=1e-14)


def test_logical_block_and_leakage_channel_acceptance():
    gate = read(RESULT/"rydberg_gate.json")
    channel = read(RESULT/"gate_channel.json")
    block = np.asarray(gate["logical_block_real"])+1j*np.asarray(gate["logical_block_imag"])
    cz = np.diag([1., 1., 1., -1.])
    assert np.max(np.abs(block-cz)) < 2e-9
    assert gate["metrics"]["cz_process_overlap_including_leakage"] > 1-1e-8
    assert gate["metrics"]["mean_leakage_probability"] < 1e-8
    kraus = np.asarray(channel["nominal"]["kraus_real"])+1j*np.asarray(channel["nominal"]["kraus_imag"])
    assert kraus.shape == (9, 4)
    assert kraus.conj().T@kraus == pytest.approx(np.eye(4), abs=1e-12)
    assert kraus[LOGICAL] == pytest.approx(block, abs=1e-12)
    assert channel["four_by_four_trace_preserving"] is False
    assert channel["thermal"]["status"] == "not_modelled"
    assert gate["validation"] == channel["validation"] == "physical_validation_pending"


def test_regenerated_records_match_saved_candidate():
    fit = read(RESULT/"fit.json")
    for name, record in zip(("rydberg_gate", "gate_channel", "error_budget"), candidate_records(fit)):
        assert_nested_close(record, read(RESULT/(name+".json")), path=name)


def thermal_from_packet(fit):
    return thermal_candidate_from_paths(fit, THERMAL_PACKET,
                                        read(ROOT/"configs/machine/global_rydberg.json"),
                                        GEOMETRY, REFERENCE_ARRIVAL)


def test_thermal_nominal_center_zero_velocity_regression():
    fit = read(RESULT/"fit.json")
    handoff = read(THERMAL_PACKET/"inputs/bell_handoff.json")
    representative = {atom["atom_id"]: atom for atom in handoff["representative_atoms"]}
    draw = copy.deepcopy(handoff["draws"][0])
    for atom in draw["atoms"]:
        center = representative[atom["atom_id"]]["trap_center_xyz_m"]
        atom.update(xyz_m=center, velocity_m_s=[0., 0., 0.],
                    initially_bound=True, retained=True)
    handoff["draws"] = [draw]
    handoff["counts"] = dict(draws=1, initially_bound_pairs=1, retained_pairs=1)
    row = copy.deepcopy(read_rows(THERMAL_PACKET/"70S_by_draw.csv")[0])
    interaction = 2*np.pi*fit["interaction"]["detuning_GHz"]*1e9
    row.update(R_um="3.6", V1_over_hbar_rad_s=repr(interaction),
               V1_over_h_MHz=repr(interaction/(2*np.pi*1e6)))
    result = thermal_candidate(fit, handoff, [row], read_rows(THERMAL_PACKET/"70S_direct.csv"),
                               read(ROOT/"configs/machine/global_rydberg.json"),
                               read(GEOMETRY), read(REFERENCE_ARRIVAL))
    expected = propagate_candidate(fit)[:, LOGICAL]
    assert result["channels"].shape == (1, 9, 4)
    assert result["channels"][0] == pytest.approx(expected, abs=1e-12)
    assert result["summary"]["nominal_regression_max_error"] < 1e-12
    assert result["summary"]["rabi_relative_to_nominal_range"] == [[1., 1.], [1., 1.]]
    assert result["summary"]["residual_phase_consumed"] is False


def test_thermal_handoff_matches_saved_results(tmp_path):
    fit = read(RESULT/"fit.json")
    result = thermal_from_packet(fit)
    summary = result["summary"]
    assert_nested_close(summary, read(THERMAL_RESULT/"thermal_gate.json"), path="thermal.thermal_gate")
    assert_nested_close(result["physics"], read(THERMAL_RESULT/"rydberg_gate.json"), path="thermal.rydberg_gate")
    assert_nested_close(result["channel"], read(THERMAL_RESULT/"gate_channel.json"), path="thermal.gate_channel")
    assert_nested_close(result["budget"], read(THERMAL_RESULT/"error_budget.json"), path="thermal.error_budget")
    assert (summary["thermal_pairs"], summary["initially_bound_pairs"], summary["retained_pairs"],
            summary["initially_unbound_pairs"], summary["transport_loss_pairs"]) == (512, 487, 482, 25, 5)
    assert summary["channel_completeness_max_error"] < 1e-12
    assert summary["nominal_regression_max_error"] < 1e-12

    with np.load(THERMAL_RESULT/"thermal_channels.npz", allow_pickle=False) as saved:
        np.testing.assert_allclose(result["channels"], saved["kraus"], rtol=1e-12, atol=1e-12)
        assert np.array_equal(result["draw_indices"], saved["draw_indices"])
    completeness = result["channels"].conj().transpose(0, 2, 1)@result["channels"]
    assert completeness == pytest.approx(np.broadcast_to(np.eye(4), (482, 4, 4)), abs=1e-12)
    handoff = read(THERMAL_PACKET/"inputs/bell_handoff.json")
    retained = [draw["draw_id"] for draw in handoff["draws"]
                if all(atom["retained"] for atom in draw["atoms"])]
    assert result["draw_indices"].tolist() == retained

    write_draws(tmp_path/"thermal_by_draw.csv", result["rows"])
    regenerated_rows = read_rows(tmp_path/"thermal_by_draw.csv")
    saved_rows = read_rows(THERMAL_RESULT/"thermal_by_draw.csv")
    assert len(regenerated_rows) == len(saved_rows)
    for row_index, (got, exp) in enumerate(zip(regenerated_rows, saved_rows, strict=True)):
        assert got.keys() == exp.keys(), f"thermal_by_draw[{row_index}]"
        assert int(got["draw_id"]) == int(exp["draw_id"]), f"thermal_by_draw[{row_index}].draw_id"
        for col in got:
            if col != "draw_id":
                assert_nested_close(float(got[col]), float(exp[col]),
                                    path=f"thermal_by_draw[{row_index}].{col}")
    for key, value in summary["metrics"].items():
        assert np.mean([float(row[key]) for row in saved_rows]) == pytest.approx(value, rel=1e-12, abs=1e-12)

    first = result["rows"][0]
    pulse = fit["pulse"]
    full = independent_global_propagator(
        np.array([first["rabi_0_rad_s"], first["rabi_1_rad_s"]]), first["interaction_rad_s"],
        np.array([first["effective_detuning_0_rad_s"], first["effective_detuning_1_rad_s"]]),
        pulse["duration_s"], pulse["phase_jump_rad"])
    correction = np.diag(np.exp(1j*np.asarray(pulse["local_phase_correction_rad"])))
    expected = (expand_logical_correction(correction)@full)[:, LOGICAL]
    assert result["channels"][0] == pytest.approx(expected, abs=1e-12)

    manifest = read(THERMAL_RESULT/"manifest.json")
    for name, digest in manifest["outputs"].items():
        assert hashlib.sha256((THERMAL_RESULT/name).read_bytes()).hexdigest() == digest
