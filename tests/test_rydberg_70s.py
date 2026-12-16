from pathlib import Path

import numpy as np
import pytest

from neutral_atom.io import read
from neutral_atom.rydberg import LOGICAL
from neutral_atom.rydberg_70s import candidate_records, fit_candidate
from test_rydberg import independent_global_propagator

ROOT = Path(__file__).resolve().parents[1]
RESULT = ROOT/"results/week2/l4_70s_candidate"


def inputs():
    return (read(ROOT/"results/week1/l2_preparation/arc_assessment.json"),
            read(ROOT/"configs/machine/l2_preparation.json"),
            read(ROOT/"configs/machine/global_rydberg.json"))


def test_fit_is_deterministic_and_matches_saved_parameters():
    fit, _, _, _ = fit_candidate(*inputs())
    saved = read(RESULT/"fit.json")
    assert fit["interaction"] == saved["interaction"]
    for key in ("area_rad", "detuning_over_omega", "detuning_rad_s", "duration_s",
                "total_duration_s", "phase_jump_rad"):
        assert fit["pulse"][key] == pytest.approx(saved["pulse"][key], rel=1e-12, abs=1e-12)
    assert fit["pulse"]["local_phase_correction_rad"] == pytest.approx(
        saved["pulse"]["local_phase_correction_rad"], abs=1e-12)
    assert fit["optimizer"]["cost"] < 1e-15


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
        assert record == read(RESULT/(name+".json"))
