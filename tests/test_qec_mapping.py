import math

import pytest

from neutral_atom.io import load, read, write
from neutral_atom.qec import memory
from neutral_atom.qec_mapping import self_checks, target_h
from neutral_atom.runner import execute
from test_foundation import BASE


def test_analytic_twirl_and_h_conjugation_controls():
    checks = self_checks()
    assert all(value < 1e-12 for value in checks.values())
    assert target_h("IX") == "IZ"
    assert target_h("IZ") == "IX"
    assert target_h("XI") == "XI"
    assert target_h("XY") == "XY"


def test_general_pauli_channel_matches_uniform_depolarizing_control(tmp_path):
    p = .004
    shots = 20000
    for basis in "xz":
        depol = tmp_path/("depol_"+basis)
        pauli = tmp_path/("pauli_"+basis)
        depol.mkdir()
        pauli.mkdir()
        expected = memory(depol,basis,3,shots,123,p,0)
        actual = memory(pauli,basis,3,shots,123,{"pauli2":[p/15]*15},0)
        assert expected["errors"] > 0 and actual["errors"] > 0
        pooled = (expected["errors"]+actual["errors"])/(2*shots)
        z = (expected["rate"]-actual["rate"])/math.sqrt(2*pooled*(1-pooled)/shots)
        assert abs(z) < 3


def test_physical_mapping_zero_noise_replay_and_exclusions(tmp_path):
    data = load(BASE.with_name("aod_bench.json"))
    data["precision"]["shots"] = 128
    data["transport"]["thermal"]["samples"] = 32
    data["output"]["plot"] = False
    for key,value in data.items():
        write(tmp_path/(key+".json"),value)
    config = tmp_path/"bundle.json"
    write(config,{key:key+".json" for key in data})
    first = execute(config,tmp_path/"first",True)
    second = execute(tmp_path/"first/inputs/bundle.json",tmp_path/"second",True)
    assert first["comparison"] == second["comparison"]
    assert first["bell"] == second["bell"]
    zero = read(tmp_path/"first/validation/zero_noise.json")
    assert all(row["errors"] == 0 for basis in zero["bases"].values() for row in basis.values())
    comparison = first["comparison"]
    assert comparison["duration_s"] == pytest.approx(60e-6)
    assert comparison["gate_noise_model"] == "conditional_independent_pauli_channel_2_after_cx"
    assert comparison["detector_error_model_approximate_disjoint_errors"] is True
    for basis in comparison["bases"].values():
        for row in basis.values():
            assert row["shots"] == 128
            assert len(row["wilson95"]) == 2
    mapping = read(tmp_path/"first/L4/mapping.json")
    assert mapping["validated"] is True
    assert mapping["conditional_on_no_leakage"] is True
    assert mapping["full_channel_mapped"] is False
    assert mapping["leakage_probability_excluded"] > 0
    assert mapping["cx_conditional_identity_probability"]+sum(mapping["cx_pauli_channel_2"]) == pytest.approx(1)
    assert "intermediate_state_scattering" in mapping["excluded"]
    assert "all leakage and its coherent amplitudes" in mapping["excluded"]
    assert first["qec_mapping"]["full_process_qec_status"] == "pending_loss_aware_channel_and_unknown_dissipation"
    assert "PAULI_CHANNEL_2" in (tmp_path/"first/L5/memory_x.stim").read_text()
    assert "PAULI_CHANNEL_2" not in (tmp_path/"first/validation/memory_x.stim").read_text()
