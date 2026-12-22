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
    assert first["bell"]["thermal_sampling_denominator"] == "initially_bound_pairs_only"


def test_foundation_schemas_cover_week2_d_bell_transport_and_mapping():
    from pathlib import Path
    from neutral_atom.io import check

    root = Path(__file__).resolve().parents[1]
    for cfg in sorted((root / "configs/week2").glob("d_*.json")):
        wrapper = read(cfg)
        check("d_bell", wrapper["d_bell"])
    check("d_transport", read(root / "configs/knobs/d_transport.json"))
    check("mapping", read(root / "results/week2/d_handoff/ce/L4/mapping.json"))


def test_extended_noise_analytic_limits_and_monotonicity(tmp_path):
    from pathlib import Path
    from neutral_atom.qec import compare_extended
    from neutral_atom.qec_mapping import (
        build_extended_noise,
        camera_readout_flip_rate,
        raman_single_qubit_error,
    )

    root = Path(__file__).resolve().parents[1]
    mapping = read(root / "results/week2/d_handoff/ce/L4/mapping.json")
    cam = read(root / "results/week2/d_handoff/ce/report.json")["camera"]

    # Analytic 1Q Raman angle error: delta = pi/2 => sin^2(pi/4) = 0.5
    optics = {"events": [{"event_id": "h0", "kind": "h", "atom_ids": ["a0"],
                          "sites": {"a0": {"angle_rad": math.pi}}}]}
    assert raman_single_qubit_error(optics)["probability"] == pytest.approx(0.5)

    # Analytic readout flip rate: 100 frames of 00 misclassified as 11 => 200 / 200 = 1.0
    perfect_cam = {"calibration_counts": [[10, 0, 0, 0], [0, 10, 0, 0], [0, 0, 10, 0], [0, 0, 0, 10]]}
    assert camera_readout_flip_rate(perfect_cam)["probability"] == 0.0
    real_flip = camera_readout_flip_rate(cam)["probability"]
    assert 0.0 < real_flip < 0.2

    # Zero-noise limit under extended Stim circuit must produce zero errors.
    zero_noise = build_extended_noise(mapping, optics=optics, camera=cam, loss_mode="depolarize_bound",
                                      gate_scale=0.0, single_qubit_scale=0.0, readout_scale=0.0)
    assert zero_noise["cx_total_error_probability"] == 0.0
    assert zero_noise["single_qubit_y_error"] == 0.0
    assert zero_noise["readout_flip_probability"] == 0.0
    zero_cmp = compare_extended(tmp_path, {"rounds": 3, "idle_flip_rate_hz": 0.0},
                                {"round_time_s": 2e-5}, {"shots": 1000, "seed": 42}, zero_noise)
    assert all(r["errors"] == 0 for b in zero_cmp["bases"].values() for r in b.values())

    # Leakage depolarizing bound strictly increases total 2Q error over conditional baseline.
    base_ext = build_extended_noise(mapping, loss_mode="none")
    bound_ext = build_extended_noise(mapping, loss_mode="depolarize_bound")
    assert bound_ext["model_status"] == "phenomenological_loss_bound"
    assert bound_ext["cx_total_error_probability"] > base_ext["cx_total_error_probability"]
    assert bound_ext["cx_total_error_probability"] <= 1.0

    # High-noise extended comparison yields strictly higher logical error than pure CZ baseline.
    noisy_ext = build_extended_noise(mapping, optics=optics, camera=cam, loss_mode="depolarize_bound",
                                     gate_scale=1.0, single_qubit_scale=0.05, readout_scale=1.0)
    base_cmp = compare_extended(None, {"rounds": 3, "idle_flip_rate_hz": 40.0},
                                {"round_time_s": 2e-5}, {"shots": 4000, "seed": 99}, base_ext)
    full_cmp = compare_extended(None, {"rounds": 3, "idle_flip_rate_hz": 40.0},
                                {"round_time_s": 2e-5}, {"shots": 4000, "seed": 99}, noisy_ext)
    for basis in ("x", "z"):
        assert full_cmp["bases"][basis]["encoded"]["rate"] > base_cmp["bases"][basis]["encoded"]["rate"]


def test_qec_threshold_scan_script_smoke(tmp_path):
    import importlib.util
    from pathlib import Path

    root = Path(__file__).resolve().parents[1]
    spec = importlib.util.spec_from_file_location("qec_threshold_scan", root / "scripts/qec_threshold_scan.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    out = tmp_path / "scan"
    summary = mod.run_scan(root / "results/week1/l4_gates", out, [0.0, 1.0], shots=256, seed=7, plot=True)
    assert summary["validation"] == "physical_validation_pending"
    assert (out / "qec_threshold_scan.csv").is_file()
    assert (out / "qec_threshold_scan.json").is_file()
    assert (out / "qec_threshold_scan.png").is_file()
    assert len(summary["rows"]) == 12
