"""Tests for 6-logical-qubit (102-physical-atom) syndrome-coupled Shor-21 wired into
the real apparatuses implemented in this repository (RB5000 and 70S-CE).
"""
from __future__ import annotations

import json
from pathlib import Path

from neutral_atom.layers.l5_circuit.d_bell_run import execute as execute_d_bell
from neutral_atom.layers.l5_circuit.shor.apparatus_bridge import (
    choose_six_disjoint_patches,
    run_70s_ce_encoded_shor21,
    run_rb5000_encoded_shor21,
    run_upgraded_target_encoded_shor21,
)
from neutral_atom.layers.l5_circuit.shor.encoded_shor21 import (
    N_LOGICAL_SHOR21,
    PHYSICAL_BARE_FLOOR_SHOR21,
    ApparatusNoiseSpec,
    build_six_patch_stim_model,
    run_encoded_shor21_hybrid,
)
from neutral_atom.rb5000.physics import prepare as rb5000_prepare
from neutral_atom.rb5000.physics import rearrange as rb5000_rearrange
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
CE_REF = ROOT / "results/week2/d_handoff/ce"
RB5000_CFG = ROOT / "configs/machine/rb5000.json"
FT_TARGET_CFG = ROOT / "configs/upgraded/ft_shor21_target.json"
CE_SHOR21_CFG = ROOT / "configs/week2/d_70s_ce_shor21.json"


def test_six_patch_102_qubit_stim_circuit_distance_and_zero_noise():
    """Verify exact 102 physical qubits, d_eff=3 in both X/Z with cross-patch CNOT, and 0-noise exactness."""
    for basis in ("z", "x"):
        actual, _, _, _, n_cx, n_meas, d_eff = build_six_patch_stim_model(
            basis=basis,
            syndrome_rounds=3,
            cnot_targets=(1,),
            p_2q=0.002,
            pauli2=None,
            p_1q=0.0005,
            idle_p=0.001,
            decoder_ro_p=0.002,
            p_leak_per_2q=0.0,
            loss_handling="depolarize_bound",
            include_ro_in_actual=True,
        )
        assert actual.num_qubits == PHYSICAL_BARE_FLOOR_SHOR21 == 102
        assert actual.num_observables == N_LOGICAL_SHOR21 == 6
        assert d_eff == 3
        assert n_cx > 0 and n_meas > 0

    zero_spec = ApparatusNoiseSpec(
        label="zero_noise_validation",
        apparatus_kind="custom",
        p_2q=0.0,
        p_1q=0.0,
        idle_p_per_round=0.0,
        p_ro=0.0,
        syndrome_rounds=3,
    )
    res = run_encoded_shor21_hybrid(zero_spec, shots=120, seed=42)
    assert res["resource_accounting"]["physical_qubits_bare_floor"] == 102
    assert res["resource_accounting"]["exceeds_100_atom_target"] is True
    assert res["syndrome_decoding_stats"]["total_detector_events"] == 0
    assert res["syndrome_decoding_stats"]["encoded_round_any_logical_error_rate"]["successes"] == 0
    assert res["encoded_102q"]["max_statevector_norm_error"] < 1e-11
    assert sum(res["encoded_102q"]["terminal_counts"].values()) == 120
    assert sum(res["bare_6q"]["terminal_counts"].values()) == 120
    # Same-seed zero noise must match bare identically and recover 21 = 3 x 7 well above ~4% random baseline
    assert (
        res["encoded_102q"]["direct_factor_success_given_placement"]["successes"]
        == res["bare_6q"]["direct_factor_success_given_placement"]["successes"]
    )
    assert res["encoded_102q"]["direct_factor_success_given_placement"]["rate"] > 0.20


def test_pymatching_syndrome_decoding_actively_improves_shor21_recovery():
    """Verify PyMatching decoding genuinely alters 6-logical statevector evolution and improves 3x7 recovery."""
    # Sub-threshold physical gates with realistic inter-round idle where d=3 beats both raw 102q & bare 6q
    sub_spec = ApparatusNoiseSpec(
        label="subthreshold_coupled_test",
        apparatus_kind="custom",
        p_2q=0.001,
        p_1q=0.0002,
        idle_p_per_round=0.012,
        p_ro=0.002,
        syndrome_rounds=3,
    )
    res = run_encoded_shor21_hybrid(sub_spec, shots=300, seed=20261224)
    sd = res["syndrome_decoding_stats"]
    assert sd["total_detector_events"] > 0
    assert sd["encoded_round_any_logical_error_rate"]["rate"] < sd["bare_round_any_error_rate"]["rate"]
    enc_d = res["encoded_102q"]["direct_factor_success_given_placement"]["rate"]
    raw_d = res["raw_102q_no_decoder"]["direct_factor_success_given_placement"]["rate"]
    bare_d = res["bare_6q"]["direct_factor_success_given_placement"]["rate"]
    assert enc_d > raw_d
    assert enc_d > bare_d
    assert res["verdict"] == "MODEL_CONDITIONAL_ENCODED_SHOR_GAIN_PASS"


def test_rb5000_apparatus_physically_places_6_disjoint_patches_and_runs_encoded_shor21():
    """Verify real RB5000 loading/rearrangement places 102 distinct surviving atoms and runs Shor-21."""
    c = json.loads(RB5000_CFG.read_text(encoding="utf-8"))
    rng_a, rng_b = map(np.random.default_rng, np.random.SeedSequence([c["seed"], 0]).spawn(2))
    stages, _, single = rb5000_prepare(c, rng_a)
    _, state = rb5000_rearrange(c, single, stages[3]["temperature_uK"], rng_b)
    patches = choose_six_disjoint_patches(c, state["ids"], n_patches=6)
    assert patches is not None and len(patches) == 6
    all_sites = [s for p in patches for s in p["sites"]]
    all_atoms = [a for p in patches for a in p["atom_ids"]]
    assert len(set(all_sites)) == 102
    assert len(set(all_atoms)) == 102
    assert all(a >= 0 for a in all_atoms)

    rep = run_rb5000_encoded_shor21(n_apparatus_trials=2, shots_per_trial=30, seed=20261224)
    assert rep["apparatus"] == "rb5000"
    assert rep["validation"] == "physical_validation_pending"
    assert rep["apparatus_can_physically_host_102_atoms"] is True
    assert rep["resource_accounting"]["physical_qubits_bare_floor"] == 102
    assert rep["apparatus_summary"]["six_patch_intact_trials"] == 2
    assert sum(rep["encoded_102q"]["terminal_counts"].values()) == 60
    assert sum(rep["bare_6q"]["terminal_counts"].values()) == 60
    assert rep["syndrome_decoding_stats"]["total_detector_events"] > 0
    assert rep["syndrome_decoding_stats"]["total_photon_disagreements"] > 0


def test_70s_ce_apparatus_bridge_honestly_reports_site_deficit_and_no_gain():
    """Verify 70S-CE noise-coupled encoded Shor-21 flags 16 < 102 sites and NO_ENCODED_SHOR_GAIN."""
    rep = run_70s_ce_encoded_shor21(CE_REF, shots=80, seed=20261224)
    assert rep["apparatus"] == "70s_ce"
    assert rep["apparatus_can_physically_host_102_atoms"] is False
    assert rep["apparatus_summary"]["bench_sites_available"] == 16
    assert rep["apparatus_summary"]["site_deficit_for_102_atoms"] == 86
    assert rep["verdict"] == "NO_ENCODED_SHOR_GAIN"
    assert sum(rep["encoded_102q"]["terminal_counts"].values()) == 80
    assert sum(rep["bare_6q"]["terminal_counts"].values()) == 80


def test_d_bell_run_70s_ce_shor21_end_to_end(tmp_path: Path):
    """Verify configs/week2/d_70s_ce_shor21.json runs full L1-L5 70S-CE and writes L5/shor/ artifact."""
    # Override shots to 40 in a temp config pointing to the exact same 70S-CE inputs for fast CI
    cfg = json.loads(CE_SHOR21_CFG.read_text(encoding="utf-8"))
    cfg_dir = CE_SHOR21_CFG.parent
    d = cfg["d_bell"]
    d["reference"] = str((cfg_dir / d["reference"]).resolve())
    d["occupancy"] = str((cfg_dir / d["occupancy"]).resolve())
    d["transport"] = str((cfg_dir / d["transport"]).resolve())
    d["ce_experiment"] = str((cfg_dir / d["ce_experiment"]).resolve())
    for k in ("candidate", "direct", "spectra"):
        d["thermal_70s"][k] = str((cfg_dir / d["thermal_70s"][k]).resolve())
    d["shor21"]["shots"] = 40
    tmp_cfg = tmp_path / "d_70s_ce_shor21_fast.json"
    tmp_cfg.write_text(json.dumps(cfg), encoding="utf-8")

    out_dir = tmp_path / "ce_shor21_run"
    report = execute_d_bell(tmp_cfg, out_dir, validate=False)
    assert report["status"] == "completed"
    assert "shor21_encoded_6logical" in report
    s21 = report["shor21_encoded_6logical"]
    assert s21["physical_qubits_bare_floor"] == 102
    assert s21["apparatus_can_physically_host_102_atoms"] is False
    assert s21["verdict"] == "NO_ENCODED_SHOR_GAIN"
    artifact = out_dir / "L5/shor/apparatus_encoded_shor21.json"
    assert artifact.is_file()
    payload = json.loads(artifact.read_text(encoding="utf-8"))
    assert payload["apparatus"] == "70s_ce"
    assert payload["shots"] == 40


def test_upgraded_target_encoded_shor21_bridge():
    """Verify upgraded target envelope runs through the exact same 102q hybrid engine."""
    rep = run_upgraded_target_encoded_shor21(FT_TARGET_CFG, shots=60, seed=42)
    assert rep["apparatus"] == "upgraded_target"
    assert rep["is_target_assumption"] is True
    assert rep["resource_accounting"]["physical_qubits_bare_floor"] == 102
    assert sum(rep["encoded_102q"]["terminal_counts"].values()) == 60
