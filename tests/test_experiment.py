import csv
from pathlib import Path

import numpy as np
import pytest
from jsonschema import ValidationError

from neutral_atom.camera import psf
from neutral_atom.experiment import dipole_trap, resolve
from neutral_atom.io import check, load, read, write
from neutral_atom.layers.l2_preparation.tweezer import GaussianTweezer
from neutral_atom.runner import execute

CONFIG = Path(__file__).resolve().parents[1]/"configs/experiment.json"


def test_scalar_power_roundtrip_and_scaling():
    data = load(CONFIG)
    reference = resolve(data)
    for b in data["geometry"]["beams"]:
        if b["id"] not in reference["traps"]:
            continue
        depth = dipole_trap(b)["depth_k"]
        assert GaussianTweezer(b["wavelength_m"],b["waist_m"],depth).scalar_power_W == pytest.approx(b["power_w"])
        assert dipole_trap(dict(b,waist_m=2*b["waist_m"]))["depth_k"] == pytest.approx(depth/4)
        assert dipole_trap(dict(b,power_w=.5*b["power_w"]))["depth_k"] == pytest.approx(depth/2)


def test_panel_validation():
    cfg = load(CONFIG)["experiment"]
    cfg["camera"]["qe"] = 1.2
    with pytest.raises(ValidationError):
        check("experiment",cfg)


def test_psf_pixel_integration():
    focused = psf([0,0],4e-7,.23,0)
    blurred = psf([0,0],4e-7,.23,13e-6)
    assert .90 < focused.sum() < 1
    assert blurred.max() < focused.max()
    np.testing.assert_allclose(focused,focused[::-1,::-1],atol=1e-12)
    np.testing.assert_allclose(psf([0,0],4e-7,.23,1e-12),focused,atol=1e-6)


def test_pixels_are_the_actual_decision_and_replay(tmp_path):
    a = tmp_path/"a"
    result = execute(CONFIG,a,True)
    cam = result["camera"]
    panel = read(a/"inputs/experiment.json")
    cfg = panel["camera"]
    data = np.load(a/"L5/camera.npz")
    assert cam["threshold_mode"] == "auto"
    assert data["training_e"].shape == (4,1024,2)
    for cutoff, key in [(cfg["threshold_e"],"manual_counts"),(cam["threshold_e"],"calibration_counts")]:
        labels = (data["validation_e"] >= cutoff) @ [2,1]
        np.testing.assert_array_equal([np.bincount(x,minlength=4) for x in labels],cam[key])
    thermal = np.load(a/"L4/raman_thermal.npz")
    np.testing.assert_array_equal(thermal["draw_indices"],np.load(a/"L4/thermal_channels.npz")["draw_indices"])
    assert thermal["angle_rad"].shape == (3,2048,2)
    assert np.all(thermal["angle_rad"].std(axis=1)>0)
    assert np.max(abs(thermal["xyz_m"][0]-thermal["xyz_m"][1]))>1e-10
    frames = data["raw_adu"]
    assert frames.dtype==np.uint16 and len(frames)==cam["frame_count"]>0
    with (a/"L5/attempts.csv").open() as f:
        rows = [r for r in csv.DictReader(f) if r["observed_z"]]
    assert list(data["attempt"]) == [int(r["attempt"]) for r in rows]
    raw = (frames.astype(float)-cfg["bias_adu"])/cfg["adu_per_e"]-cam["background_e_px"]
    decoded = raw.reshape(len(raw),-1) @ data["decoder"].T >= cam["threshold_e"]
    assert ["".join(map(str,b.astype(int))) for b in decoded] == [r["observed_z"] for r in rows]
    assert sum(result["bell"]["terminal_counts"].values())==20000
    assert np.array(cam["calibration_counts"]).sum()==2048
    execute(a/"inputs/bundle.json",tmp_path/"replay",True)
    np.testing.assert_array_equal(np.load(tmp_path/"replay/L5/camera.npz")["raw_adu"],frames)
    cfg.pop("auto_threshold")
    cfg["qe"] = .001
    write(tmp_path/"weak.json",panel)
    refs = {k:str(CONFIG.parent/v) for k,v in read(CONFIG).items()}
    write(tmp_path/"weak_bundle.json",dict(refs,experiment="weak.json"))
    weak = execute(tmp_path/"weak_bundle.json",tmp_path/"weak",True)
    assert weak["camera"]["threshold_e"] == cfg["threshold_e"]
    assert weak["camera"]["balanced_pair_accuracy"] < .3
    assert weak["camera"]["calibration_unresolved_states"]
    assert weak["bell"]["fidelity"] == result["bell"]["fidelity"]
    assert weak["bell"]["observed_z"] != result["bell"]["observed_z"]


def test_coil_and_power_are_independent():
    data = load(CONFIG)
    data["experiment"]["coil"]["current_a"] = 1.
    data["experiment"]["lasers"]["moving_aod"]["power_mw"] = 5
    power = resolve(data)
    assert [c["ampere_turns"] for c in data["geometry"]["coils"]] == [-40,40]
    assert power["traps"]["moving_aod"]["depth_k"] == pytest.approx(452.47e-6,rel=.001)
    assert power["traps"]["static_slm"]["depth_k"] == pytest.approx(703.38e-6,rel=.001)


def test_threshold_search_matches_grid():
    from neutral_atom.camera import fit_threshold
    rng = np.random.default_rng(17)
    truth = np.array([[0,0],[0,1],[1,0],[1,1]])[:,None,:]
    a = np.round(rng.normal(3*truth,2,(4,60,2)),1)
    grid = np.arange(1,151)/10
    def score(t):
        return np.all((a>=t)==truth,axis=-1).sum()
    assert score(fit_threshold(a,7)) == max(map(score,grid))


def test_correlated_pulses_and_leakage():
    from neutral_atom.bell import evolve
    from neutral_atom.optics import raman_operators
    ids = ["a0","a1"]
    events = [dict(kind="h",event_id="first",atom_ids=["a0"]),
              dict(kind="cz",event_id="gate"),
              dict(kind="h",event_id="last",atom_ids=["a1"])]
    angles = {"first":np.array([[.4,.2],[1.5,.1]]),"last":np.array([[.1,1.2],[.3,.8]])}
    ops = raman_operators(dict(events=events),ids,angles)
    blocks = np.array([np.diag([1.,1.,1.,-.7]),np.diag([.2,.4,.3,-.5])])
    rho, stats = evolve(events,ids,0,logical_block=blocks,pulses=ops)
    expected = np.zeros((4,4))
    for j, block in enumerate(blocks):
        for e in events:
            if e["kind"]=="h":
                e["sites"] = {i:dict(angle_rad=a) for i,a in zip(ids,angles[e["event_id"]][j])}
        single = raman_operators(dict(events=events),ids)
        psi = single["last"] @ block @ single["first"][:,0]
        expected += np.outer(psi,psi)/2
    np.testing.assert_allclose(rho*stats["logical_survival"],expected,atol=1e-14)
