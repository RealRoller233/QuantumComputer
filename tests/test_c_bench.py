from pathlib import Path

import numpy as np
import pytest

from neutral_atom.fields import resolve_geometry
from neutral_atom.io import load, read
from neutral_atom.optics import bind_emitters
from neutral_atom.relay import trace_relay
from neutral_atom.runner import execute
from neutral_atom.transport import evaluate_transport

CONFIG = Path(__file__).resolve().parents[1]/"configs/c_bench.json"


@pytest.fixture
def bench():
    data = load(CONFIG)
    data["geometry"] = resolve_geometry(bind_emitters(data["geometry"], relay=True))
    return data


def test_collimated_relay_gain_and_sign(bench):
    g = bench["geometry"]
    config = bench["optics"]["relay"]
    path = trace_relay(g, config, config["offsets_hz"]["a1"])
    # Independent 4f magnification and Fourier-plane displacement, including the fold.
    assert path["waist_xyz_m"][0] == pytest.approx(3.4e-6, abs=1e-10)
    assert path["waist_m"] == pytest.approx(2e-6, rel=1e-4)
    assert all(s["margin_m"]>0 for s in path["surfaces"][1:])
    f1 = next(c for c in g["components"] if c["label"]=="Raman L1")
    f1["effective_focal_length_m"] *= 1.001
    defocused = trace_relay(g, config, config["offsets_hz"]["a1"])
    assert abs(defocused["waist_xyz_m"][2]) > 5e-6


@pytest.mark.parametrize("failure", ["clipped","frequency","order","mirror"])
def test_invalid_paths_rejected(bench,failure):
    g = bench["geometry"]
    config = bench["optics"]["relay"]
    parts = {c["label"]:c for c in g["components"]}
    if failure=="clipped":
        parts["Trapping objective"]["clear_radius_m"] = .0001
    elif failure=="frequency":
        config["max_offset_hz"] = 1.
    elif failure=="order":
        parts["Raman L1"]["xyz_m"][0] = -.18
    else:
        next(b for b in g["beams"] if b["id"]=="local_raman")["mirrors"][0]["radius_m"] = .004
    with pytest.raises(ValueError,match="aperture|range|order"):
        trace_relay(g, config, config["offsets_hz"]["a1"])


@pytest.mark.parametrize("beam,expected", [("static_slm",[70,700]),("moving_aod",[700,70])])
def test_independent_traps_and_times(tmp_path,bench,beam,expected):
    next(b for b in bench["geometry"]["beams"] if b["id"]==beam)["power_w"] *= .1
    arrival, report, _ = evaluate_transport(tmp_path,bench,bench["control"])
    assert [v["depth_k"]*1e6 for v in report["atoms"].values()] == pytest.approx(expected)
    positions = report["pulse_positions_m"]
    assert positions["h-1"]["a1"] != positions["h-2"]["a1"]
    assert positions["h-3"]["a1"] == pytest.approx(arrival["atoms"][1]["xyz_m"],abs=1e-15)


def test_end_to_end_sensitivity(tmp_path):
    import runpy
    scan = runpy.run_path(str(CONFIG.parents[1]/"scripts/check_c_bench.py"))["run"]
    results = scan(tmp_path/"scan")
    base = results["reference"]
    assert results["mot"]["load"] < base["load"]/10
    assert results["imaging"]["false_dark"] > .5
    assert results["imaging"]["observed_z"] != base["observed_z"]
    assert results["imaging"]["fidelity"] == base["fidelity"]
    assert results["raman"]["fidelity"] < base["fidelity"]-.2
    assert results["power_compensated"]["fidelity"] > base["fidelity"]
    assert results["relay_f1"]["fidelity"] < base["fidelity"]-.01
    run = tmp_path/"scan/reference/run"
    assert read(run/"inputs/bundle.json")["optics"] == "optics.json"
    e = read(run/"L1/optical_schedule.json")["events"][2]
    np.testing.assert_allclose(e["waist_xyz_m"],read(run/"L1/ray_paths.json")["local_raman"]["waist_xyz_m"])
