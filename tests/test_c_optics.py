from pathlib import Path

import numpy as np
import pytest

from neutral_atom.bell import H, I
from neutral_atom.fields import resolve_geometry
from neutral_atom.io import load, read, write
from neutral_atom.optics import bind_emitters, optical_schedule, raman_operators
from neutral_atom.runner import execute

CONFIG = Path(__file__).resolve().parents[1] / "configs/c_optics.json"


def controls(power=1., shift=0., duration=1.):
    data = load(CONFIG)
    geometry = data["geometry"]
    local = next(b for b in geometry["beams"] if b["id"] == "local_raman")
    local["power_w"] *= power
    mount = next(c for c in geometry["components"] if c["label"] == "Local Raman AOD")
    mount["xyz_m"][1] += shift
    schedule = data["control"]
    schedule[2]["duration_s"] *= duration
    return optical_schedule(data["optics"], resolve_geometry(bind_emitters(geometry)),
                            schedule, data["arrival"], data["arrival"], data["gate"]["atom_ids"])


def test_raman_pulse_area_and_commanded_address():
    ref = controls()["events"]
    assert ref[2]["sites"]["a0"]["angle_rad"] == pytest.approx(np.pi/2)
    assert ref[3]["waist_xyz_m"][0] == pytest.approx(3.4e-6)
    assert 0 < ref[2]["sites"]["a1"]["angle_rad"] < 0.1
    assert controls(.25)["events"][2]["sites"]["a0"]["angle_rad"] == pytest.approx(np.pi/4)
    assert controls(duration=.5)["events"][2]["sites"]["a0"]["angle_rad"] == pytest.approx(np.pi/4)
    assert controls(shift=2e-6)["events"][2]["sites"]["a0"]["angle_rad"] == pytest.approx(np.pi/2/np.e)


def test_raman_unitarity_and_ideal_limit():
    record = controls()
    ids = ["a0", "a1"]
    for u in raman_operators(record, ids).values():
        np.testing.assert_allclose(u.T @ u, np.eye(4), atol=1e-14)
    record["events"][2]["sites"]["a1"]["angle_rad"] = 0.
    np.testing.assert_allclose(raman_operators(record, ids)["h-1"], np.kron(H, I), atol=1e-14)


def test_power_reaches_bell_state_and_attempts(tmp_path):
    refs = {k: str(CONFIG.parent / v) for k,v in read(CONFIG).items()}
    geometry = read(Path(refs["geometry"]))
    refs["geometry"] = "geometry.json"
    refs["output"] = "output.json"
    write(tmp_path/"output.json", {"plot": False})
    write(tmp_path/"bundle.json", refs)
    write(tmp_path/"geometry.json", geometry)
    baseline = execute(tmp_path/"bundle.json", tmp_path/"base", True)
    for beam in geometry["beams"]:
        if beam["role"] == "raman":
            beam["power_w"] *= .1
    write(tmp_path/"geometry.json", geometry)
    dim = execute(tmp_path/"bundle.json", tmp_path/"dim", True)
    assert dim["bell"]["fidelity"] < baseline["bell"]["fidelity"] - .1
    assert dim["bell"]["observed_z"] != baseline["bell"]["observed_z"]
    assert dim["thermal_gate"] == baseline["thermal_gate"]
