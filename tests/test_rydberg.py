import numpy as np
import pytest

from neutral_atom.rydberg import blockade_operator
from neutral_atom.io import load, write
from neutral_atom.runner import execute
from test_foundation import BASE


def test_no_blockade_and_strong_blockade():
    args=([1.,1.],1.)
    free=blockade_operator(*args,0.,1.)
    strong=blockade_operator(*args,10.,1.)
    assert free == pytest.approx(np.eye(4),abs=1e-10)
    assert strong == pytest.approx(np.diag([1,1,1,-1]),abs=1e-5)


def test_geometry_changes_physical_gate(tmp_path):
    data=load(BASE.with_name("paper_apparatus.json"))
    data["precision"]["shots"]=128
    data["output"]["plot"]=False
    for key,value in data.items():
        write(tmp_path/(key+".json"),value)
    config=tmp_path/"bundle.json"
    write(config,{k:k+".json" for k in data})
    first=execute(config,tmp_path/"nominal")
    beam=next(beam for beam in data["geometry"]["beams"] if beam["id"]=="blue420")
    beam["power_w"] *= .8
    write(tmp_path/"geometry.json",data["geometry"])
    second=execute(config,tmp_path/"changed")
    assert first["qec_status"] == "pending_validated_noise_mapping"
    assert first["bell"]["fidelity"] != pytest.approx(second["bell"]["fidelity"])
    assert sum(second["bell"]["terminal_counts"].values()) == 128
    assert 0 < first["bell"]["logical_survival"] < 1


def test_addressing_changes_real_gate(tmp_path):
    data=load(BASE.with_name("engineering_apparatus.json"))
    data["precision"]["shots"]=32
    data["output"]["plot"]=False
    for key,value in data.items():
        write(tmp_path/(key+".json"),value)
    config=tmp_path/"bundle.json"
    write(config,{k:k+".json" for k in data})
    from neutral_atom.io import read
    nominal=tmp_path/"addressed"
    first=execute(config,nominal)
    addressed=read(nominal/"L4/rydberg_gate.json")["addressing"]
    assert addressed["light_shift_rad_s"][0][1] > 1e6*addressed["light_shift_rad_s"][0][0]
    assert first["transport"]["atoms"]["a1"]["thermal_reference"]["samples"] == 2048
    data["rydberg"]["addressing"]["peak_shift_rad_s"]=0
    write(tmp_path/"rydberg.json",data["rydberg"])
    second=execute(config,tmp_path/"global-only")
    assert first["bell"]["fidelity"] > second["bell"]["fidelity"]
