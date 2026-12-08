from pathlib import Path

import pytest
from jsonschema import ValidationError

from neutral_atom.io import read, write, load
from neutral_atom.runner import execute

BASE = Path(__file__).resolve().parents[1]/"configs/baseline.json"


@pytest.fixture
def inputs(tmp_path):
    data = load(BASE)
    data["precision"]["shots"] = 1024
    data["output"]["plot"] = False
    for k,v in data.items():
        write(tmp_path/(k+".json"),v)
    path = tmp_path/"config.json"
    write(path,{k:k+".json" for k in data})
    return path


def test_replay_and_gate_replacement(inputs,tmp_path):
    a = execute(inputs,tmp_path/"a",True)
    b = execute(tmp_path/"a/inputs/bundle.json",tmp_path/"b")
    assert a["comparison"] == b["comparison"]
    assert a["excluded"][0]["probability"] is None
    gate = read(tmp_path/"gate.json")
    gate["terms"][0]["probability"] = .02
    write(tmp_path/"gate.json",gate)
    execute(inputs,tmp_path/"c")
    assert "DEPOLARIZE2(0.02)" in (tmp_path/"c/L5/memory_z.stim").read_text()
    with pytest.raises(FileExistsError):
        execute(inputs,tmp_path/"a")


def test_failed_arrival(inputs,tmp_path):
    write(tmp_path/"arrival.json",read(BASE.parents[1]/"examples/foundation/arrival_failed.json"))
    out = tmp_path/"failed"
    assert execute(inputs,out)["status"] == "rearrangement_failed"
    assert not (out/"L5").exists()
    assert [e["kind"] for e in read(out/"control_table.json")] == ["load","move"]


@pytest.mark.parametrize("key,value,error",[
    ("distance_m",6e-6,ValueError),("event_ref","typo",ValueError),
    ("duration_s",-1,ValidationError),("atom_ids",["a0","a0"],ValueError)])
def test_invalid_gate(inputs,tmp_path,key,value,error):
    gate = read(tmp_path/"gate.json")
    gate[key] = value
    write(tmp_path/"gate.json",gate)
    with pytest.raises(error):
        execute(inputs,tmp_path/"invalid")
    assert not (tmp_path/"invalid").exists()


def test_missing_probability(inputs,tmp_path):
    gate = read(tmp_path/"gate.json")
    gate["terms"][0]["probability"] = None
    write(tmp_path/"gate.json",gate)
    with pytest.raises(ValueError,match="missing"):
        execute(inputs,tmp_path/"invalid")
    assert not (tmp_path/"invalid").exists()


@pytest.fixture
def bell_inputs(tmp_path):
    data = load(BASE.with_name("bell.json"))
    data["precision"]["shots"] = 128
    data["output"]["plot"] = False
    for key, value in data.items():
        write(tmp_path/(key+".json"),value)
    path = tmp_path/"bundle.json"
    write(path,{k:k+".json" for k in data})
    return path


def test_bell_replay(bell_inputs,tmp_path):
    a = execute(bell_inputs,tmp_path/"a")["bell"]
    b = execute(tmp_path/"a/inputs/bundle.json",tmp_path/"b")["bell"]
    assert a == b
    assert sum(a["terminal_counts"].values()) == a["attempts"]
    assert a["conditional_success"]["total"] == sum(a["observed_z"].values())
    assert a["fidelity"] == pytest.approx(1-.005*12/15)


@pytest.mark.parametrize("field,status",[
    ("load_per_atom","load_failed"),("transport_survival_per_atom","transport_loss"),
    ("readout_survival_per_atom","readout_loss")])
def test_bell_loss_extremes(bell_inputs,tmp_path,field,status):
    cfg=read(tmp_path/"bell.json")
    cfg.update(load_per_atom=1,transport_survival_per_atom=1,readout_survival_per_atom=1)
    cfg[field]=0
    write(tmp_path/"bell.json",cfg)
    bell=execute(bell_inputs,tmp_path/"zero")["bell"]
    assert bell["terminal_counts"][status] == bell["attempts"]
    assert bell["conditional_success"] is None
    assert bell["full_process_success_rate"] == 0


def test_ideal_and_replaced_gate(bell_inputs,tmp_path):
    import numpy as np
    from neutral_atom.bell import evolve, CZ
    seq=read(tmp_path/"control.json")
    ids=["a0","a1"]
    rho, ref=evolve(seq,ids,0)
    assert ref["fidelity"] == pytest.approx(1)
    assert ref["xx"] == pytest.approx(1)
    assert np.diag(rho) == pytest.approx([.5,0,0,.5])
    # Replacing CZ by identity changes the program result even with perfect readout.
    gate=read(tmp_path/"gate.json")
    eye=np.eye(4)
    gate["bell_channel"]=dict(source="identity substitution test",
                              kraus=[np.stack([eye,0*eye],axis=-1).tolist()])
    write(tmp_path/"gate.json",gate)
    assert execute(bell_inputs,tmp_path/"identity")["bell"]["fidelity"] == pytest.approx(.25)
    gate["bell_channel"]["kraus"][0][0][0]=[0,0]
    write(tmp_path/"gate.json",gate)
    with pytest.raises(ValueError,match="trace preserving"):
        execute(bell_inputs,tmp_path/"invalid-channel")
    assert not (tmp_path/"invalid-channel").exists()


def test_bell_failure(bell_inputs,tmp_path):
    write(tmp_path/"arrival.json",read(BASE.parents[1]/"examples/foundation/arrival_failed.json"))
    report=execute(bell_inputs,tmp_path/"failed")
    assert report["bell"]["fidelity"] is None
    assert report["bell"]["terminal_counts"]["rearrangement_failed"] > 0
    assert not (tmp_path/"failed/L5/bell_state.json").exists()
