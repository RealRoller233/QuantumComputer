import csv

import pytest

from neutral_atom.io import load,read,write
from neutral_atom.runner import execute
from test_foundation import BASE


@pytest.fixture
def bench(tmp_path):
    data=load(BASE.with_name("full_bench.json"))
    data["output"]["plot"]=False
    data["transport"]["thermal"]["samples"]=256
    data["precision"]["shots"]=2500
    data["source"]["per_mot_atom_capture"]*=20
    config=tmp_path/"bundle.json"
    for name,value in data.items():
        write(tmp_path/(name+".json"),value)
    write(config,{name:name+".json" for name in data})
    return config,data


def test_moving_mount_changes_gate(bench,tmp_path):
    config,data=bench
    initial=execute(config,tmp_path/"nominal")
    mirror=next(c for c in data["geometry"]["components"] if c["label"]=="Side dichroic")
    mirror["xyz_m"][0]+=5e-6
    write(tmp_path/"geometry.json",data["geometry"])
    altered=execute(config,tmp_path/"shift")
    paths=read(tmp_path/"shift/L1/ray_paths.json")
    assert paths["infrared1013"]["vertices_m"][-1][1] == pytest.approx(5e-6)
    assert altered["fields"]["gate_site_fields"]["a0"]["infrared1013"] < initial["fields"]["gate_site_fields"]["a0"]["infrared1013"]
    assert altered["bell"]["fidelity"] != pytest.approx(initial["bell"]["fidelity"])
    assert altered["bell"]["terminal_counts"]["load_failed"] == initial["bell"]["terminal_counts"]["load_failed"]


def test_each_bell_pair_uses_its_own_transport_mask(bench,tmp_path):
    config,data=bench
    data["control"][1]["duration_s"]=16.5e-6
    now=0
    for event in data["control"]:
        event["start_s"]=now
        now+=event["duration_s"]
    write(tmp_path/"control.json",data["control"])
    out=tmp_path/"fast"
    result=execute(config,out)
    assert result["bell"]["terminal_counts"]["transport_loss"] > 0
    with (out/"L3/thermal_samples.csv").open() as f:
        sample={(r["atom_id"],r["draw"]):r["retained"]=="True" for r in csv.DictReader(f)}
    with (out/"L5/attempts.csv").open() as f:
        for row in csv.DictReader(f):
            draw=row["thermal_pair_draw"]
            if draw:
                expected="".join(str(int(sample[(atom,draw)])) for atom in ("a0","a1"))
                assert row["arrived_q0q1"] == expected
                if expected != "11":
                    assert row["terminal_status"] == "transport_loss"


def test_aod_focal_length_reaches_the_gate(tmp_path):
    config_path=BASE.with_name("aod_bench.json")
    data=load(config_path)
    data["output"]["plot"]=False
    data["transport"]["thermal"]["samples"]=128
    data["precision"]["shots"]=64
    config=tmp_path/"bundle.json"
    for key,value in data.items():
        write(tmp_path/(key+".json"),value)
    write(config,{k:k+".json" for k in data})
    old=tmp_path/"nominal"
    execute(config,old)
    part=next(c for c in data["geometry"]["components"] if c["label"]=="AOD relay lens")
    part["effective_focal_length_m"]*=1.05
    write(tmp_path/"geometry.json",data["geometry"])
    new=tmp_path/"changed"
    execute(config,new)
    nominal=read(old/"L3/aod_mapping.json")
    shifted=read(new/"L3/aod_mapping.json")
    a=nominal["endpoints"]["a1"]
    b=shifted["endpoints"]["a1"]
    assert a["offsets_hz"]==b["offsets_hz"]
    assert a["commanded_xyz_m"][0]==pytest.approx(3.4e-6)
    assert b["commanded_xyz_m"][0]==pytest.approx(3.27e-6)
    assert read(new/"L1/ray_paths.json")["moving_aod"]["waist_xyz_m"][0]==pytest.approx(3.27e-6)
    assert read(new/"L4/rydberg_gate.json")["distance_m"] < read(old/"L4/rydberg_gate.json")["distance_m"]
