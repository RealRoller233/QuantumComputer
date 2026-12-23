import json
from pathlib import Path
import numpy as np
import pytest
from neutral_atom.rb5000.batch import run,trial
from neutral_atom.rb5000.physics import budget,prepare,path
from neutral_atom.rb5000.lesson import choose,circuits,decode

C=json.loads((Path(__file__).resolve().parents[1]/"configs/machine/rb5000.json").read_text())
C.update(seed=8021)


def test_zero_and_low_flux():
    for change,index in [({"flux_s":0},0),({"capture_2d_ms":0},1),
                         ({"single_survival":0},5)]:
        s,a=trial(dict(C,**change),1)
        assert len(s)==11 and s[index]["status"]=="blocked"
        assert s[-1]["status"]=="skipped" and not a["single"].any()
    s,a=trial(dict(C,single_survival=.77),5)
    assert 4096<=s[5]["count"]<5000 and s[-1]["status"]=="ok"
    s,a=trial(dict(C,single_survival=.001),6)
    assert 0<s[5]["count"]<17
    assert s[6]["shortage"] and s[-1]["reason"]=="no_intact_patch"


def test_physics_and_budget():
    for field in ("source_W","fov_um","scan_um"):
        with pytest.raises(ValueError):
            budget(dict(C,**{field:1}))
    s,v,single=prepare(C,np.random.default_rng(22))
    assert np.all(np.diff([r["count"] for r in s])<=0)
    assert np.all(v[single]%2) and v.max()>1
    assert sum(s[4][k] for k in ("one","multi","empty"))==C["sites_side"]**2


def test_fallback_patch_and_corridor():
    ids=np.arange(12100)
    rank,mapping=choose(C,ids)
    assert rank==0 and len(set(mapping[:,1]))==17
    ids[mapping[0,1]]=-1
    rank,other=choose(C,ids)
    assert rank>0 and np.all(other[:,2]>=0)
    assert choose(C,np.full(12100,-1))==(None,None)
    points=path(np.array([10,12099]),np.array([4002,6611]),110)
    assert (points[:,1:3,1]%1==.5).all() and (points[:,2:4,0]%1==.5).all()


def test_detection_and_correction():
    circuit,conv,match,_=circuits(3,.003,.0005,.001,.001)
    clean=np.zeros(circuit.num_measurements,bool)
    events,raw,flip=decode(conv,match,clean)
    assert not events.any() and not raw and not flip
    for j in range(len(clean)):
        faulty=clean.copy()
        faulty[j]=True
        events,raw,flip=decode(conv,match,faulty)
        assert raw==flip
    assert any(decode(conv,match,line)[1] for line in np.eye(len(clean),dtype=bool))


def test_resume_serial_and_parallel(tmp_path):
    cfg=dict(C,sites_side=24,main_side=10)
    a,b=tmp_path/"a",tmp_path/"b"
    summary=run(a,cfg,4,1)
    assert summary["accepted"] is None
    assert run(b,cfg,4,2)==summary
    saved=(a/"stages.jsonl").read_bytes()
    assert saved==(b/"stages.jsonl").read_bytes()
    (a/"trials/00001.npz").unlink()
    assert run(a,cfg,4,1)==summary and saved==(a/"stages.jsonl").read_bytes()
    with pytest.raises(ValueError):
        run(a,dict(cfg,seed=2),4,1)
    with (a/"trials/00002.npz").open("ab") as f:
        f.write(b"damage")
    with pytest.raises(ValueError):
        run(a,cfg,4,1)
