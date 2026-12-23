"""Immutable batch identities, per-trial checkpoints and independent replay audit."""
import argparse
import csv
import hashlib
import json
import platform
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pymatching
import scipy
import stim
from ..layers.l3_rearrangement.transport import interval
from .physics import budget,prepare,rearrange
from .lesson import choose,lesson,circuits,decode

NAMES = "source mot2d mot3d pgc load single transport gates surface fluorescence decode".split()


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(path,data):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False),encoding="utf8")
    tmp.replace(path)


def setup(root,c,total):
    if total < 1:
        raise ValueError("positive trial count required")
    manifest = dict(config=c,budget=budget(c),trials=total,batch_ids=list(range(total)),
        python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
        stim=stim.__version__,pymatching=pymatching.__version__,
        model={p.name:hashlib.sha256(p.read_bytes().replace(b"\r\n",b"\n")).hexdigest()
               for p in Path(__file__).parent.glob("*.py")})
    f = root/"manifest.json"
    if f.exists():
        if json.loads(f.read_text("utf8")) != manifest:
            raise ValueError("configuration, code or environment changed; choose a new directory")
    else:
        if root.exists() and any(root.iterdir()):
            raise ValueError("nonempty unrecognized output directory")
        root.mkdir(parents=True,exist_ok=True)
        write_json(f,manifest)
    (root/"trials").mkdir(exist_ok=True)
    return digest(f)


def trial(c,i):
    streams = np.random.SeedSequence([c["seed"],i]).spawn(3)
    a,b,d = map(np.random.default_rng,streams)
    stages,load,single = prepare(c,a)
    arrays = dict(load=load,single=single)
    stop = next((j for j,s in enumerate(stages) if not s["count"]),None)
    if stop is not None:
        stages = stages[:stop+1]
        reason = NAMES[stop]+"_empty"
    else:
        t = stages[3]["temperature_uK"]
        transport,state = rearrange(c,single,t,b)
        stages.append(transport)
        arrays.update(state)
        metrics,readout = lesson(c,state,t,d)
        if metrics:
            stages.extend(metrics)
            arrays.update(readout)
        reason = None if metrics else "no_intact_patch"
    for j,s in enumerate(stages):
        s.update(stage=NAMES[j],status="ok")
    if reason:
        stages[-1].update(status="blocked",reason=reason)
        stages.extend(dict(stage=name,status="skipped",reason=reason) for name in NAMES[len(stages):])
    return stages,arrays


def filename(root,i):
    return root/"trials"/f"{i:05}.npz"


def execute(job):
    root,c,i,key = job
    dest = filename(root,i)
    if dest.exists():
        return
    stages,arrays = trial(c,i)
    temp = dest.with_suffix(".part")
    with temp.open("wb") as f:
        np.savez_compressed(f,batch=i,manifest=key,stages=json.dumps(stages),**arrays)
    temp.replace(dest)


def check(test,i):
    if not test:
        raise ValueError(f"trial {i}: audit failed")


def audit_trial(z,c,i,key):
    s = json.loads(str(z["stages"]))
    check(int(z["batch"])==i and str(z["manifest"])==key and
          [a["stage"] for a in s]==NAMES,i)
    load,single = z["load"],z["single"]
    count = int(single.sum())
    check(not (single & (load%2==0)).any() and count==s[5].get("count",0)
          and load.sum()==s[4].get("count",0),i)
    if s[5]["status"]!="skipped":
        check(s[5]["residual_loss"]+s[5]["pair_loss"]+count==int(load.sum()),i)
    row = dict(batch=i,singles=count,passed=int(count>=5000),planned=None,main=None,
        reserve=None,moves=None,transport_loss=None,background=None,rank=None,
        photons_wrong=None,events=None,logical_error=None,reason=s[-1].get("reason",""))
    if s[6]["status"]!="skipped":
        t = s[6]
        ids = np.where(single,np.arange(len(load)),-1)
        moves,deaths = z["moves"],z["deaths"]
        n,m = c["sites_side"],c["main_side"]
        lo = (n-m)//2
        region = np.zeros((n,n),bool)
        region[lo:lo+m,lo:lo+m] = True
        main = region.ravel()
        for k,p in enumerate(t["passes"]):
            _,src,dst,bound,ok = moves[moves[:,0]==k].T
            lost = deaths[deaths[:,0]==k,1]
            check(len(src)==len(set(src))==len(set(dst))==p["moves"] and
                  not main[src].any() and main[dst].all() and
                  (ids[src]>=0).all() and (ids[dst]<0).all() and (ok<=bound).all()
                  and (ok==0).sum()==p["transport_loss"],i)
            ids[dst[ok==1]]=ids[src[ok==1]]
            ids[src]=-1
            check(len(lost)==p["background"] and (ids[lost]>=0).all(),i)
            ids[lost]=-1
        loss=int((moves[:,4]==0).sum())
        check(np.array_equal(ids,z["ids"]) and (ids[main]>=0).sum()==t["main"] and
              t["main"]+t["reserve"]+loss+len(deaths)==count,i)
        row.update(planned=t["planned"],main=t["main"],reserve=t["reserve"],moves=len(moves),
                   transport_loss=loss,background=len(deaths))
        rank,patch=choose(c,ids)
        check((rank is None)==(s[10]["status"]=="skipped"),i)
        if rank is not None:
            _,convert,match,targets=circuits(c["rounds"],s[7]["p2"],c["h_p"],c["idle_p"],
                                             s[9]["decoder_read_p"])
            observed=z["photons"]>=c["threshold"]
            events,raw,flip=decode(convert,match,observed)
            check(np.array_equal(targets,z["measured_qubits"]) and
                  np.array_equal(events,z["events"]) and raw==s[10]["raw"]
                  and flip==s[10]["flip"] and (raw!=flip)==s[10]["logical_error"],i)
            check(np.array_equal(patch,z["mapping"]) and rank==s[7]["rank"] and
                  np.array_equal(z["photons"]>=c["threshold"],z["observed"]),i)
            row.update(rank=rank,photons_wrong=int((z["truth"]!=z["observed"]).sum()),
                       events=int(z["events"].sum()),logical_error=int(s[10]["logical_error"]))
    return row,s


def audit(root):
    meta=json.loads((root/"manifest.json").read_text("utf8"))
    c,n=meta["config"],meta["trials"]
    key=digest(root/"manifest.json")
    if meta["batch_ids"]!=list(range(n)) or len(list((root/"trials").glob("*.npz")))!=n:
        raise ValueError("incomplete or unexpected batch set")
    rows=[]
    hashes=[]
    with (root/"stages.jsonl").open("w",encoding="utf8") as stream:
        for i in range(n):
            f=filename(root,i)
            with np.load(f,allow_pickle=False) as z:
                row,stages=audit_trial(z,c,i,key)
            rows.append(row)
            for stage in stages:
                stream.write(json.dumps(dict(batch=i,**stage))+"\n")
            hashes.append(digest(f)+"  "+f.relative_to(root).as_posix())
    with (root/"trials.csv").open("w",newline="",encoding="utf8") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    q=[r for r in rows if r["logical_error"] is not None]
    a=[r for r in rows if r["main"] is not None]
    target=c["main_side"]**2
    hits=sum(r["passed"] for r in rows)
    counts=[r["singles"] for r in rows]
    summary=dict(trials=n,stages=n*11,threshold=5000,single=interval(hits,n),
        accepted=(hits>=950) if n==1000 else None,
        singles_percentiles_0_5_50_95_100=np.percentile(counts,[0,5,50,95,100]).tolist(),
        shortage=sum(x<target for x in counts),transport_runs=len(a),
        planned_full=sum(r["planned"]==target for r in a),
        full=interval(sum(r["main"]==target for r in a),n),
        moved=sum(r["moves"] for r in a),transport_loss=sum(r["transport_loss"] for r in a),
        background=sum(r["background"] for r in a),
        patch_available=interval(len(q),n),fallback_patch=sum(r["rank"]>0 for r in q),
        read_errors=sum(r["photons_wrong"] for r in q),read_bits=len(q)*(8*c["rounds"]+9),
        logical_errors=interval(sum(r["logical_error"] for r in q),len(q)))
    write_json(root/"summary.json",summary)
    for name in ["manifest.json","stages.jsonl","trials.csv","summary.json"]:
        hashes.append(digest(root/name)+"  "+name)
    (root/"sha256.txt").write_text("\n".join(hashes)+"\n",encoding="utf8")
    return summary


def run(root,c,total,workers):
    key=setup(root,c,total)
    if (root/"sha256.txt").exists():
        for line in (root/"sha256.txt").read_text("utf8").splitlines():
            expected,name=line.split("  ")
            if (root/name).is_file() and digest(root/name)!=expected:
                raise ValueError("checkpoint checksum mismatch: "+name)
    jobs=[(root,c,i,key) for i in range(total) if not filename(root,i).exists()]
    if workers==1 or not jobs:
        for job in jobs:
            execute(job)
    else:
        with ProcessPoolExecutor(workers) as pool:
            list(pool.map(execute,jobs,chunksize=8))
    return audit(root)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--config",type=Path,default=Path("configs/machine/rb5000.json"))
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--trials",type=int,default=1000)
    p.add_argument("--workers",type=int,default=4)
    args=p.parse_args()
    print(json.dumps(run(args.out,json.loads(args.config.read_text("utf8")),
                         args.trials,args.workers),indent=2))
