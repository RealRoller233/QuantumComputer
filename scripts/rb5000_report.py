"""Verify hashes and recount statistics from per-atom records. No solver or UI."""
import csv
import hashlib
import json
import sys
from pathlib import Path
import numpy as np
from PIL import Image,ImageDraw,ImageFont

def require(condition,reason):
    if not condition:
        raise ValueError(reason)


def report(base):
    for line in (base/"sha256.txt").read_text("utf8").splitlines():
        checksum,name=line.split("  ")
        f=(base/name).resolve()
        require(f.is_relative_to(base.resolve()),"path outside dataset")
        require(hashlib.sha256(f.read_bytes()).hexdigest()==checksum,name)
    summary=json.loads((base/"summary.json").read_text("utf8"))
    meta=json.loads((base/"manifest.json").read_text("utf8"))
    c=meta["config"]
    n=meta["trials"]
    m,L=c["main_side"],c["sites_side"]
    start=(L-m)//2
    rows=list(csv.DictReader((base/"trials.csv").open(encoding="utf8")))
    require(len(rows)==n,"batch count")
    counts=[]
    full=available=errors=bits=wrong=0
    with (base/"stages.jsonl").open(encoding="utf8") as stream:
        for i,row in enumerate(rows):
            with np.load(base/"trials"/f"{i:05}.npz") as z:
                require(int(z["batch"])==i==int(row["batch"]),"identity")
                stages=json.loads(str(z["stages"]))
                require([dict(batch=i,**s) for s in stages]==
                        [json.loads(next(stream)) for _ in range(11)],"stage log")
                count=int(np.count_nonzero(z["single"]))
                counts.append(count)
                require(count==int(row["singles"]) and int(row["passed"])==int(count>=5000),"single count")
                if "ids" in z:
                    ids=z["ids"].reshape(L,L)
                    main=(ids[start:start+m,start:start+m]>=0).sum()
                    full+=int(main==m*m)
                    require(main==int(row["main"]) and
                            count==(ids>=0).sum()+len(z["deaths"])+(z["moves"][:,4]==0).sum(),"ledger")
                if "mapping" in z:
                    available+=1
                    mapping=z["mapping"]
                    require((z["ids"][mapping[:,1]]==mapping[:,2]).all(),"mapping")
                    truth=z["truth"]
                    bits+=truth.size
                    wrong+=int(((z["photons"]>=c["threshold"])!=truth).sum())
                    errors+=int(stages[-1]["raw"]!=stages[-1]["flip"])
        require(not stream.read().strip(),"extra stage records")
    hits=sum(v>=5000 for v in counts)
    require((hits,full,available,errors,bits,wrong)==
            (summary["single"]["successes"],summary["full"]["successes"],
             summary["patch_available"]["successes"],summary["logical_errors"]["successes"],
             summary["read_bits"],summary["read_errors"]),"summary")
    require(summary["accepted"]==((hits>=950) if n==1000 else None),"threshold")
    print(f"Verified {n} batches, {n*11} stage records, {bits} photon samples.")
    im=Image.new("RGB",(1500,920),"#081727")
    d=ImageDraw.Draw(im)
    font=Path("C:/Windows/Fonts/msyh.ttc")
    def put(x,y,s,size,col="#EFF7FF",anchor="lm"):
        face=ImageFont.truetype(str(font) if font.exists() else "DejaVuSans.ttf",size)
        d.text((x,y),s,fill=col,font=face,anchor=anchor)
    teal,orange,dim="#54D9C5","#FFBB66","#ABC4DD"
    put(65,67,"Rb 87    /    "+("铷原子离线仿真" if font.exists() else "Offline simulation"),39)
    put(1430,69,f"N = {n:,}    |    seed {c['seed']}",24,dim,"rm")
    names=(["单原子化达标","主阵列排满","局部区域可用","逻辑错误"] if font.exists() else
           ["Single threshold","Main full","Patch available","Logical errors"])
    for k,(title,h,b) in enumerate(zip(names,[hits,full,available,errors],[n,n,n,available])):
        x=65+k*350
        put(x,170,title,26,dim)
        put(x,237,f"{h:,} / {b:,}",40,teal if k<3 else orange)
    put(65,341,"单原子化后留存分布  ·  纵轴为批次数" if font.exists() else "Single atoms per run / frequency",26)
    lo=min(4900,min(counts)//100*100)
    hi=max(5100,(max(counts)//100+1)*100)
    hist,edges=np.histogram(counts,bins=np.linspace(lo,hi,31))
    scale=1260/(hi-lo)
    for j in range(5):
        y=770-j*87
        d.line((145,y,1405,y),"#28405A",2)
        put(127,y,str(round(hist.max()*j/4)),19,dim,"rm")
    for v,edge in zip(hist,edges):
        x=145+(edge-lo)*scale
        if v:
            d.rectangle((x,770-348*v/hist.max(),x+38,770),fill=teal)
    a=145+(5000-lo)*scale
    d.line((a,394,a,770),orange,4)
    put(a,382,"5,000",20,orange,"mm")
    for v in np.linspace(lo,hi,7):
        put(145+(v-lo)*scale,803,f"{v:,.0f}",21,dim,"mm")
    put(70,872,f"Min  {min(counts):,}        Median  {np.median(counts):,.1f}        Max  {max(counts):,}         Read errors  {wrong:,} / {bits:,}",25)
    im.save(base/"report.png")


if __name__=="__main__":
    report(Path(sys.argv[1]))
