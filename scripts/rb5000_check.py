"""Separate design study. Does not use any acceptance seeds."""
import json
from pathlib import Path
import numpy as np
from neutral_atom.rb5000.physics import prepare,legs,path,tilt
from neutral_atom.layers.l3_rearrangement.transport import (
    force_acceleration,energy_above_bottom,KB)

C=json.loads(Path("configs/machine/rb5000.json").read_text())
P=dict(mass_kg=1.443160648e-25,trap_depth_k=C["depth_uK"]*1e-6,waist_m=C["waist_um"]*1e-6)
omega=np.sqrt(4*KB*P["trap_depth_k"]/P["mass_kg"])/P["waist_m"]


def integrate(points,temp,speed,steps):
    rng=np.random.default_rng(308)
    n=256
    dist,times=legs(points,dict(C,leg_us=speed))
    pos=(points-points[0])*C["pitch_um"]*1e-6
    scale=np.sqrt(KB*temp*1e-6/P["mass_kg"])
    r=rng.normal(size=(n,2))*scale/omega
    v=rng.normal(size=(n,2))*scale
    approx=(P["mass_kg"]*(v*v+omega**2*r*r).sum(1)/2/KB*1e6+
            tilt(C,dist,times).max()<C["depth_uK"])
    a=force_acceleration(r,pos[0],P)
    for t,start,end in zip(times,pos,pos[1:]):
        count=int(np.ceil(t*omega*steps/(2*np.pi)))
        dt=t/count
        for i in range(1,count+1):
            u=i/count
            center=start+(end-start)*u**3*(10-15*u+6*u*u)
            v+=.5*dt*a
            r+=dt*v
            a=force_acceleration(r,center,P)
            v+=.5*dt*a
    ref=energy_above_bottom(r,v,pos[-1],P)<KB*P["trap_depth_k"]
    return dict(samples=n,fast=int(approx.sum()),verlet=int(ref.sum()),
                disagree=int((approx!=ref).sum()))


if __name__=="__main__":
    scan=[]
    for area in (.4,.5,.63,.75):
        counts=[prepare(dict(C,capture_area_um2=area),np.random.default_rng(i))[0][-1]["count"]
                for i in range(200)]
        scan.append(dict(area=area,hits=sum(x>=5000 for x in counts),
                         percentiles=np.percentile(counts,[0,5,50,95]).tolist()))
    temp=prepare(C,np.random.default_rng(0))[0][3]["temperature_uK"]
    tests=[]
    for src,dst,speed in [(2204,110*30+32,180),(109,110*55+55,180),(109,110*55+55,45)]:
        points=path(src,dst,C["sites_side"])
        tests.append(dict(source=src,target=dst,leg_us=speed,
                          steps40=integrate(points,temp,speed,40),
                          steps80=integrate(points,temp,speed,80)))
    print(json.dumps(dict(design_n=200,area_scan=scan,reference=tests),indent=2))
