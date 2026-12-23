"""One d=3 rotated Z-memory shot on a deterministic patch of surviving atoms."""
from functools import lru_cache
import numpy as np
import pymatching
from scipy.stats import poisson
import stim


@lru_cache(maxsize=16)
def layout(n,m):
    template = stim.Circuit.generated("surface_code:rotated_memory_z",distance=3,rounds=3)
    coords = template.get_final_qubit_coordinates()
    # Rotated coordinates make the CX edges one array pitch.
    delta = np.array([[(y+x-6)/2,(y-x)/2] for x,y in coords.values()],int)
    r,c = np.indices((m,m)).reshape(2,-1)+(n-m)//2
    dist = (2*r-n+1)**2+(2*c-n+1)**2
    order = np.argsort(dist,kind="stable")
    lo = (n-m)//2
    centers = np.stack([r[order],c[order]],axis=-1)
    centers = centers[((centers+delta.min(0)>=lo)&(centers+delta.max(0)<lo+m)).all(axis=1)]
    offsets = delta[:,0]*n+delta[:,1]
    return np.array(list(coords)),centers[:,0]*n+centers[:,1],offsets


def choose(c, ids):
    qubits,centers,offsets = layout(c["sites_side"],c["main_side"])
    for start in range(0,len(centers),64):
        sites = centers[start:start+64,None]+offsets
        good = np.flatnonzero((ids[sites]>=0).all(axis=1))
        if good.size:
            return int(start+good[0]),np.stack([qubits,sites[good[0]],ids[sites[good[0]]]],axis=1)
    return None,None


@lru_cache(maxsize=256)
def circuits(rounds,p2,p1,idle,read):
    template = stim.Circuit.generated("surface_code:rotated_memory_z",
        distance=3,rounds=rounds,before_round_data_depolarization=idle)
    actual,decoder = stim.Circuit(),stim.Circuit()
    targets = []
    for op in template.flattened():
        if op.name in ("MR","M"):
            targets.extend(t.value for t in op.targets_copy())
            if read:
                decoder.append("X_ERROR",op.targets_copy(),read)
        for circuit in (actual,decoder):
            circuit.append(op)
            if op.name=="CX" and p2:
                circuit.append("DEPOLARIZE2",op.targets_copy(),p2)
            if op.name=="H" and p1:
                circuit.append("DEPOLARIZE1",op.targets_copy(),p1)
    model = decoder.detector_error_model(decompose_errors=True)
    return (actual,actual.compile_m2d_converter(),pymatching.Matching.from_detector_error_model(model),
            np.array(targets,dtype=np.int16))


def decode(converter,matching,observed):
    # No hidden sample passed here. Memory input is logical zero.
    events,logical = converter.convert(measurements=observed[None,:],separate_observables=True)
    prediction = matching.decode(events[0])
    return events[0],bool(logical[0,0]),bool(prediction[0])


def lesson(c, state, temp, rng):
    rank,mapping = choose(c,state["ids"])
    if rank is None:
        return None,{}
    fraction = state["moved"][mapping[:,1]].mean()
    # Phenomenological channel, binned for reuse of the matching graph.
    p2 = round(float(c["gate_p"]*(c["pitch_um"]/6)**2*(1+temp/100+fraction/4)),4)
    read = float((poisson.sf(c["threshold"]-1,c["dark"])+
                  poisson.cdf(c["threshold"]-1,c["bright"]))/2)
    circuit,converter,matching,targets = circuits(c["rounds"],p2,c["h_p"],c["idle_p"],read)
    seed = int(rng.integers(0,2**63-1))
    truth = circuit.compile_sampler(seed=seed).sample(1)[0]
    counts = rng.poisson(np.where(truth,c["bright"],c["dark"]))
    observed = counts>=c["threshold"]
    events,raw,flip = decode(converter,matching,observed)
    metrics = [dict(rank=rank,p2=p2,moved_fraction=float(fraction),stim_seed=seed),
               dict(distance=3,rounds=c["rounds"],measurements=int(len(truth))),
               dict(disagreements=int((truth!=observed).sum()),decoder_read_p=read),
               dict(events=int(events.sum()),raw=raw,flip=flip,logical_error=raw!=flip)]
    return metrics,dict(mapping=mapping,truth=truth,photons=counts,observed=observed,
                        measured_qubits=targets,events=events)
