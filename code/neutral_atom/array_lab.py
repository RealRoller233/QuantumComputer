"""Scalable occupancy routing and conditional Clifford circuit experiments.

This module does not extrapolate two-atom camera or capture data into a
hardware-level success rate. Supply, geometric paths and gates are separate.
"""
from functools import lru_cache
from math import isfinite
import numpy as np
import stim
from scipy.optimize import linear_sum_assignment

from .layers.l2_preparation.statistics import resource_probability
from .layers.l2_preparation.tweezer import GaussianTweezer
from .layers.l3_rearrangement.transport import interval


@lru_cache(maxsize=20)
def layout(side, width):
    if not 2 <= width <= side <= 32:
        raise ValueError("Expected a square target inside a 2–32 square array")
    margin = (side-width)//2
    target = tuple((r+margin)*side+c+margin for r in range(width) for c in range(width))
    outside = sorted(set(range(side*side))-set(target))
    def distance(a,b):
        return abs(a//side-b//side)+abs(a%side-b%side)
    sources = {t:sorted(outside, key=lambda i:distance(i,t)) for t in target}
    return target,sources


def compact(side, width, occupied, inside_first=True, optimal=True):
    """Fill each hole via adjacent moves into empty sites along a Manhattan path.

    Move blockers forward into the vacancy before taking the donor. Each
    completed chain adds exactly one occupied target without crossing atoms.
    """
    target, sources = layout(side,width)
    state = set(occupied)
    if not state.issubset(range(side*side)):
        raise ValueError("Unknown site")
    if len(state)<len(target):
        return None
    holes = [i for i in target if i not in state]
    if inside_first:
        holes.sort(key=lambda i:abs(2*(i//side)-side+1)+abs(2*(i%side)-side+1))
    donors = {}
    if optimal and holes:
        available = np.array(sorted(state.difference(target)))
        dst = np.array(holes)[:,None]
        cost = abs(dst//side-available//side)+abs(dst%side-available%side)
        rows,cols = linear_sum_assignment(cost)
        donors = {holes[i]:int(available[j]) for i,j in zip(rows,cols)}
    moves = []
    for dest in holes:
        src = donors[dest] if optimal else next(i for i in sources[dest] if i in state)
        path = [dest]
        while path[-1] != src:
            i = path[-1]
            if i//side != src//side:
                path.append(i+(side if src>i else -side))
            else:
                path.append(i+(1 if src>i else -1))
        vacancy = 0
        for j in range(1,len(path)):
            if path[j] in state:
                for k in range(j,vacancy,-1):
                    a,b = path[k],path[k-1]
                    state.remove(a)
                    state.add(b)
                    moves.append((a,b))
                vacancy = j
    if not state.issuperset(target):
        raise RuntimeError("Incomplete routing")
    return moves


def ghz(width, mapping, seed, shots=20000):
    """Local H-CZ-H fanout across rows, using the saved conditional CZ twirl."""
    n = width**2
    if not 2 <= width <= 32 or shots < 1:
        raise ValueError("Invalid GHZ size")
    channel = mapping["cz_conditional_pauli_probabilities"]
    errors = [channel[x+y] for x in "IXYZ" for y in "IXYZ" if x+y!="II"]
    circuit = stim.Circuit()
    circuit.append("H",[0])
    layers = [[(i,i+1)] for i in range(width-1)]
    layers += [[(row*width+c,(row+1)*width+c) for c in range(width)]
               for row in range(width-1)]
    for layer in layers:
        targets = [b for _,b in layer]
        pairs = [i for edge in layer for i in edge]
        circuit.append("H",targets)
        circuit.append("CZ",pairs)
        circuit.append("PAULI_CHANNEL_2",pairs,errors)
        circuit.append("H",targets)
        circuit.append("TICK")
    def sample(x):
        test = circuit.copy()
        if x:
            test.append("H",range(n))
        test.append("M",range(n))
        return test.compile_sampler(seed=seed+int(x)).sample(shots)
    z = sample(False)
    x = sample(True)
    return dict(qubits=n, gates=n-1, layers=len(layers), shots_per_basis=shots,
                all_zero=int((~z.any(axis=1)).sum()), all_one=int(z.all(axis=1).sum()),
                z_agreement=interval(int((z==z[:,:1]).all(axis=1).sum()),shots),
                x_even=interval(int((x.sum(axis=1)%2==0).sum()),shots),
                survival_independent=mapping["survival_probability"]**(n-1))


def experiment(side,width,p,seed,trials=500):
    if not isfinite(p) or not 0<=p<=1 or not 1<=trials<=10000:
        raise ValueError("Invalid supply or trial count")
    target,_ = layout(side,width)
    rng = np.random.default_rng(seed)
    costs,example = [],None
    for _ in range(trials):
        occupied = np.flatnonzero(rng.random(side**2)<p).tolist()
        if len(occupied)<width**2:
            continue
        routes = [compact(side,width,occupied,policy,False) for policy in (False,True)]
        routes.append(compact(side,width,occupied))
        moves = min(routes,key=len)
        costs.append([len(r) for r in routes]+[len(moves)])
        if example is None:
            example=dict(occupied=occupied,moves=moves,target=target)
    power = GaussianTweezer(850e-9,1e-6,.001).power_W*1e3
    return dict(side=side,width=width,p=p,seed=seed,spacing_um=3.6,
                array_mw=power*side**2, resource=resource_probability(side**2,p,width**2),
                geometric=interval(len(costs),trials),
                mean_moves=np.mean(costs,axis=0).tolist() if costs else None,example=example)


def hop_scan(config, seed, samples=2048):
    """Apply the existing Gaussian-trap solver to a single 3.6 µm step."""
    from copy import deepcopy
    from .layers.l3_rearrangement.transport import evaluate_transport, meets_constraints
    xyz = [[0.,0.,0.],[0.,3.6e-6,0.]]
    sites = [dict(atom_id=i,xyz_m=x,occupied=True,zone="gate") for i,x in zip(["a","b"],xyz)]
    geometry = dict(run_id="one_hop",geometry_success=True,demo_input=True,warnings=[],
                    upstream_missing_sources=[],atoms=sites,occupancy_initial=sites,
                    occupancy_final=[dict(sites[0],xyz_m=[3.6e-6,0.,0.]),sites[1]],
                    selected_pair=dict(atom_ids=["a","b"]),
                    moves=[dict(atom_id="a",move_index=0,start_xyz_m=xyz[0],end_xyz_m=[3.6e-6,0.,0.])])
    model = deepcopy(config)
    model["precision"].update(samples=samples,seed=seed)
    model["physical_parameters"]["temperature_k"] = 5e-6
    rows=[]
    for us in [10,15,20,25,30,40,50,60,80,100,125,150,205]:
        model["schedule"]["move_duration_s"]=us*1e-6
        result = evaluate_transport(geometry,model,False,include_trace=False)
        rows.append(dict(us=us,passed=meets_constraints(result,model["optimization"]["constraints"]),
                         offset_nm=result["metrics"]["target_cold_offset_max_m"]*1e9,
                         speed=result["metrics"]["target_cold_speed_max_m_s"],
                         retention=result["atoms"][0]["thermal"]["conditional_retention"]))
    return rows
