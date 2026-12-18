import json
from pathlib import Path

import numpy as np
import pytest

from neutral_atom.array_lab import compact, experiment, ghz, layout

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize("side,width", [(4,2),(8,4),(14,8),(20,10)])
def test_replay(side,width):
    rng = np.random.default_rng(28)
    targets = set(layout(side,width)[0])
    for _ in range(25):
        occupied=set(rng.choice(side**2,size=width**2+2,replace=False))
        moves=compact(side,width,occupied)
        assert len(moves)<=len(compact(side,width,occupied,False,False))
        for a,b in moves:
            assert a in occupied and b not in occupied
            assert abs(a%side-b%side)+abs(a//side-b//side)==1
            occupied.remove(a)
            occupied.add(b)
        assert targets <= occupied
        assert len(occupied)==width**2+2


def test_empty_and_full():
    assert experiment(8,4,0,42,5)["example"] is None
    assert experiment(8,4,1,42,5)["mean_moves"]==[0]*4
    with pytest.raises(ValueError):
        experiment(8,9,.5,42)


def test_ideal_ghz():
    mapping = {"cz_conditional_pauli_probabilities":{x+y:float(x+y=="II") for x in "IXYZ" for y in "IXYZ"},
               "survival_probability":1.}
    result=ghz(10,mapping,42,1000)
    assert result["gates"]==99 and result["layers"]==18
    assert result["x_even"]["rate"]==result["z_agreement"]["rate"]==1
    assert 400<result["all_zero"]<600


def test_saved_trials():
    report=json.loads((ROOT/"results/atomlab/performance.json").read_text())
    for profile in report["profiles"].values():
        assert len(profile["seeds"])+len(profile["failures"])==5
        assert 42 not in profile["seeds"]
        assert profile["bell"]["total"]==len(profile["rates"])*20000
        assert profile["bell"]["rate"]==pytest.approx(np.mean(profile["rates"]))
