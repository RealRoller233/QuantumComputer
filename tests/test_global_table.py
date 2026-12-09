import numpy as np
import pytest

from neutral_atom.fields import validate_table
from neutral_atom.global_gate import propagate
from neutral_atom.io import load,read
from neutral_atom.runner import execute
from test_foundation import BASE


def test_global_same_phase_collapses_to_one_long_pulse():
    two=propagate([1,1],4,[0,0],1,0)
    long=propagate([1,1],4,[0,0],1,2*np.pi)
    assert two == pytest.approx(long,abs=1e-12)
    dark=propagate([0,0],4,[0,0],1,.5)
    assert dark == pytest.approx(np.eye(4),abs=1e-12)


def test_table_rejects_component_below_surface():
    geom=load(BASE.with_name("table_apparatus.json"))["geometry"]
    assert validate_table(geom)["top_z_m"] == pytest.approx(-.123)
    geom["components"][0]["xyz_m"][2] = -.13
    with pytest.raises(ValueError,match="intersects optical table"):
        validate_table(geom)


def test_table_gate_uses_thermal_average(tmp_path):
    out=tmp_path/"run"
    result=execute(BASE.with_name("table_apparatus.json"),out)
    gate=read(out/"L4/rydberg_gate.json")
    thermal=result["thermal_gate"]
    assert gate["addressing"]["model"] == "simultaneous global drive"
    assert thermal["retained_pairs"] == 2048
    assert all(x>0 for x in thermal["doppler_std_hz"])
    assert thermal["metrics"]["cz_process_overlap_including_leakage"] < gate["metrics"]["cz_process_overlap_including_leakage"]
    assert result["qec_status"] == "conditional_pauli_twirl_validated"
    assert result["comparison"]["gate_noise_model"] == "conditional_independent_pauli_channel_2_after_cx"
    assert (out/"L5/comparison.json").exists()


def test_old_no_address_result_against_single_matrix_exponential():
    from scipy.linalg import expm
    from neutral_atom.bell import H, I, PLUS
    from neutral_atom.rydberg import blockade_operator

    w = [1.,.99998]
    detuning = [0.,-.0001]
    radius,distance = 4.3,3.4
    projector = np.diag([0.,0.,1.])
    x = np.zeros((3,3))
    x[1,2] = x[2,1] = 1
    identity = np.eye(3)
    h = ((radius/distance)**6*np.kron(projector,projector)
         + np.kron(w[0]*x/2-detuning[0]*projector,identity)
         + np.kron(identity,w[1]*x/2-detuning[1]*projector))
    ix = np.ix_([0,1,3,4],[0,1,3,4])
    expected = np.diag([1,-1,-1,1])@expm(-4j*np.pi*h)[ix]
    actual = blockade_operator(w,1.,radius,distance,pulse_detunings=[detuning]*3)
    assert actual == pytest.approx(expected,abs=1e-12)
    output = np.kron(I,H) @ actual @ np.full(4,.5)
    assert abs(PLUS @ output)**2/np.vdot(output,output).real < .05
