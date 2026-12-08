import numpy as np
import pytest

from neutral_atom.io import read
from neutral_atom.runner import execute
from neutral_atom.transport import trajectory
from test_foundation import BASE


def test_transport_stationary_and_converged():
    stationary=trajectory(0,100e-6,.2e-6,.9e-6,.0007)
    assert np.all(stationary["offset"] == 0)
    assert stationary["final_energy_k"] == 0
    baseline=trajectory(2.6e-6,20e-6,.2e-6,.9e-6,.0007)
    fine=trajectory(2.6e-6,20e-6,.2e-6,.9e-6,.0007,rtol=1e-11)
    assert baseline["velocity"][-1] == pytest.approx(fine["velocity"][-1],abs=1e-8)
    assert baseline["final_energy_k"] == pytest.approx(fine["final_energy_k"],rel=1e-5)


def test_motion_reaches_gate(tmp_path):
    result=execute(BASE.with_name("transport_apparatus.json"),tmp_path/"run")
    out=tmp_path/"run"
    motion=read(out/"L3"/"gate_arrival.json")
    gate=read(out/"L4"/"rydberg_gate.json")
    a1=motion["atoms"][1]
    assert gate["distance_m"] == pytest.approx(a1["xyz_m"][0],abs=1e-14)
    effective_k=2*np.pi*(1/420e-9-1/1013e-9)
    assert gate["doppler_rad_s"][1] == pytest.approx(effective_k*a1["velocity_m_s"][0])
    assert gate["doppler_rad_s"][0] == 0
    assert "transport" in result


def test_thermal_motion_stationary_energy_and_cold_limit():
    from scipy.constants import Boltzmann
    from neutral_atom.transport import thermal_ensemble, RB87_MASS_KG
    bound,offset,velocity,energy=thermal_ensemble(0,100e-6,0,.9e-6,.0007,5e-6,256,7)
    assert bound.all()
    assert np.std(velocity) == pytest.approx(np.sqrt(Boltzmann*5e-6/RB87_MASS_KG),rel=.2)
    fine=thermal_ensemble(0,100e-6,0,.9e-6,.0007,5e-6,256,7,steps_per_period=320)
    assert energy == pytest.approx(fine[3],abs=1e-8)
    _,offset,velocity,_=thermal_ensemble(2.6e-6,100e-6,0,.9e-6,.0007,0,2,7)
    cold=trajectory(2.6e-6,100e-6,0,.9e-6,.0007)
    assert offset == pytest.approx([cold["offset"][-1]]*2,abs=2e-11)
    assert velocity == pytest.approx([cold["velocity"][-1]]*2,abs=4e-6)
