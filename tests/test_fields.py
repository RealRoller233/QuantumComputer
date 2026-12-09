import numpy as np
import pytest

from neutral_atom.fields import irradiance, magnetic_field, ray
from neutral_atom.io import load
from neutral_atom.runner import execute
from test_foundation import BASE


def test_axial_loop_and_current_scaling():
    points = np.array([[0.,0.,0.],[0.,0.,.03]])
    coil = dict(center_m=[0,0,0],normal=[0,0,1],radius_m=.02,ampere_turns=10)
    expected = 2*np.pi*1e-7*10*.02**2/(.02**2+points[:,2]**2)**1.5
    fields = magnetic_field(points,[coil],128)
    assert fields[:,2] == pytest.approx(expected,rel=1e-10)
    assert fields[:,:2] == pytest.approx(np.zeros((2,2)),abs=1e-12)
    assert magnetic_field(points,[dict(coil,ampere_turns=20)],128) == pytest.approx(2*fields)


def test_reflection_and_gaussian_profile():
    beam = load(BASE.with_name("apparatus.json"))["geometry"]["beams"][6]
    vertices,direction = ray(beam)
    assert vertices[-1] == pytest.approx([-.035,0,0])
    assert direction == pytest.approx([1,0,0])
    w = beam["waist_m"]
    points = np.array([[0,0,0],[0,0,w],[-.036,0,0]])
    intensity = irradiance(points,vertices[-1],direction,beam)
    assert intensity[0] == pytest.approx(2*beam["power_w"]/(np.pi*w*w))
    assert intensity[1]/intensity[0] == pytest.approx(np.exp(-2))
    assert intensity[2] == 0
    displaced = dict(beam,mirrors=[dict(beam["mirrors"][0],center_m=[-.035,0,.006])])
    with pytest.raises(ValueError,match="misses"):
        ray(displaced)


def test_field_products(tmp_path):
    out = tmp_path/"field-run"
    report = execute(BASE.with_name("apparatus.json"),out)
    fields = report["fields"]
    assert fields["mot_origin"]["bz_t"] == pytest.approx(0,abs=1e-12)
    assert fields["gate_site_fields"]["a1"]["x_m"] == pytest.approx(3.4e-6)
    assert fields["gate_site_fields"]["a1"]["tweezer_q1"] > fields["gate_site_fields"]["a1"]["tweezer_q0"]
    assert (out/"apparatus_fields.png").is_file()
