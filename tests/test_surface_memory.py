import json

import pytest

from ui.lab import qec_args
from ui.qec_run import run


def test_ideal_surface_memory():
    result = run(rounds=1, shots=1000, model="ideal")
    assert result["bare"] == 0
    assert [code["atoms"] for code in result["codes"]] == [17, 49, 97]
    for code in result["codes"]:
        for basis in code["bases"].values():
            assert basis["decoded"]["errors"] == basis["raw"]["errors"] == 0
            assert basis["decoded"]["wilson95"][1] > 0
            assert not basis["examples"]


def test_decoder_replay():
    result = run(shots=1000, model="stress", measurement=.02)
    assert result == run(shots=1000, model="stress", measurement=.02)
    assert .02 < result["bare"] < .023
    for code in result["codes"]:
        for basis in code["bases"].values():
            assert basis["decoded"]["shots"] == 1000
            for label, sample in basis["examples"].items():
                assert (sample["prediction"] != sample["actual"]) == (label == "failed")
                for x, y, t in sample["events"]:
                    assert [x, y] in code["layout"] and 0 <= t <= 3
    assert "failed" in result["codes"][0]["bases"]["x"]["examples"]


def test_qec_inputs():
    options = dict(model="cold", rounds=3, shots=1000, seed=42, measurement=0.)
    assert json.loads(qec_args(options)[0]) == options
    for key, value in dict(model="unknown", rounds=16, shots=100001, seed=True,
                           measurement=float("nan")).items():
        with pytest.raises(ValueError):
            qec_args({**options, key: value})


def test_physical_source_and_leakage_budget():
    from ui.qec_run import physical_source
    for model, source in (("camera", "ce_cold"), ("optimized", "optimized70")):
        result = run(model=model, shots=1000)
        assert result["camera_proxy"]
        assert result["measurement"] == pytest.approx(124.5/2048 if model == "camera" else 135/4096)
        assert result["round_us"] == pytest.approx((150 if model == "camera" else 95)+4*.30241763389249905)
        assert result["bare"] > result["measurement"]
        assert [c["cx_count"] for c in result["codes"]] == [72, 240, 504]
        assert result["codes"][2]["no_leakage_estimate"] == pytest.approx((1-result["physical"]["leakage"])**504)
        assert result["gate_probability"] == pytest.approx(sum(physical_source(source)[0]["pauli2"]))
        linked = run(model="active", source=source, shots=1000)
        assert linked["codes"] == result["codes"]
    assert physical_source("ce")[1]["retained"] == 482


def test_assumptions_and_bad_sources():
    from ui.qec_run import camera_flip, physical_source
    stress = run(model="stress", rounds=1, shots=1000, idle_hz=0, round_us=50)
    assert stress["gate_probability"] == .01 and stress["physical"] is None
    assert stress["bare"] == 0 and stress["duration_us"] == pytest.approx(50)
    assert stress["codes"][0]["no_leakage_estimate"] is None
    options = dict(model="active", rounds=3, shots=1000, seed=42, measurement=0., source="ce")
    for patch in (dict(source="../ce"), dict(source=""), dict(idle_hz=True),
                  dict(round_us=float("inf")), dict(model="stress")):
        with pytest.raises(ValueError):
            qec_args({**options, **patch})
    with pytest.raises(ValueError):
        physical_source("../ce")
    with pytest.raises(ValueError):
        camera_flip(dict(calibration_counts=[[1]], basis=[]))


def test_held_out_summary():
    from ui.qec_run import audit_summary, read
    for name, model in (("best70", "optimized"), ("cold70", "camera")):
        rows = read("results/atomlab/qec_audit.json")[name]["trials"]
        assert len({r["thermal_seed"] for r in rows}) == 5
        assert audit_summary(rows) == read(f"results/atomlab/qec_{model}.json")["audit"]
        with pytest.raises(ValueError):
            audit_summary(rows + [dict(error="missing transport")])
