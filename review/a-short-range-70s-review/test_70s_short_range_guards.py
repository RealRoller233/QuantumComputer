import copy
import csv
import os
from pathlib import Path

import numpy as np
import pytest

from neutral_atom.io import read
from neutral_atom.rydberg import LOGICAL, expand_logical_correction
from neutral_atom.rydberg_70s import thermal_candidate
from neutral_atom.layers.l5_circuit.d_thermal import interactions as d_interactions

# Run from repo checkout root with PYTHONPATH=code;tests (or set REPO_ROOT).
ROOT = Path(os.environ.get("REPO_ROOT", Path.cwd()))


def _one_draw_setup(r_target_um):
    pkt = ROOT / "results/week2/a_thermal_handoff"
    fit = read(ROOT / "results/week2/l4_70s_candidate/fit.json")
    handoff = read(pkt / "inputs/bell_handoff.json")
    with (pkt / "70S_direct.csv").open(encoding="utf-8", newline="") as f:
        direct = list(csv.DictReader(f))
    d = copy.deepcopy(handoff["draws"][0])
    for atom in d["atoms"]:
        atom.update(retained=True, initially_bound=True, velocity_m_s=[0., 0., 0.])
    pos = [np.asarray(atom["xyz_m"], dtype=float) for atom in d["atoms"]]
    mid = 0.5 * (pos[0] + pos[1])
    unit = (pos[1] - pos[0]) / np.linalg.norm(pos[1] - pos[0])
    for atom, sign in zip(d["atoms"], (-1.0, 1.0), strict=True):
        atom["xyz_m"] = (mid + 0.5 * sign * r_target_um * 1e-6 * unit).tolist()
    h = copy.deepcopy(handoff)
    h["draws"] = [d]
    h["counts"] = dict(draws=1, initially_bound_pairs=1, retained_pairs=1)
    return fit, h, direct


def _run(fit, h, direct, rows):
    return thermal_candidate(
        fit, h, rows, direct,
        read(ROOT / "configs/machine/global_rydberg.json"),
        read(ROOT / "configs/machine/aod_bench_geometry.json"),
        read(ROOT / "examples/foundation/arrival.json"),
    )


@pytest.mark.parametrize("bad_v", ["-1e9", "0", "nan", "inf"])
def test_thermal_candidate_rejects_nonpositive_or_nonfinite_v1(bad_v):
    fit, h, direct = _one_draw_setup(3.6)
    rows = d_interactions(ROOT / "results/week1/l2_preparation", h, direct)
    rows[0]["V1_over_hbar_rad_s"] = bad_v
    with pytest.raises(ValueError, match="invalid retained ARC interaction row"):
        _run(fit, h, direct, rows)


@pytest.mark.parametrize("r_um, max_infid, min_infid", [
    (2.4, 1e-3, None),
    (5.15, None, 1e-3),
])
def test_thermal_candidate_outer_extension_branch(r_um, max_infid, min_infid):
    from test_rydberg import independent_global_propagator

    fit, h, direct = _one_draw_setup(r_um)
    rows = d_interactions(ROOT / "results/week1/l2_preparation", h, direct)
    assert rows[0]["source"] == "A_n200_extension"
    result = _run(fit, h, direct, rows)
    infid = result["summary"]["metrics"]["cz_average_state_infidelity_including_leakage"]
    if max_infid is not None:
        assert 0 <= infid < max_infid
    if min_infid is not None:
        assert infid > min_infid

    first = result["rows"][0]
    pulse = fit["pulse"]
    full = independent_global_propagator(
        np.array([first["rabi_0_rad_s"], first["rabi_1_rad_s"]]), first["interaction_rad_s"],
        np.array([first["effective_detuning_0_rad_s"], first["effective_detuning_1_rad_s"]]),
        pulse["duration_s"], pulse["phase_jump_rad"])
    correction = np.diag(np.exp(1j * np.asarray(pulse["local_phase_correction_rad"])))
    expected = (expand_logical_correction(correction) @ full)[:, LOGICAL]
    assert result["channels"][0] == pytest.approx(expected, abs=1e-12)
