import copy
from pathlib import Path

import pytest

from neutral_atom.io import read, write
from neutral_atom.layers.l3_rearrangement.b_adapter import read_geometry, write_geometry
from neutral_atom.rydberg_70s import candidate_records

ROOT = Path(__file__).resolve().parents[1]
SUCCESS = ROOT/"examples/contracts/d_rearrangement_success_v1.json"
FAILURE = ROOT/"examples/contracts/d_rearrangement_failed_v1.json"


def test_success_handoff_preserves_ordered_pair_coordinates_and_distance(tmp_path):
    handoff = write_geometry(SUCCESS, tmp_path/"handoff.json")
    gate = handoff["gate"]
    assert handoff["status"] == "geometry_ready_physics_pending"
    assert gate["atom_ids"] == ["A0005", "A0003"]
    assert [atom["site_id"] for atom in gate["atoms"]] == ["gate:r0c0", "gate:r0c1"]
    assert gate["distance_m"] == pytest.approx(3.6e-6, rel=1e-12)
    assert gate["basis_order"] == ["00", "01", "10", "11"]
    assert handoff["ready_for_physical_gate"] is False
    assert handoff["foundation_arrival_compatible"] is False
    assert set(handoff["unresolved"]) == {
        "arrival.velocity_m_s", "arrival.residual_phase_rad", "gate.event_ref", "gate.duration_s"}
    assert read(tmp_path/"handoff.json") == handoff


def test_failure_handoff_has_no_usable_gate_or_partial_plan():
    handoff = read_geometry(FAILURE)
    assert handoff["status"] == "rearrangement_failed"
    assert handoff["geometry_success"] is False
    assert handoff["failure_reason"] == "search_limit_reached"
    assert handoff["gate"] is None
    assert handoff["unresolved"] == ["geometry_success"]


def test_invalid_pair_order_distance_and_arrival_values_are_rejected(tmp_path):
    original = read(SUCCESS)
    mutations = []
    data = copy.deepcopy(original)
    data["selected_pair"]["atom_ids"].reverse()
    mutations.append(data)
    data = copy.deepcopy(original)
    data["selected_pair"]["distance_m"] *= 1.01
    mutations.append(data)
    data = copy.deepcopy(original)
    data["atoms"][0]["velocity_m_s"] = [0, 0, 0]
    mutations.append(data)
    for index, data in enumerate(mutations):
        path = tmp_path/f"invalid-{index}.json"
        write(path, data)
        with pytest.raises(ValueError):
            read_geometry(path)


def test_d_geometry_matches_70s_nominal_candidate_without_running_physical_gate():
    handoff = read_geometry(SUCCESS)
    fit = read(ROOT/"results/week2/l4_70s_candidate/fit.json")
    gate, _, _ = candidate_records(fit)
    assert handoff["gate"]["distance_m"] == pytest.approx(fit["distance_m"], rel=1e-12)
    assert gate["distance_m"] == pytest.approx(handoff["gate"]["distance_m"], rel=1e-12)
    assert handoff["ready_for_physical_gate"] is False
