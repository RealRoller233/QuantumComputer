import csv
import inspect
import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))

from neutral_atom.layers.l2_preparation import arc_convergence, cooling, levels, loading, rydberg, tweezer, week1

MACHINE = json.loads((ROOT / "configs/machine/l2_preparation.json").read_text(encoding="utf-8"))
MODELS = json.loads((ROOT / "configs/knobs/l2_preparation_models.json").read_text(encoding="utf-8"))


def _zone():
    return loading.Zone("reservoir", 4, 4, 6.0, (0.0, 0.0))


def _gate():
    config = MACHINE["zones"][1]
    return loading.Zone(config["name"], config["rows"], config["cols"],
                        config["spacing_um"], tuple(config["origin_um"]))


def test_levels_match_steck_reference():
    for row in levels.cross_check():
        assert row["relative_deviation"] < 1e-2, row


def test_recoil_and_doppler_ordering():
    assert levels.recoil_temperature(levels.D2) < levels.doppler_temperature(levels.D2)


def test_mot_numeric_matches_analytic():
    t = np.linspace(0, 8.0, 200)
    assert cooling.mot_max_error(t, 1e8, 0.5) <= 1e-3


def test_mot_limits():
    assert cooling.mot_analytic(0.0, 1e8, 0.5) == pytest.approx(0.0)
    assert cooling.mot_analytic(1e6, 1e8, 0.5) == pytest.approx(2e8, rel=1e-9)


def test_temperature_limits():
    assert cooling.temperature(0.0, 1e-3, 2e-4, 5e-3) == pytest.approx(1e-3)
    assert cooling.temperature(1e3, 1e-3, 2e-4, 5e-3) == pytest.approx(2e-4)


def test_equilibrium_above_doppler_limit():
    assert MODELS["cooling"]["temperature_equilibrium_K"] >= levels.doppler_temperature(levels.D2)


def test_loading_extremes():
    zone = _zone()
    assert sum(r["occupied"] for r in loading.load_config([zone], 0.0, 42)) == 0
    assert sum(r["occupied"] for r in loading.load_config([zone], 1.0, 42)) == 16


def test_loading_seed_reproducible():
    zone = _zone()
    assert loading.load_config([zone], 0.5, 42) == loading.load_config([zone], 0.5, 42)


def test_loading_different_seed_differs():
    zone = _zone()
    assert loading.load_config([zone], 0.5, 42) != loading.load_config([zone], 0.5, 7)


def test_atom_id_unique_and_consistent_with_occupancy():
    records = loading.load_config([_zone()], 0.5, 42)
    ids = [r["atom_id"] for r in records if r["occupied"]]
    assert len(ids) == len(set(ids))
    assert all(r["atom_id"] == "" for r in records if not r["occupied"])


def test_atom_id_unique_across_multiple_zones():
    records = loading.load_config([_zone(), _gate()], 1.0, 42)
    ids = [r["atom_id"] for r in records]
    assert len(ids) == 20
    assert len(set(ids)) == 20


def test_zone_geometry():
    sites = _zone().sites()
    assert len(sites) == 16
    xs = sorted({site[1] for site in sites})
    assert np.allclose(np.diff(xs), 6.0)
    assert xs[0] == -9.0 and xs[-1] == 9.0


def test_occupancy_binomial_mean():
    zone = _zone()
    counts = [sum(r["occupied"] for r in loading.load_config([zone], 0.5, seed))
              for seed in range(200)]
    assert abs(np.mean(counts) - 8.0) < 0.5


def test_resource_check_uses_each_trial_not_mean():
    records = loading.load_config([_zone()], 1.0, 42)
    assert loading.occupancy_stats(records, "gate", 4)["resource_sufficient"] is True
    assert loading.occupancy_stats(records, "gate", 17)["resource_sufficient"] is False


def test_resource_check_excludes_target_zone_and_allows_explicit_sources():
    records = loading.load_config([_zone(), _gate()], 1.0, 42)
    stats = loading.occupancy_stats(records, "gate", 17)
    assert stats["n_atoms"] == 20
    assert stats["n_available_atoms"] == 16
    assert stats["source_zones"] == ["reservoir"]
    assert stats["resource_sufficient"] is False
    gate_only = loading.occupancy_stats(records, "gate", 4, source_zones=["gate"])
    assert gate_only["n_available_atoms"] == 4
    assert gate_only["resource_sufficient"] is True


def test_pair_distance_and_coordinates_come_from_gate_zone():
    gate = _gate()
    pair = loading.hardcoded_pair(gate)
    assert loading.pair_distance_um(pair) == pytest.approx(gate.spacing_um)
    for record, (site_id, x, y) in zip(pair, gate.sites()[:2]):
        assert record["site_id"] == site_id
        assert record["x_um"] == pytest.approx(x)
        assert record["y_um"] == pytest.approx(y)


def test_occupancy_csv_schema(tmp_path):
    records = loading.load_config([_zone()], 0.5, 42)
    path = tmp_path / "occupancy.csv"
    loading.write_occupancy_csv(records, path)
    with open(path, encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    assert set(rows[0]) == {"site_id", "zone", "x_um", "y_um", "z_um",
                            "occupied", "atom_id", "demo_input"}
    assert all(row["demo_input"] == "0" for row in rows)


def test_hardcoded_pair_is_flagged_demo():
    assert all(record["demo_input"] == 1 for record in loading.hardcoded_pair(_gate()))


def test_blockade_anchor_reproduces_reference_point():
    c6 = rydberg.implied_c6_GHz_um6()
    assert rydberg.v_over_omega(3.6, c6) == pytest.approx(34.0, rel=1e-9)


def test_blockade_r6_scaling():
    c6 = rydberg.implied_c6_GHz_um6()
    assert rydberg.v_over_omega(3.0, c6) / rydberg.v_over_omega(6.0, c6) == pytest.approx(64.0, rel=1e-9)


def test_blockade_radius_definition():
    c6 = rydberg.implied_c6_GHz_um6()
    radius = rydberg.blockade_radius_um(c6)
    assert rydberg.v_over_omega(radius, c6) == pytest.approx(1.0, rel=1e-9)


def test_c6_fit_recovers_known_synthetic_curve():
    r = np.linspace(2.0, 8.0, 25)
    expected_c6 = 638.583789
    expected_offset = 0.0015919
    detuning = expected_c6 / r**6 + expected_offset
    fit, fitted = rydberg.fit_c6_curve(r, detuning)
    assert fit["c6_GHz_um6"] == pytest.approx(expected_c6, rel=1e-10)
    assert fit["offset_GHz"] == pytest.approx(expected_offset, rel=1e-10)
    assert np.max(np.abs(fitted - detuning)) < 1e-10


def test_arc_real_geometry_record_matches_machine_config():
    path = ROOT / MACHINE["rydberg"]["arc_record"]
    data = json.loads(path.read_text(encoding="utf-8"))
    records = {record["tag"]: record for record in data["arc"]}
    selected = records[MACHINE["rydberg"]["arc_preferred_tag"]]
    assert selected["config"]["theta"] == pytest.approx(np.pi / 2)
    assert records["theta0"]["c6_GHz_um6"] == pytest.approx(638.5839175214894, rel=1e-12)
    assert selected["c6_GHz_um6"] == pytest.approx(638.6959204254151, rel=1e-12)
    assessment = json.loads((ROOT / MACHINE["rydberg"]["arc_assessment"]).read_text(encoding="utf-8"))
    assert assessment["c6_candidate_GHz_um6"] == pytest.approx(MACHINE["rydberg"]["c6_GHz_um6"], rel=1e-12)
    assert assessment["c6_fit_range_um"] == [6.0, 8.0]
    assert assessment["c6_status"] == "numerically_converged_within_10pct"
    direct = {item["R_um"]: item["v_over_omega"] for item in assessment["direct_blockade"]}
    assert direct[3.6] == pytest.approx(74.48077024045253, rel=1e-9)
    assert direct[6.0] == pytest.approx(4.060662783702141, rel=1e-9)


def test_arc_supports_gate_but_not_six_um_reservoir_for_rydberg_gate():
    c6 = MACHINE["rydberg"]["c6_GHz_um6"]
    omega = MACHINE["rydberg"]["omega_rabi_Hz"]
    assert rydberg.v_over_omega(3.6, c6, omega) >= 20
    assert rydberg.v_over_omega(6.0, c6, omega) < 20


def test_blockade_csv_separates_local_c6_model_from_direct_detuning():
    with open(ROOT / "results/week1/l2_preparation/blockade_vs_spacing.csv", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    gate = next(row for row in rows if float(row["R_um"]) == 3.6)
    assert float(gate["V_over_Omega_ARC"]) == pytest.approx(87.07171600048238, rel=1e-9)
    assert float(gate["V_over_Omega_ARC_direct"]) == pytest.approx(74.48077024045253, rel=1e-9)
    assert float(gate["V_over_Omega_ARC"]) != pytest.approx(float(gate["V_over_Omega_ARC_direct"]), rel=1e-3)


def _synthetic_convergence_record(label, scale):
    rows = []
    for r in arc_convergence.R_GRID_UM:
        detuning = scale * (638.6959204254151 / r**6 + 0.0015909720584563409)
        rows.append({"R_um": r, "detuning_GHz": detuning, "pair_state_weight": 0.5})
    return {
        "label": label,
        "status": "computed",
        "direct": arc_convergence.direct_observables(rows),
        "local_fits": arc_convergence.local_fits(rows),
    }


def test_convergence_analysis_recovers_direct_observables():
    record = _synthetic_convergence_record("synthetic", 1.0)
    direct = next(item for item in record["direct"] if item["R_um"] == 3.6)
    expected = 638.6959204254151 / 3.6**6 + 0.0015909720584563409
    assert direct["detuning_GHz"] == pytest.approx(expected, rel=1e-12)
    assert direct["v_over_omega"] == pytest.approx(expected * 1e9 / 4.51e6, rel=1e-12)
    fit = next(item for item in record["local_fits"] if item["fit_min_um"] == 6.0)
    assert fit["c6_GHz_um6"] == pytest.approx(638.6959204254151, rel=1e-9)


def test_convergence_analysis_detects_known_good_and_bad_cases():
    records = [
        _synthetic_convergence_record("baseline_n400", 1.0),
        _synthetic_convergence_record("baseline_n200", 1.01),
        _synthetic_convergence_record("n_range4", 1.02),
        _synthetic_convergence_record("l_range4", 1.0),
        _synthetic_convergence_record("energy35", 1.2),
    ]
    result = arc_convergence.add_convergence_comparison(records)
    variants = {item["label"]: item for item in result["variants"]}
    assert variants["baseline_n200"]["pass"] is True
    assert variants["n_range4"]["pass"] is True
    assert variants["l_range4"]["pass"] is True
    assert variants["energy35"]["pass"] is False
    assert result["status"] == "not_converged_or_incomplete"


def test_assessment_preserves_candidate_and_convergence_warning():
    records = [
        _synthetic_convergence_record("baseline_n400", 1.0),
        _synthetic_convergence_record("baseline_n200", 1.0),
        _synthetic_convergence_record("n_range4", 1.0),
        _synthetic_convergence_record("l_range4", 1.0),
        _synthetic_convergence_record("energy35", 1.2),
    ]
    convergence = arc_convergence.add_convergence_comparison(records)
    payload = {"run_id": "synthetic", "theta": np.pi / 2, "records": records, "convergence": convergence}
    assessment = arc_convergence.build_assessment(payload)
    assert assessment["c6_candidate_GHz_um6"] == pytest.approx(638.6959204254151, rel=1e-9)
    assert assessment["c6_fit_range_um"] == [6.0, 8.0]
    assert assessment["c6_status"] == "candidate_not_converged"
    assert assessment["preferred_gate_input"] == "direct ARC level detuning at the actual atom coordinates"


def test_preparation_summary_contains_evaluation_endpoints_and_resource_semantics():
    preparation = json.loads((ROOT / "results/week1/l2_preparation/preparation.json").read_text(encoding="utf-8"))
    cooling_summary = preparation["cooling"]
    assert cooling_summary["mot_evaluation_duration_s"] == 8.0
    assert cooling_summary["temperature_evaluation_duration_ms"] == 30.0
    assert cooling_summary["mot_final_numeric_atoms"] == pytest.approx(cooling_summary["mot_final_analytic_atoms"], rel=1e-9)
    assert cooling_summary["temperature_final_uK"] == pytest.approx(201.9830017413331)
    assert preparation["loading"]["source_zones"] == ["reservoir"]
    assert preparation["loading"]["n_available_atoms"] == 7


def test_plotting_entrypoint_requires_only_run_directory():
    assert list(inspect.signature(week1.make_plots).parameters) == ["out"]


def test_arc_fit_provenance_is_complete_and_internally_consistent():
    path = ROOT / MACHINE["rydberg"]["arc_record"]
    data = json.loads(path.read_text(encoding="utf-8"))
    assert data["schema"] == "neutral_atom/arc-c6-v2"
    assert data["basis_convergence"] == "pending"
    assert data["elapsed_s"] >= max(data["per_angle_elapsed_s"].values())
    for record in data["arc"]:
        config = record["config"]
        fit = record["fit"]
        assert config["r_min_um"] == 2.0 and config["r_max_um"] == 8.0
        assert config["n_points"] == 25
        assert config["arc_version"] == "3.10.2"
        assert fit["n_fit_points"] == config["n_points"]
        assert fit["c6_GHz_um6"] == pytest.approx(record["c6_GHz_um6"], rel=1e-10)
        assert 0 < fit["min_pair_state_weight"] <= 1.0
        assert np.isfinite(fit["rms_residual_GHz"])
        for name in record["artifacts"]:
            assert (path.parent / name).is_file(), name


def test_tweezer_power_scales_linearly_with_depth():
    shallow = tweezer.GaussianTweezer(850e-9, 1e-6, 1e-3)
    deep = tweezer.GaussianTweezer(850e-9, 1e-6, 2e-3)
    assert deep.power_W / shallow.power_W == pytest.approx(2.0, rel=1e-9)


def test_tweezer_red_detuning_gives_attractive_trap():
    trap = tweezer.GaussianTweezer(850e-9, 1e-6, 1e-3)
    assert trap.power_W > 0
    assert trap.radial_frequency_rad_s() > trap.axial_frequency_rad_s()


def test_tweezer_waist_smaller_than_gate_spacing():
    trap = tweezer.GaussianTweezer(850e-9, 1e-6, 1e-3)
    assert 2 * trap.waist_m * 1e6 < MACHINE["zones"][1]["spacing_um"]
