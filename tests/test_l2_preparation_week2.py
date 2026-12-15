import json
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.stats import binom

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))

from neutral_atom.layers.l2_preparation import loading, optimization, statistics

MACHINE = json.loads((ROOT / "configs/machine/l2_preparation.json").read_text(encoding="utf-8"))
STAT_CONFIG = json.loads((ROOT / "configs/knobs/l2_preparation_week2_statistics.json").read_text(encoding="utf-8"))
OPT_CONFIG = json.loads((ROOT / "configs/knobs/l2_preparation_week2_optimization.json").read_text(encoding="utf-8"))
ASSESSMENT = json.loads((ROOT / "results/week1/l2_preparation/arc_assessment.json").read_text(encoding="utf-8"))


def _zone():
    return loading.Zone("reservoir", 4, 4, 6.0, (0.0, 0.0))


def _trials(p_values=(0.5,), n_trials=40):
    return statistics.generate_trials(_zone(), p_values, n_trials, 12345, 4)


def test_wilson_interval_known_symmetric_example():
    low, high = statistics.wilson_interval(5, 10)
    assert low == pytest.approx(0.23659309051256400056, rel=1e-12)
    assert high == pytest.approx(0.76340690948743599944, rel=1e-12)


def test_wilson_interval_all_failure_and_all_success():
    low0, high0 = statistics.wilson_interval(0, 10)
    low1, high1 = statistics.wilson_interval(10, 10)
    assert low0 == 0.0 and high1 == 1.0
    assert high0 == pytest.approx(0.27753279986288920453, rel=1e-12)
    assert low1 == pytest.approx(0.72246720013711079547, rel=1e-12)


def test_wilson_rejects_invalid_counts():
    with pytest.raises(ValueError):
        statistics.wilson_interval(1, 0)
    with pytest.raises(ValueError):
        statistics.wilson_interval(11, 10)
    with pytest.raises(TypeError):
        statistics.wilson_interval(0.5, 10)


def test_resource_probability_matches_binomial_tail_and_limits():
    assert statistics.resource_probability(16, 0.5, 4) == pytest.approx(binom.sf(3, 16, 0.5), rel=1e-14)
    assert statistics.resource_probability(16, 0.0, 4) == 0.0
    assert statistics.resource_probability(16, 1.0, 4) == 1.0
    assert statistics.resource_probability(16, 0.5, 17) == 0.0
    assert statistics.resource_probability(16, 0.5, 0) == 1.0


def test_batch_trials_are_reproducible_and_formal_not_demo():
    first = _trials((0.3, 0.5), 20)
    second = _trials((0.3, 0.5), 20)
    assert [statistics.public_trial_row(row) for row in first] == [statistics.public_trial_row(row) for row in second]
    assert np.array_equal(first[0]["occupied"], second[0]["occupied"])
    records = statistics.records_for_trial(_zone(), first[0])
    assert all(record["demo_input"] == 0 for record in records)


def test_batch_p0_and_p1_limits():
    trials = _trials((0.0, 1.0), 8)
    assert all(row["n_atoms"] == 0 and not row["resource_sufficient"] for row in trials[:8])
    assert all(row["n_atoms"] == 16 and row["resource_sufficient"] for row in trials[8:])


def test_atom_ids_are_unique_across_trials_and_sites():
    trials = _trials((0.5,), 3)
    records = [record for trial in trials for record in statistics.records_for_trial(_zone(), trial)]
    ids = [record["atom_id"] for record in records if record["occupied"]]
    assert len(ids) == len(set(ids))
    for trial in trials:
        trial_records = statistics.records_for_trial(_zone(), trial)
        assert sum(record["occupied"] for record in trial_records) == trial["n_atoms"]
        assert all(not record["occupied"] or record["atom_id"] for record in trial_records)


def test_summary_has_counts_intervals_theory_and_half_split():
    trials = _trials((0.5,), 100)
    summary = statistics.summarize_trials(trials)[0]
    assert summary["n_trials"] == 100
    assert summary["resource_successes"] == sum(row["resource_sufficient"] for row in trials)
    assert 0 <= summary["resource_wilson_low"] <= summary["resource_success_rate"] <= summary["resource_wilson_high"] <= 1
    assert summary["theoretical_mean_atoms"] == 8.0
    assert summary["theoretical_variance_atoms"] == 4.0
    assert summary["half_split_absolute_difference"] >= 0
    assert summary["resource_success_rate"] == pytest.approx(
        (summary["first_half_resource_rate"] + summary["second_half_resource_rate"]) / 2)


def test_count_distribution_matches_trials_and_binomial():
    trials = _trials((0.5,), 100)
    rows = statistics.count_distribution(trials, 0.5)
    assert sum(row["occurrences"] for row in rows) == 100
    assert sum(row["empirical_probability"] for row in rows) == pytest.approx(1.0)
    assert sum(row["theoretical_probability"] for row in rows) == pytest.approx(1.0)
    assert sum(row["n_atoms"] * row["occurrences"] for row in rows) == sum(row["n_atoms"] for row in trials)


def test_gate_selection_uses_direct_arc_and_not_local_extrapolation():
    selected, candidates = optimization.select_gate_candidate(ASSESSMENT, 1.0, OPT_CONFIG["gate"])
    assert selected["R_um"] == 3.6
    assert selected["v_over_omega"] == pytest.approx(74.48077024045253, rel=1e-12)
    by_r = {row["R_um"]: row for row in candidates}
    assert by_r[4.5]["feasible"] is True
    assert by_r[6.0]["feasible"] is False


def test_tweezer_depth_selection_is_minimum_power_passing_ratio():
    selected, rows = optimization.screen_tweezer_depths(MACHINE, OPT_CONFIG["tweezer"])
    assert selected["depth_mK"] == 1.0
    assert selected["temperature_to_depth_ratio"] == pytest.approx(0.2)
    assert selected["total_power_all_sites_mW"] == pytest.approx(32.64849506708607, rel=1e-12)
    assert next(row for row in rows if row["depth_mK"] == 0.75)["feasible"] is False
    assert min(row["total_power_all_sites_mW"] for row in rows if row["feasible"]) == selected["total_power_all_sites_mW"]


def test_tweezer_optimization_does_not_silently_change_fixed_waist_or_wavelength():
    config = dict(OPT_CONFIG["tweezer"])
    config["fixed_waist_um"] = 0.8
    with pytest.raises(ValueError):
        optimization.screen_tweezer_depths(MACHINE, config)


def test_optimization_result_explicitly_marks_non_optimized_parameters():
    result = optimization.build_optimization(MACHINE, ASSESSMENT, OPT_CONFIG)
    assert result["selected"]["gate_spacing_um"] == 3.6
    assert result["selected"]["tweezer_depth_mK"] == 1.0
    assert any("p_load" in item for item in result["not_optimized"])
    assert result["validation"] == "physical_validation_pending"
    assert len(result["temperature_depth_grid"]) == 18
