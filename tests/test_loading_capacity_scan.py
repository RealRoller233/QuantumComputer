import pytest

from scripts.size_100_atom_loading import minimum_site_count, run_scan
from neutral_atom.layers.l2_preparation.statistics import resource_probability


def test_minimum_site_count_meets_probability_threshold_with_minimal_array():
    for probability, expected_sites in ((0.5, 235), (0.06728, 1841)):
        site_count = minimum_site_count(probability, 100, 0.99)
        assert site_count == expected_sites
        assert resource_probability(site_count, probability, 100) >= 0.99
        assert resource_probability(site_count - 1, probability, 100) < 0.99


def test_capacity_scan_is_seeded_and_reports_model_scope():
    first = run_scan([0.5], 100, 0.99, 1000, 1234)
    second = run_scan([0.5], 100, 0.99, 1000, 1234)
    assert first == second
    assert first["validation"] == "model_only_resource_screen"
    assert first["assumptions"]["transport_loss"] == "not modeled"
    assert first["assumptions"]["optical_power_fov_and_aod_scan"] == "not modeled"
    assert 0 <= first["results"][0]["monte_carlo_successes"] <= 1000


@pytest.mark.parametrize("probability", [0.0, -0.1, 1.1])
def test_minimum_site_count_rejects_invalid_loading_probability(probability):
    with pytest.raises(ValueError):
        minimum_site_count(probability, 100, 0.99)
