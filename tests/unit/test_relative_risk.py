import numpy as np
import pytest

from rcmes.analysis.relative_risk import derive_relative_risk


def test_relative_risk_matches_across_year_and_trial_formula():
    humid_heat = np.array([[4, 8], [2, 6]], dtype=float)
    observed = np.array([[2, 4], [1, 3]], dtype=float)
    random = np.array([[0.1, 0.3], [0.3, 0.5]], dtype=float)

    result = derive_relative_risk(humid_heat, observed, random)

    np.testing.assert_allclose(result.observed_fraction, [0.5, 0.5])
    np.testing.assert_allclose(result.random_fraction, [0.2, 0.4])
    np.testing.assert_allclose(result.relative_risk, [2.5, 1.25])


def test_zero_or_missing_denominators_produce_nan_not_infinity():
    result = derive_relative_risk(
        humid_heat_count=[
            [np.nan, 0, 4],
            [np.nan, 0, 4],
            [np.nan, 0, 4],
        ],
        observed_associated_count=[
            [np.nan, 0, 2],
            [np.nan, 0, 2],
            [np.nan, 0, 2],
        ],
        random_associated_fraction=[[0.2, 0, 0.25], [0.2, 0, 0.25]],
        year_axis=0,
    )

    assert np.isnan(result.relative_risk[0])
    assert np.isnan(result.relative_risk[1])
    assert result.relative_risk[2] == pytest.approx(2)


def test_dimension_mismatch_is_reported():
    with pytest.raises(ValueError, match="match"):
        derive_relative_risk([[1, 2]], [[1, 2]], np.ones((3, 2)))
