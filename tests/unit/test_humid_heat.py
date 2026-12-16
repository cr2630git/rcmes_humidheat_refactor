import numpy as np
import pytest

from rcmes.definitions.humid_heat import (
    annual_percentile_mask,
    humid_heat_score,
    previous_day_percentiles,
    select_humid_heat_days,
)


def test_previous_day_handles_year_boundary_and_leap_year():
    values = np.full((366, 3), np.nan)
    values[364, 0] = 81
    values[364, 1] = 82
    values[0, :] = [75, 76, 77]

    previous = previous_day_percentiles(values, start_year=2001)

    assert np.isnan(previous[0, 0])
    assert previous[0, 1] == 81  # 2001 was not a leap year
    assert previous[0, 2] == 82  # 2002 was not a leap year
    assert previous[1, 1] == 76


def test_high_and_low_complexity_scores_match_definition():
    today = np.array([80, 90, 74, np.nan])
    yesterday = np.array([70, 95, 50, 20])

    high = humid_heat_score(today, yesterday, complexity="high")
    low = humid_heat_score(today, yesterday, complexity="low")

    np.testing.assert_array_equal(high[:3], [90, 85, np.nan])
    np.testing.assert_array_equal(low[:3], [np.nan, 90, np.nan])


def test_historical_cutoff_adjustment_and_all_day_selection():
    scores = np.full((365, 1), np.nan)
    scores[100:200, 0] = np.arange(100, dtype=float)
    selected = select_humid_heat_days(
        scores,
        season_slice=slice(100, 200),
        expected_season_days=100,
    )

    assert selected.valid_season_fraction == 1
    assert selected.quantile_probability == pytest.approx(0.88)
    assert selected.cutoff == pytest.approx(87.5)
    np.testing.assert_array_equal(
        selected.mask[100:200, 0], np.arange(100) >= 87.5
    )


def test_selection_with_no_valid_season_values_returns_empty_mask():
    selected = select_humid_heat_days(
        np.full((365, 2), np.nan),
        season_slice=slice(100, 200),
        expected_season_days=100,
    )

    assert np.isnan(selected.cutoff)
    assert selected.valid_season_fraction == 0
    assert not selected.mask.any()


def test_annual_percentile_mask_uses_hazen_and_skips_missing_days():
    values = np.array(
        [
            [[1.0, 4.0], [1.0, np.nan], [2.0, 6.0], [3.0, 8.0]],
            [[np.nan, np.nan], [np.nan, np.nan], [np.nan, np.nan], [np.nan, np.nan]],
        ]
    )

    selected = annual_percentile_mask(values, percentile=50, day_axis=1)

    np.testing.assert_array_equal(
        selected[0],
        [[False, False], [False, False], [True, True], [True, True]],
    )
    assert not selected[1].any()
