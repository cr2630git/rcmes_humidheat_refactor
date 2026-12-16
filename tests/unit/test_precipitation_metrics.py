import numpy as np
import pytest

from rcmes.metrics.precipitation import hourly_to_daily_precipitation


def test_hourly_accumulations_sum_to_daily_totals_in_meters():
    times = np.arange(
        np.datetime64("2001-01-01T01", "h"),
        np.datetime64("2001-01-03T01", "h"),
        np.timedelta64(1, "h"),
    )
    values = np.full((48, 2), 0.001)
    daily, days = hourly_to_daily_precipitation(values, times)

    np.testing.assert_allclose(daily, np.full((2, 2), 0.024))
    np.testing.assert_array_equal(
        days, np.array(["2001-01-01", "2001-01-02"], dtype="datetime64[D]")
    )


def test_hourly_daily_totals_require_all_24_hours():
    times = np.arange(
        np.datetime64("2001-01-01T01", "h"),
        np.datetime64("2001-01-02T01", "h"),
        np.timedelta64(1, "h"),
    )
    values = np.full((24, 1, 1), 0.001)
    values[3, 0, 0] = np.nan

    daily, _ = hourly_to_daily_precipitation(values, times)

    assert np.isnan(daily[0, 0, 0])


def test_hourly_daily_totals_reject_irregular_or_misaligned_times():
    times = np.arange(
        np.datetime64("2001-01-01T01", "h"),
        np.datetime64("2001-01-02T01", "h"),
        np.timedelta64(1, "h"),
    )
    values = np.ones(24)
    times[4] += np.timedelta64(1, "h")
    with pytest.raises(ValueError, match="consecutive hourly"):
        hourly_to_daily_precipitation(values, times)

    times = np.arange(
        np.datetime64("2001-01-01T00", "h"),
        np.datetime64("2001-01-02T00", "h"),
        np.timedelta64(1, "h"),
    )
    with pytest.raises(ValueError, match="01:00 UTC"):
        hourly_to_daily_precipitation(values, times)
