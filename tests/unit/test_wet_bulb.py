import numpy as np
import pytest

from rcmes.metrics.wet_bulb import (
    davies_jones_wet_bulb,
    three_hourly_to_daily_max,
)


def test_davies_jones_is_pressure_dependent_and_bounded_by_t_and_td():
    temperature = np.array([31.0, 20.0])
    dewpoint = np.array([26.57, 10.0])
    pressure = np.array([101325.0, 85000.0])

    wet_bulb = davies_jones_wet_bulb(temperature, dewpoint, pressure)
    sea_level_result = davies_jones_wet_bulb(31.0, 26.57, 101325.0)
    high_elevation_result = davies_jones_wet_bulb(31.0, 26.57, 85000.0)

    assert np.all(wet_bulb <= temperature)
    assert np.all(wet_bulb >= dewpoint)
    assert float(sea_level_result) != pytest.approx(float(high_elevation_result))


def test_saturated_air_returns_dry_bulb_and_invalid_inputs_return_nan():
    wet_bulb = davies_jones_wet_bulb(
        [25.0, 20.0, np.nan],
        [25.0, 21.0, 10.0],
        [101325.0, 101325.0, 101325.0],
    )

    assert wet_bulb[0] == pytest.approx(25.0, abs=1e-8)
    assert np.isnan(wet_bulb[1:]).all()


def test_roundoff_supersaturation_is_treated_as_saturated():
    wet_bulb = davies_jones_wet_bulb(
        [10.0, 10.0, 10.0],
        [9.995, 10.005, 10.02],
        [101325.0, 101325.0, 101325.0],
    )

    assert wet_bulb[0] == pytest.approx(10.0, abs=1e-8)
    assert wet_bulb[1] == pytest.approx(10.0, abs=1e-8)
    assert np.isnan(wet_bulb[2])


def test_three_hour_to_daily_matches_paired_means_then_nan_omitting_max():
    values = np.array(
        [
            1.0,
            3.0,
            5.0,
            7.0,
            9.0,
            11.0,
            13.0,
            15.0,
            np.nan,
            1.0,
            2.0,
            3.0,
            4.0,
            5.0,
            6.0,
            7.0,
        ]
    )

    daily = three_hourly_to_daily_max(values)

    np.testing.assert_array_equal(daily, [14.0, 6.5])


def test_three_hour_to_daily_rejects_incomplete_days():
    with pytest.raises(ValueError, match="multiple of 8"):
        three_hourly_to_daily_max(np.ones(7))
