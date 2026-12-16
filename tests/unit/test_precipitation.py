import numpy as np
import pytest

from rcmes.definitions.precipitation import summer_precipitation_categories


def test_summer_precipitation_bins_are_mutually_exclusive():
    # Annual total is 100; day values exercise 0.5%, 1%, and 2% boundaries.
    values = np.zeros((10, 1), dtype=float)
    values[:, 0] = [0.5, 0.6, 1, 1.1, 2, 2.1, 10, 20, 30, 32.7]
    categories = summer_precipitation_categories(
        values,
        day_axis=0,
        season_slice=slice(0, 6),
    )

    np.testing.assert_array_equal(
        categories.between_0_5_and_1_percent[:, 0],
        [False, True, True, False, False, False, False, False, False, False],
    )
    np.testing.assert_array_equal(
        categories.between_1_and_2_percent[:, 0],
        [False, False, False, True, True, False, False, False, False, False],
    )
    np.testing.assert_array_equal(
        categories.above_2_percent[:, 0],
        [False, False, False, False, False, True, False, False, False, False],
    )


def test_precipitation_categories_ignore_missing_and_validate_axes():
    values = np.array([[np.nan], [1.0], [99.0]])
    result = summer_precipitation_categories(
        values, day_axis=0, season_slice=slice(0, 3)
    )
    assert not result.above_2_percent[0, 0]
    with pytest.raises(ValueError, match="day_axis"):
        summer_precipitation_categories(values, day_axis=1)
