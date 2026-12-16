import numpy as np

from rcmes.metrics.percentile import empirical_percentile


def test_percentile_matches_matlab_invprctile_probe():
    actual = empirical_percentile(
        [1, 2, 3, 4],
        [0, 0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 5],
    )

    np.testing.assert_array_equal(
        actual,
        [0, 0, 12.5, 25, 37.5, 50, 62.5, 75, 87.5, 100],
    )


def test_percentile_matches_matlab_tie_nan_and_singleton_behavior():
    tied = empirical_percentile([1, 2, 2, 4], [1, 2, 3, 4])
    np.testing.assert_array_equal(tied, [12.5, 62.5, 75, 87.5])

    with_nan = empirical_percentile([1, np.nan, 3], [1, 2, 3])
    np.testing.assert_array_equal(with_nan, [25, 50, 75])

    singleton = empirical_percentile([5], [4, 5, 6, np.nan])
    np.testing.assert_array_equal(singleton, [0, 50, 100, np.nan])


def test_empty_reference_returns_missing_percentiles():
    result = empirical_percentile([np.nan, np.inf], [1, np.nan])

    assert np.all(np.isnan(result))
