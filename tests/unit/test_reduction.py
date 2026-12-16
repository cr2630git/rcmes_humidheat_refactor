import numpy as np
import pytest

from rcmes.analysis.reduction import block_mean_skipna


def test_block_mean_matches_first_100_by_100_of_matlab_grid():
    values = np.arange(101 * 101, dtype=float).reshape(101, 101)

    result = block_mean_skipna(values, factor=4)

    assert result.shape == (25, 25)
    expected = values[:100, :100].reshape(25, 4, 25, 4).mean(axis=(1, 3))
    np.testing.assert_array_equal(result, expected)


def test_block_mean_ignores_missing_and_preserves_all_missing_blocks():
    values = np.full((4, 8), np.nan)
    values[0, 0] = 2
    values[0, 1] = 4
    values[0, 2] = np.inf

    result = block_mean_skipna(values, factor=4)

    assert result[0, 0] == 3
    assert np.isnan(result[0, 1])


def test_block_mean_validates_dimensions_and_edge_policy():
    with pytest.raises(ValueError, match="2-D"):
        block_mean_skipna(np.zeros((4, 4, 2)))
    with pytest.raises(ValueError, match="divisible"):
        block_mean_skipna(np.zeros((5, 5)), factor=4, drop_remainder=False)
