import numpy as np
import pytest

from rcmes.definitions.monsoon import combine_local_and_som, define_local_monsoon


def test_local_monsoon_combines_thresholds_and_adjacent_precipitation():
    shape = (2, 5)
    lf = np.full(shape, 0.4)
    percentile = np.full(shape, 80.0)
    direction = np.full(shape, 200.0)
    precip = np.zeros(shape)
    precip[0, 1] = 1
    precip[1, 4] = 1
    direction[0, 3] = 90

    result = define_local_monsoon(
        lf,
        percentile,
        direction,
        precip,
        day_axis=1,
        season_slice=slice(1, 4),
    )

    np.testing.assert_array_equal(
        result,
        [[False, True, True, False, False], [False, False, False, True, False]],
    )


def test_hybrid_flavor_assigns_nodes_only_to_land_event_days():
    monsoon = np.array([[[[True, False], [True, True]]]])
    nodes = np.array([[3, 4], [5, 6]])
    land = np.array([[1.0]])

    result = combine_local_and_som(monsoon, nodes, land)

    np.testing.assert_array_equal(result, [[[[3, np.nan], [5, 6]]]])
    ocean_result = combine_local_and_som(
        monsoon, nodes, np.array([[0.0]])
    )
    assert np.all(np.isnan(ocean_result))


def test_hybrid_flavor_rejects_mismatched_shapes():
    with pytest.raises(ValueError, match="day/year"):
        combine_local_and_som(
            np.ones((1, 1, 2, 2), dtype=bool),
            np.ones((2, 1)),
            np.ones((1, 1)),
        )
