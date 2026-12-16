import numpy as np
import pytest

from rcmes.analysis.association import (
    associated_humid_heat_mask,
    count_event_associations,
    count_nearby_events,
    nearby_event_mask,
)


def test_nearby_event_clips_at_axis_endpoints_without_wrapping():
    event = np.array([1, 0, 0, 1], dtype=np.int8)

    np.testing.assert_array_equal(
        nearby_event_mask(event, radius=1),
        np.array([True, True, True, True]),
    )
    np.testing.assert_array_equal(
        nearby_event_mask(np.array([1, 0, 0, 0]), radius=1),
        np.array([True, True, False, False]),
    )


def test_association_uses_one_day_radius_and_counts_once():
    humid_heat = np.array([1, 1, 0, 1], dtype=np.int8)
    event = np.array([1, 0, 1, 0], dtype=np.int8)

    np.testing.assert_array_equal(
        associated_humid_heat_mask(humid_heat, event, radius=1),
        np.array([True, True, False, True]),
    )
    assert count_nearby_events(humid_heat, event, radius=1) == 3


def test_year_axis_is_not_joined_when_day_axis_is_explicit():
    humid_heat = np.zeros((2, 4), dtype=np.int8)
    event = np.zeros_like(humid_heat)
    humid_heat[:, 0] = 1
    event[0, -1] = 1
    event[1, 1] = 1

    result = associated_humid_heat_mask(
        humid_heat, event, day_axis=1, radius=1
    )

    assert result[0, 0] == 0
    assert result[1, 0] == 1


def test_missing_values_are_not_hits_or_humid_heat_days():
    humid_heat = np.array([1.0, np.nan, 1.0])
    event = np.array([np.nan, 0.0, 0.0])

    np.testing.assert_array_equal(
        associated_humid_heat_mask(humid_heat, event, radius=1),
        np.array([False, False, False]),
    )


def test_combined_counts_and_shape_validation():
    hh = np.array([[1, 1, 0], [1, 0, 1]], dtype=np.int8)
    ar = np.array([[0, 1, 0], [0, 0, 1]], dtype=np.int8)
    monsoon = np.array([[1, 0, 0], [0, 1, 0]], dtype=np.int8)

    counts = count_event_associations(hh, ar, monsoon, day_axis=1)
    np.testing.assert_array_equal(counts.humid_heat, [2, 2])
    np.testing.assert_array_equal(counts.near_ar, [2, 1])
    np.testing.assert_array_equal(counts.near_monsoon, [2, 2])
    np.testing.assert_array_equal(counts.near_both, [2, 1])

    with pytest.raises(ValueError, match="identical shapes"):
        count_nearby_events(hh, ar[:, :2], day_axis=1)


def test_negative_radius_is_rejected():
    with pytest.raises(ValueError, match="non-negative"):
        nearby_event_mask([0, 1], radius=-1)
