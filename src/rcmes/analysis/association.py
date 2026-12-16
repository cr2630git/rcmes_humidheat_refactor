"""Count same-day and neighboring-day event associations.

Inputs can have any shape. The day axis is reduced independently for every
other index (for example, use ``day_axis=2`` for lat/lon/day/year arrays).
The outer year axis is deliberately not joined across its boundary.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np
from numpy.typing import ArrayLike, NDArray


class AssociationCounts(NamedTuple):
    """Per-location counts, with the selected day axis removed."""

    humid_heat: NDArray[np.int64]
    near_ar: NDArray[np.int64]
    near_monsoon: NDArray[np.int64]
    near_both: NDArray[np.int64]


def _normalize_axis(axis: int, ndim: int) -> int:
    if not isinstance(axis, (int, np.integer)):
        raise ValueError(f"axis must be an integer, got {type(axis).__name__}")
    normalized = int(axis)
    if normalized < 0:
        normalized += ndim
    if not 0 <= normalized < ndim:
        raise ValueError(f"axis {axis} is invalid for a {ndim}-D input")
    return normalized


def _validate_binary_inputs(
    humid_heat: ArrayLike,
    event: ArrayLike,
    day_axis: int,
    radius: int,
) -> tuple[NDArray, NDArray, int]:
    hh = np.asarray(humid_heat)
    event_mask = np.asarray(event)
    if hh.shape != event_mask.shape:
        raise ValueError(
            f"humid_heat and event must have identical shapes; "
            f"got {hh.shape} and {event_mask.shape}"
        )
    if hh.ndim == 0:
        raise ValueError("inputs must have a day axis")
    if not isinstance(radius, (int, np.integer)) or radius < 0:
        raise ValueError("radius must be a non-negative integer")
    try:
        axis = _normalize_axis(day_axis, hh.ndim)
    except ValueError as exc:
        raise ValueError(f"invalid day_axis {day_axis} for {hh.ndim}-D input") from exc
    return hh, event_mask, axis


def nearby_event_mask(
    event: ArrayLike,
    *,
    day_axis: int = -1,
    radius: int = 1,
) -> NDArray[np.bool_]:
    """Return whether an event occurs within ``radius`` days, including today.

    Missing values are not event hits. Windowing is clipped at the beginning
    and end of the selected day axis (there is no wraparound).
    """
    values = np.asarray(event)
    if values.ndim == 0:
        raise ValueError("event must have a day axis")
    if not isinstance(radius, (int, np.integer)) or radius < 0:
        raise ValueError("radius must be a non-negative integer")
    try:
        axis = _normalize_axis(day_axis, values.ndim)
    except ValueError as exc:
        raise ValueError(f"invalid day_axis {day_axis} for {values.ndim}-D input") from exc

    hits = np.isfinite(values) & (values == 1)
    hits = np.moveaxis(hits, axis, -1)
    nearby = np.zeros_like(hits, dtype=bool)
    nday = hits.shape[-1]
    for offset in range(-radius, radius + 1):
        destination_start = max(0, -offset)
        destination_stop = min(nday, nday - offset)
        source_start = max(0, offset)
        source_stop = min(nday, nday + offset)
        if destination_start < destination_stop:
            nearby[..., destination_start:destination_stop] |= hits[
                ..., source_start:source_stop
            ]
    return np.moveaxis(nearby, -1, axis)


def associated_humid_heat_mask(
    humid_heat: ArrayLike,
    event: ArrayLike,
    *,
    day_axis: int = -1,
    radius: int = 1,
) -> NDArray[np.bool_]:
    """Return humid-heat days with an event on the same or nearby day."""
    hh, events, _ = _validate_binary_inputs(humid_heat, event, day_axis, radius)
    valid_hh = np.isfinite(hh) & (hh == 1)
    return valid_hh & nearby_event_mask(events, day_axis=day_axis, radius=radius)


def count_nearby_events(
    humid_heat: ArrayLike,
    event: ArrayLike,
    *,
    day_axis: int = -1,
    radius: int = 1,
) -> NDArray[np.int64]:
    """Count humid-heat days associated with an event per remaining location."""
    associated = associated_humid_heat_mask(
        humid_heat, event, day_axis=day_axis, radius=radius
    )
    return np.sum(associated, axis=day_axis, dtype=np.int64)


def count_event_associations(
    humid_heat: ArrayLike,
    ar: ArrayLike,
    monsoon: ArrayLike,
    *,
    day_axis: int = -1,
    radius: int = 1,
) -> AssociationCounts:
    """Count humid-heat days, near-AR days, near-monsoon days, and both.

    A missing humid-heat value is excluded from all counts. A missing event
    value is treated as no event, matching the MATLAB ``value == 1`` checks.
    """
    hh = np.asarray(humid_heat)
    ar_values = np.asarray(ar)
    monsoon_values = np.asarray(monsoon)
    if hh.shape != ar_values.shape or hh.shape != monsoon_values.shape:
        raise ValueError("humid_heat, ar, and monsoon must have identical shapes")
    hh, ar_values, _ = _validate_binary_inputs(hh, ar_values, day_axis, radius)
    _validate_binary_inputs(hh, monsoon_values, day_axis, radius)

    valid_hh = np.isfinite(hh) & (hh == 1)
    near_ar = nearby_event_mask(ar_values, day_axis=day_axis, radius=radius)
    near_monsoon = nearby_event_mask(
        monsoon_values, day_axis=day_axis, radius=radius
    )
    return AssociationCounts(
        humid_heat=np.sum(valid_hh, axis=day_axis, dtype=np.int64),
        near_ar=np.sum(valid_hh & near_ar, axis=day_axis, dtype=np.int64),
        near_monsoon=np.sum(valid_hh & near_monsoon, axis=day_axis, dtype=np.int64),
        near_both=np.sum(
            valid_hh & near_ar & near_monsoon, axis=day_axis, dtype=np.int64
        ),
    )
