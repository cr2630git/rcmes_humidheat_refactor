"""Temporal aggregation for ERA5 precipitation accumulations."""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike, NDArray


def hourly_to_daily_precipitation(
    hourly_accumulation: ArrayLike,
    times: ArrayLike,
    *,
    time_axis: int = 0,
) -> tuple[NDArray[np.float64], NDArray[np.datetime64]]:
    """Sum complete ERA5 hourly accumulations into UTC daily totals.

    ERA5 hourly total precipitation is accumulated over the hour ending at its
    valid time. The first timestamp must therefore be 01:00 on a UTC day; the
    final timestamp is 00:00 on the following day. A daily total is NaN at a
    grid cell if any of its 24 hourly values is missing or nonfinite.
    """
    values = np.asarray(hourly_accumulation, dtype=np.float64)
    if values.ndim == 0:
        raise ValueError("hourly_accumulation must have a time axis")

    axis = int(time_axis)
    if axis < 0:
        axis += values.ndim
    if not 0 <= axis < values.ndim:
        raise ValueError(
            f"time_axis {time_axis} is invalid for {values.ndim}-D input"
        )

    timestamps = np.asarray(times).astype("datetime64[h]")
    if timestamps.ndim != 1 or timestamps.size != values.shape[axis]:
        raise ValueError("times must be a 1-D coordinate matching the time axis")
    if timestamps.size == 0 or timestamps.size % 24:
        raise ValueError("hourly time dimension must contain a positive multiple of 24")
    if np.any(np.diff(timestamps) != np.timedelta64(1, "h")):
        raise ValueError("times must be consecutive hourly timestamps")
    interval_start = timestamps[0] - np.timedelta64(1, "h")
    if interval_start.astype("datetime64[h]") != interval_start.astype("datetime64[D]"):
        raise ValueError("first timestamp must be 01:00 UTC at the start of a day")

    ordered = np.moveaxis(values, axis, 0)
    grouped = ordered.reshape(
        (timestamps.size // 24, 24, *ordered.shape[1:])
    )
    complete = np.all(np.isfinite(grouped), axis=1)
    daily = np.sum(np.where(np.isfinite(grouped), grouped, 0.0), axis=1)
    daily[~complete] = np.nan

    days = (
        interval_start.astype("datetime64[D]")
        + np.arange(timestamps.size // 24).astype("timedelta64[D]")
    )
    return np.moveaxis(daily, 0, axis), days
