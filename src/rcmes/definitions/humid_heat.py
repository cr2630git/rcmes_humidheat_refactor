"""Humid-heat scoring and event selection matching the MATLAB workflow."""

from __future__ import annotations

import calendar
from dataclasses import dataclass
from typing import Literal

import numpy as np
from numpy.typing import ArrayLike, NDArray


Complexity = Literal["high", "low"]


@dataclass(frozen=True)
class HumidHeatSelection:
    """Selected events and the statistics used to choose their cutoff."""

    mask: NDArray[np.bool_]
    cutoff: float
    valid_season_fraction: float
    quantile_probability: float


def previous_day_percentiles(
    percentiles: ArrayLike,
    *,
    start_year: int = 2001,
) -> NDArray[np.float64]:
    """Return previous-day percentiles for a ``(day, year)`` cell series.

    The first day of a year is paired with the last valid day of the previous
    year. Day 1 in the first year has no predecessor and remains missing.
    """
    today = np.asarray(percentiles, dtype=np.float64)
    if today.ndim != 2:
        raise ValueError(f"percentiles must be 2-D (day, year), got {today.ndim}-D")
    if today.shape[0] < 365:
        raise ValueError("the day dimension must contain at least 365 positions")
    previous = np.full(today.shape, np.nan, dtype=np.float64)
    previous[1:, :] = today[:-1, :]
    for year_index in range(1, today.shape[1]):
        previous_year = start_year + year_index - 1
        last_day = 365 if calendar.isleap(previous_year) else 364
        previous[0, year_index] = today[last_day, year_index - 1]
    return previous


def humid_heat_score(
    today_percentile: ArrayLike,
    yesterday_percentile: ArrayLike,
    *,
    complexity: Complexity = "high",
) -> NDArray[np.float64]:
    """Score high/low complexity humid-heat days from percentile series.

    High complexity uses ``today + (today - yesterday)`` when today is at
    least the 75th percentile. Low complexity retains today's percentile when
    it is at least 90. Other values are missing.
    """
    today = np.asarray(today_percentile, dtype=np.float64)
    yesterday = np.asarray(yesterday_percentile, dtype=np.float64)
    if today.shape != yesterday.shape:
        raise ValueError("today and yesterday percentile arrays must match")
    if complexity == "high":
        eligible = np.isfinite(today) & (today >= 75)
        return np.where(eligible, today + (today - yesterday), np.nan)
    if complexity == "low":
        eligible = np.isfinite(today) & (today >= 90)
        return np.where(eligible, today, np.nan)
    raise ValueError("complexity must be 'high' or 'low'")


def annual_percentile_mask(
    values: ArrayLike,
    *,
    percentile: float = 95.0,
    day_axis: int = -1,
) -> NDArray[np.bool_]:
    """Select values at or above each series' annual percentile threshold.

    This matches the MATLAB wet-bulb branch, which calculates a separate
    threshold for each grid cell and year. Quantiles use Hazen interpolation;
    NaNs are omitted, and an all-missing series selects no days.
    """
    data = np.asarray(values, dtype=np.float64)
    if data.ndim == 0:
        raise ValueError("values must have a day axis")
    if not np.isfinite(percentile) or not 0 <= percentile <= 100:
        raise ValueError("percentile must be finite and in [0, 100]")
    axis = int(day_axis)
    if axis < 0:
        axis += data.ndim
    if not 0 <= axis < data.ndim:
        raise ValueError(f"day_axis {day_axis} is invalid for {data.ndim}-D input")

    moved = np.moveaxis(data, axis, -1)
    flat = moved.reshape((-1, moved.shape[-1]))
    valid_series = np.any(np.isfinite(flat), axis=1)
    thresholds = np.full(flat.shape[0], np.nan, dtype=np.float64)
    if np.any(valid_series):
        thresholds[valid_series] = np.nanquantile(
            flat[valid_series],
            percentile / 100.0,
            axis=1,
            method="hazen",
        )
    threshold = thresholds.reshape(moved.shape[:-1])
    threshold = np.moveaxis(np.expand_dims(threshold, axis=-1), -1, axis)
    return np.isfinite(data) & (data >= threshold)


def select_humid_heat_days(
    score: ArrayLike,
    *,
    season_slice: slice = slice(152, 273),
    expected_season_days: int = 121,
) -> HumidHeatSelection:
    """Select high-scoring days using the MATLAB missing-data adjustment.

    The cutoff is estimated from the requested season, but the MATLAB code
    applies it to every day in the year; this function preserves that behavior
    for parity. Its historical adjustment is
    ``q = 1 - 0.1 * (1 + 0.1 * (valid_fraction + 1))``. With complete season
    coverage this is the 88th percentile, despite the MATLAB comment referring
    to the top 10 percent.
    """
    values = np.asarray(score, dtype=np.float64)
    if values.ndim != 2:
        raise ValueError(f"score must be 2-D (day, year), got {values.ndim}-D")
    if expected_season_days <= 0:
        raise ValueError("expected_season_days must be positive")
    start = 0 if season_slice.start is None else season_slice.start
    stop = values.shape[0] if season_slice.stop is None else season_slice.stop
    step = 1 if season_slice.step is None else season_slice.step
    if start < 0 or stop > values.shape[0] or start >= stop or step != 1:
        raise ValueError("season_slice must be a non-empty in-bounds contiguous slice")

    season_values = values[season_slice, :]
    total_expected = values.shape[1] * expected_season_days
    valid_count = int(np.count_nonzero(np.isfinite(season_values)))
    valid_fraction = valid_count / total_expected
    adjustment = 0.1 * (valid_fraction + 1.0)
    quantile_probability = 1.0 - 0.1 * (1.0 + adjustment)
    valid_season_values = season_values[np.isfinite(season_values)]
    if valid_season_values.size == 0:
        cutoff = np.nan
        mask = np.zeros(values.shape, dtype=bool)
    else:
        cutoff = float(np.quantile(valid_season_values, quantile_probability, method="hazen"))
        mask = np.isfinite(values) & (values >= cutoff)
    return HumidHeatSelection(
        mask=mask,
        cutoff=cutoff,
        valid_season_fraction=valid_fraction,
        quantile_probability=quantile_probability,
    )
