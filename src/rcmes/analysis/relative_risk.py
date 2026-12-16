"""Derive observed fractions and relative risk from annual event counts."""

from __future__ import annotations

from typing import NamedTuple

import numpy as np
from numpy.typing import ArrayLike, NDArray


class RelativeRiskResult(NamedTuple):
    """Relative-risk result and the fractions used to calculate it."""

    observed_fraction: NDArray[np.float64]
    random_fraction: NDArray[np.float64]
    relative_risk: NDArray[np.float64]


def _normalize_axis(axis: int, ndim: int) -> int:
    if not isinstance(axis, (int, np.integer)):
        raise ValueError(f"axis must be an integer, got {type(axis).__name__}")
    normalized = int(axis)
    if normalized < 0:
        normalized += ndim
    if not 0 <= normalized < ndim:
        raise ValueError(f"axis {axis} is invalid for a {ndim}-D input")
    return normalized


def _nanmean(values: NDArray, axis: int) -> NDArray[np.float64]:
    """Mean over finite observations, leaving all-missing slices as NaN."""
    valid = np.isfinite(values)
    numerator = np.sum(np.where(valid, values, 0.0), axis=axis, dtype=np.float64)
    denominator = np.sum(valid, axis=axis)
    result = np.full(numerator.shape, np.nan, dtype=np.float64)
    np.divide(numerator, denominator, out=result, where=denominator > 0)
    return result


def derive_relative_risk(
    humid_heat_count: ArrayLike,
    observed_associated_count: ArrayLike,
    random_associated_fraction: ArrayLike,
    *,
    year_axis: int = -1,
    trial_axis: int = 0,
) -> RelativeRiskResult:
    """Compute ``observed fraction / random fraction``.

    This matches the MATLAB calculation in ``rcmes_mainanalysis.m`` lines
    477-515: take the across-year mean associated count divided by the
    across-year mean humid-heat count, then divide by the across-trial mean
    random fraction. A zero denominator or zero random fraction yields NaN.
    """
    hh = np.asarray(humid_heat_count, dtype=np.float64)
    observed = np.asarray(observed_associated_count, dtype=np.float64)
    random_trials = np.asarray(random_associated_fraction, dtype=np.float64)
    if hh.shape != observed.shape:
        raise ValueError(
            "humid_heat_count and observed_associated_count must have "
            f"identical shapes; got {hh.shape} and {observed.shape}"
        )
    if hh.ndim == 0 or random_trials.ndim == 0:
        raise ValueError("year and trial axes are required")
    try:
        years = _normalize_axis(year_axis, hh.ndim)
        trials = _normalize_axis(trial_axis, random_trials.ndim)
    except ValueError as exc:
        raise ValueError("year_axis or trial_axis is invalid") from exc

    mean_hh = _nanmean(hh, years)
    mean_observed = _nanmean(observed, years)
    observed_fraction = np.full(mean_hh.shape, np.nan, dtype=np.float64)
    np.divide(
        mean_observed,
        mean_hh,
        out=observed_fraction,
        where=np.isfinite(mean_hh) & (mean_hh > 0),
    )
    random_fraction = _nanmean(random_trials, trials)
    if random_fraction.shape != observed_fraction.shape:
        raise ValueError(
            "random_associated_fraction after averaging trials must match "
            f"the observed spatial shape; got {random_fraction.shape}, "
            f"expected {observed_fraction.shape}"
        )
    relative_risk = np.full(observed_fraction.shape, np.nan, dtype=np.float64)
    np.divide(
        observed_fraction,
        random_fraction,
        out=relative_risk,
        where=np.isfinite(observed_fraction)
        & np.isfinite(random_fraction)
        & (random_fraction > 0),
    )
    return RelativeRiskResult(
        observed_fraction=observed_fraction,
        random_fraction=random_fraction,
        relative_risk=relative_risk,
    )
