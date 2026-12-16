"""Empirical percentile-rank functions for fixed reference distributions."""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike, NDArray


def empirical_percentile(
    reference: ArrayLike,
    values: ArrayLike,
) -> NDArray[np.float64]:
    """Map values to percentile ranks using midpoint plotting positions.

    Finite reference observations receive ranks ``(i - 0.5) / n * 100``.
    Values between observations are linearly interpolated, tied values use
    the highest rank in the tie, and values below/above the reference range
    map to 0/100. Nonfinite reference entries are omitted; nonfinite query
    values remain NaN except for negative/positive infinity, which map to
    0/100.

    This matches the observed behavior of the project's MATLAB
    ``invprctile`` helper for finite values, ties, NaNs, and range endpoints.
    """
    distribution = np.asarray(reference, dtype=np.float64).ravel()
    query = np.asarray(values, dtype=np.float64)
    sample = np.sort(distribution[np.isfinite(distribution)])
    result = np.full(query.shape, np.nan, dtype=np.float64)
    if sample.size == 0:
        return result

    ranks = (np.arange(sample.size, dtype=np.float64) + 0.5) * (
        100.0 / sample.size
    )
    flat_query = query.ravel()
    flat_result = result.ravel()
    finite_query = ~np.isnan(flat_query)
    q = flat_query[finite_query]
    insert = np.searchsorted(sample, q, side="right")
    mapped = np.empty(q.shape, dtype=np.float64)

    below = q < sample[0]
    above = q > sample[-1]
    mapped[below] = 0.0
    mapped[above] = 100.0
    interior = ~(below | above)
    if np.any(interior):
        x = q[interior]
        upper = insert[interior]
        lower = upper - 1
        exact = sample[lower] == x
        values_pct = np.empty(x.shape, dtype=np.float64)
        values_pct[exact] = ranks[lower[exact]]
        between = ~exact
        if np.any(between):
            low_idx = lower[between]
            high_idx = upper[between]
            weight = (x[between] - sample[low_idx]) / (
                sample[high_idx] - sample[low_idx]
            )
            values_pct[between] = (
                ranks[low_idx] + weight * (ranks[high_idx] - ranks[low_idx])
            )
        mapped[interior] = values_pct
    flat_result[finite_query] = mapped
    return result
