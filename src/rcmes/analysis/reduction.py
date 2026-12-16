"""Grid reductions used to prepare analysis arrays for plotting."""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike, NDArray


def block_mean_skipna(
    values: ArrayLike,
    *,
    factor: int = 4,
    drop_remainder: bool = True,
) -> NDArray[np.float64]:
    """Average two-dimensional spatial blocks, ignoring missing cells.

    The first two axes are latitude and longitude. When ``drop_remainder`` is
    true, incomplete edge blocks are discarded; this matches the MATLAB
    relative-risk figure path, which reduces its 101 x 101 grid using the
    first 100 x 100 cells.
    """
    array = np.asarray(values, dtype=np.float64)
    if array.ndim != 2:
        raise ValueError(f"values must be 2-D, got {array.ndim}-D")
    if not isinstance(factor, (int, np.integer)) or factor <= 0:
        raise ValueError("factor must be a positive integer")
    nlat, nlon = array.shape
    if not drop_remainder and (nlat % factor or nlon % factor):
        raise ValueError("grid dimensions must be divisible when retaining edges")
    use_lat = (nlat // factor) * factor
    use_lon = (nlon // factor) * factor
    if use_lat == 0 or use_lon == 0:
        raise ValueError("factor is larger than at least one grid dimension")
    blocks = array[:use_lat, :use_lon].reshape(
        use_lat // factor, factor, use_lon // factor, factor
    )
    valid = np.isfinite(blocks)
    counts = np.sum(valid, axis=(1, 3))
    totals = np.sum(np.where(valid, blocks, 0.0), axis=(1, 3), dtype=np.float64)
    means = np.full(totals.shape, np.nan, dtype=np.float64)
    np.divide(totals, counts, out=means, where=counts > 0)
    return means
