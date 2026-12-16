"""Read numeric arrays from MATLAB v7.3 files."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

import h5py
import numpy as np
from numpy.typing import NDArray


def _restore_matlab_axes(array: NDArray) -> NDArray:
    """Reverse HDF5's dimension order to recover MATLAB's array order."""
    if array.ndim < 2:
        return array
    return np.transpose(array, axes=tuple(range(array.ndim - 1, -1, -1)))


def _normalize_selection(
    selection: Sequence[int | slice] | None, ndim: int
) -> tuple[int | slice, ...] | None:
    if selection is None:
        return None
    if len(selection) > ndim:
        raise ValueError(f"selection has {len(selection)} axes for a {ndim}-D array")
    normalized = tuple(selection) + (slice(None),) * (ndim - len(selection))
    for item in normalized:
        if isinstance(item, int):
            continue
        if not isinstance(item, slice):
            raise TypeError("selection items must be integers or slices")
    return normalized


def read_mat73(
    path: str | Path,
    *,
    names: Sequence[str] | None = None,
    selections: Mapping[str, Sequence[int | slice]] | None = None,
) -> dict[str, NDArray]:
    """Read numeric MATLAB v7.3 variables as arrays in MATLAB axis order.

    ``selections`` are expressed in MATLAB dimension order and are applied
    before data is loaded. Selectors are supported for numeric datasets only.
    MATLAB cell, string, struct, and object-reference decoding is intentionally
    not implicit; request those conversions explicitly in a later adapter.
    """
    file_path = Path(path)
    if not file_path.is_file():
        raise FileNotFoundError(file_path)
    requested = set(names) if names is not None else None
    selections = selections or {}
    output: dict[str, NDArray] = {}

    with h5py.File(file_path, "r") as matlab_file:
        if requested is not None:
            missing = requested.difference(matlab_file.keys())
            if missing:
                raise KeyError(
                    f"variables not found in {file_path}: {sorted(missing)}"
                )
            keys = sorted(requested)
        else:
            keys = [
                name
                for name, value in matlab_file.items()
                if isinstance(value, h5py.Dataset) and name != "#refs#"
            ]

        unknown_selections = set(selections).difference(keys)
        if unknown_selections:
            raise KeyError(
                f"selection given for unrequested variables: "
                f"{sorted(unknown_selections)}"
            )

        for name in keys:
            item: Any = matlab_file[name]
            if not isinstance(item, h5py.Dataset):
                raise TypeError(f"{name!r} is not a numeric MATLAB dataset")
            if item.dtype.kind not in "biuf":
                raise TypeError(
                    f"{name!r} has unsupported dtype {item.dtype}; "
                    "only numeric and logical arrays are supported"
                )
            matlab_selection = _normalize_selection(
                selections.get(name), item.ndim
            )
            hdf5_selection = (
                tuple(reversed(matlab_selection))
                if matlab_selection is not None
                else ()
            )
            value = np.asarray(item[hdf5_selection])
            output[name] = _restore_matlab_axes(value)
    return output
