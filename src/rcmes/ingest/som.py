"""Validated ingestion and MATLAB-compatible filtering for the SOM catalog."""

from __future__ import annotations

import csv
from dataclasses import dataclass
from datetime import date, timedelta
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

from rcmes.config import StudyConfig


_REQUIRED_COLUMNS = {
    "date",
    "year",
    "month",
    "day",
    "som_node_row",
    "som_node_col",
    "som_node_id",
    "meta_cluster",
    "bmu_distance",
}


@dataclass(frozen=True)
class SomCatalog:
    """SOM metadata arranged as ``(day_of_year, year)`` arrays.

    SOM node IDs remain zero-based, matching the source CSV. Nonexistent
    calendar days (day 366 in non-leap years) are NaN.
    """

    years: NDArray[np.int64]
    som_node_id: NDArray[np.float64]
    meta_cluster: NDArray[np.float64]
    bmu_distance: NDArray[np.float64]


def read_som_catalog(
    path: str | Path,
    study: StudyConfig = StudyConfig(),
) -> SomCatalog:
    """Read and validate a complete daily SOM catalog for ``study``."""
    catalog_path = Path(path)
    with catalog_path.open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames is None:
            raise ValueError(f"{catalog_path} has no CSV header")
        missing = _REQUIRED_COLUMNS.difference(reader.fieldnames)
        if missing:
            raise ValueError(
                f"{catalog_path} is missing required columns: "
                f"{', '.join(sorted(missing))}"
            )
        rows = list(reader)

    years = np.arange(study.start_year, study.end_year + 1, dtype=np.int64)
    node_ids = np.full((366, years.size), np.nan, dtype=np.float64)
    clusters = np.full_like(node_ids, np.nan)
    distances = np.full_like(node_ids, np.nan)

    row_index = 0
    for year_index, year in enumerate(years):
        days_in_year = 366 if _is_leap_year(int(year)) else 365
        for day_of_year in range(1, days_in_year + 1):
            if row_index >= len(rows):
                raise ValueError(
                    f"{catalog_path} ends before {year}-DOY-{day_of_year:03d}"
                )
            row = rows[row_index]
            row_index += 1
            expected_date = date(int(year), 1, 1) + timedelta(days=day_of_year - 1)
            try:
                row_date = date.fromisoformat(row["date"])
                fields = {
                    name: int(row[name])
                    for name in (
                        "year",
                        "month",
                        "day",
                        "som_node_row",
                        "som_node_col",
                        "som_node_id",
                        "meta_cluster",
                    )
                }
                distance = float(row["bmu_distance"])
            except (TypeError, ValueError, KeyError) as exc:
                raise ValueError(
                    f"{catalog_path} has invalid data on CSV row {row_index + 1}"
                ) from exc

            if row_date != expected_date:
                raise ValueError(
                    f"{catalog_path} is not a continuous daily series: expected "
                    f"{expected_date.isoformat()}, found {row_date.isoformat()}"
                )
            if (
                fields["year"] != row_date.year
                or fields["month"] != row_date.month
                or fields["day"] != row_date.day
            ):
                raise ValueError(
                    f"{catalog_path} date fields disagree on CSV row "
                    f"{row_index + 1}"
                )
            if min(fields["som_node_row"], fields["som_node_col"]) < 0:
                raise ValueError(
                    f"{catalog_path} has a negative SOM row or column on CSV row "
                    f"{row_index + 1}"
                )
            if not 0 <= fields["som_node_id"] <= 24:
                raise ValueError(
                    f"{catalog_path} has a SOM node ID outside 0..24 on CSV row "
                    f"{row_index + 1}"
                )
            if fields["meta_cluster"] < 0:
                raise ValueError(
                    f"{catalog_path} has a negative meta-cluster on CSV row "
                    f"{row_index + 1}"
                )
            if not np.isfinite(distance) or distance < 0:
                raise ValueError(
                    f"{catalog_path} has an invalid BMU distance on CSV row "
                    f"{row_index + 1}"
                )

            node_ids[day_of_year - 1, year_index] = fields["som_node_id"]
            clusters[day_of_year - 1, year_index] = fields["meta_cluster"]
            distances[day_of_year - 1, year_index] = distance

    if row_index != len(rows):
        raise ValueError(
            f"{catalog_path} contains {len(rows) - row_index} rows outside the "
            f"configured {study.start_year}-{study.end_year} study period"
        )
    return SomCatalog(years, node_ids, clusters, distances)


def persist_som_nodes(nodes: np.ndarray) -> NDArray[np.float64]:
    """Keep nodes in same-node runs of at least two days within each year.

    This reproduces the MATLAB year-local filter: the final day is only kept
    when it ends a run that began on an earlier day; the series never wraps
    across year boundaries.
    """
    values = np.asarray(nodes, dtype=np.float64)
    if values.ndim != 2 or values.shape[0] < 2:
        raise ValueError("nodes must have shape (day, year) with at least two days")
    result = np.full(values.shape, np.nan, dtype=np.float64)
    continuing_run = np.zeros(values.shape[1], dtype=bool)
    for day_index in range(values.shape[0] - 1):
        current = values[day_index]
        following = values[day_index + 1]
        same_as_next = (
            np.isfinite(current) & np.isfinite(following) & (current == following)
        )
        keep = same_as_next | continuing_run
        result[day_index, keep] = current[keep]
        continuing_run = same_as_next
    return result


def pure_som_flavors(
    nodes: np.ndarray,
    study: StudyConfig = StudyConfig(),
) -> NDArray[np.float64]:
    """Apply persistence and the study-season mask to zero-based node IDs."""
    persisted = persist_som_nodes(nodes)
    if persisted.shape[0] != 366:
        raise ValueError("pure SOM flavors require 366 day-of-year slots")
    in_season = np.zeros(366, dtype=bool)
    in_season[study.season_slice] = True
    persisted[~in_season, :] = np.nan
    return persisted


def _is_leap_year(year: int) -> bool:
    return year % 4 == 0 and (year % 100 != 0 or year % 400 == 0)
