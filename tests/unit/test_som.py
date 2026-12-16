import csv
from datetime import date, timedelta

import numpy as np
import pytest

from rcmes.config import StudyConfig
from rcmes.ingest.som import persist_som_nodes, read_som_catalog


def _write_catalog(path, dates):
    fields = [
        "date",
        "year",
        "month",
        "day",
        "som_node_row",
        "som_node_col",
        "som_node_id",
        "meta_cluster",
        "bmu_distance",
    ]
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for index, current in enumerate(dates):
            writer.writerow(
                {
                    "date": current.isoformat(),
                    "year": current.year,
                    "month": current.month,
                    "day": current.day,
                    "som_node_row": 0,
                    "som_node_col": 0,
                    "som_node_id": index % 25,
                    "meta_cluster": 1,
                    "bmu_distance": 1.5,
                }
            )


def test_som_catalog_pads_nonleap_year_and_keeps_leap_day(tmp_path):
    study = StudyConfig(start_year=2001, end_year=2004)
    dates = [
        date(year, 1, 1) + timedelta(days=offset)
        for year in range(2001, 2005)
        for offset in range(366 if year == 2004 else 365)
    ]
    path = tmp_path / "som.csv"
    _write_catalog(path, dates)

    catalog = read_som_catalog(path, study)

    assert catalog.som_node_id.shape == (366, 4)
    assert np.isnan(catalog.som_node_id[365, :3]).all()
    assert np.isfinite(catalog.som_node_id[365, 3])
    assert catalog.som_node_id[59, 3] == dates.index(date(2004, 2, 29)) % 25


def test_som_catalog_rejects_missing_dates(tmp_path):
    path = tmp_path / "som.csv"
    _write_catalog(path, [date(2001, 1, 1), date(2001, 1, 3)])

    with pytest.raises(ValueError, match="continuous daily series"):
        read_som_catalog(path, StudyConfig(start_year=2001, end_year=2001))


def test_persistence_keeps_whole_runs_but_not_singletons_or_year_edges():
    nodes = np.array(
        [
            [1, 4],
            [1, 5],
            [1, 5],
            [2, 6],
            [3, 7],
        ],
        dtype=float,
    )

    filtered = persist_som_nodes(nodes)

    np.testing.assert_equal(filtered[:, 0], [1, 1, 1, np.nan, np.nan])
    np.testing.assert_equal(filtered[:, 1], [np.nan, 5, 5, np.nan, np.nan])
