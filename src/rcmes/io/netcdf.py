"""NetCDF output for reproducible relative-risk analysis products."""

from __future__ import annotations

import hashlib
import platform
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from rcmes.analysis.pipeline import validate_relative_risk_results
from rcmes.analysis.relative_risk import RelativeRiskResult
from rcmes.config import StudyConfig


def write_relative_risk_netcdf(
    results: dict[str, RelativeRiskResult],
    input_mat: str | Path,
    output_path: str | Path,
    study: StudyConfig = StudyConfig(),
    *,
    flavor: int | None = None,
) -> Path:
    """Write observed, randomized, and relative-risk maps with provenance."""
    try:
        import xarray as xr
    except ImportError as exc:
        raise RuntimeError(
            "NetCDF export requires the optional science dependencies; "
            "install rcmes-analysis[science]"
        ) from exc

    validate_relative_risk_results(results, study)
    source_path = Path(input_mat).resolve()
    destination = Path(output_path)
    if source_path == destination.resolve():
        raise ValueError("output_path must not overwrite the MATLAB input file")
    latitude = np.linspace(
        study.grid.north, study.grid.south, study.grid.shape[0], dtype=np.float64
    )
    longitude = np.linspace(
        study.grid.west, study.grid.east, study.grid.shape[1], dtype=np.float64
    )
    data_vars = {}
    for metric, result in results.items():
        for statistic in (
            "observed_fraction",
            "random_fraction",
            "relative_risk",
        ):
            name = f"{statistic}_{metric}"
            data_vars[name] = (
                ("latitude", "longitude"),
                getattr(result, statistic),
                {
                    "long_name": f"{statistic.replace('_', ' ')} for {metric}",
                    "units": "1",
                    "coordinates": "latitude longitude",
                },
            )

    dataset = xr.Dataset(
        data_vars=data_vars,
        coords={
            "latitude": (
                "latitude",
                latitude,
                {"standard_name": "latitude", "units": "degrees_north", "axis": "Y"},
            ),
            "longitude": (
                "longitude",
                longitude,
                {
                    "standard_name": "longitude",
                    "units": "degrees_east",
                    "axis": "X",
                },
            ),
        },
        attrs={
            "title": "RCMES humid-heat event relative-risk analysis",
            "source": source_path.as_uri(),
            "source_sha256": sha256_file(source_path),
            "study_start_year": study.start_year,
            "study_end_year": study.end_year,
            "season_start_day_of_year": study.season_start_doy,
            "season_end_day_of_year": study.season_end_doy,
            "grid_resolution_degrees": study.grid.resolution_degrees,
            "relative_risk_definition": (
                "mean annual observed associated count / mean annual humid-heat "
                "count, divided by mean randomized associated fraction"
            ),
            "nearby_event_radius_days": 1,
            "monsoon_flavor": "unspecified" if flavor is None else flavor,
            "python_version": platform.python_version(),
            "rcmes_analysis_version": "0.1.0",
            "created_utc": datetime.now(timezone.utc).isoformat(),
            "latitude_orientation": "north_to_south",
        },
    )
    destination.parent.mkdir(parents=True, exist_ok=True)
    dataset.to_netcdf(destination, engine="scipy")
    return destination


def sha256_file(path: str | Path) -> str:
    """Return a streaming SHA-256 checksum for a file."""
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()
