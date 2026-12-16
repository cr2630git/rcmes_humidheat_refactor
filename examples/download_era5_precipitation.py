"""Download ERA5 hourly precipitation and aggregate it to daily totals.

Requires CDS credentials in ~/.cdsapirc and accepted ERA5 single-level dataset
terms in the Copernicus Climate Data Store.
"""

from __future__ import annotations

import argparse
import calendar
import tempfile
from pathlib import Path

import cdsapi
import numpy as np
import xarray as xr

from rcmes.metrics.precipitation import hourly_to_daily_precipitation


DATASET = "reanalysis-era5-single-levels"
AREA = (50.0, -125.0, 25.0, -100.0)
GRID = (0.25, 0.25)
HOURS = [f"{hour:02d}:00" for hour in range(24)]


def _request_month(
    client: cdsapi.Client,
    year: int,
    month: int,
    target: Path,
) -> None:
    request = {
        "product_type": ["reanalysis"],
        "variable": ["total_precipitation"],
        "year": [str(year)],
        "month": [f"{month:02d}"],
        "day": [
            f"{day:02d}"
            for day in range(1, calendar.monthrange(year, month)[1] + 1)
        ],
        "time": HOURS,
        "area": list(AREA),
        "grid": list(GRID),
        "data_format": "netcdf",
        "download_format": "unarchived",
    }
    client.retrieve(DATASET, request, str(target))


def _request_next_year_boundary(
    client: cdsapi.Client,
    year: int,
    target: Path,
) -> None:
    request = {
        "product_type": ["reanalysis"],
        "variable": ["total_precipitation"],
        "year": [str(year + 1)],
        "month": ["01"],
        "day": ["01"],
        "time": ["00:00"],
        "area": list(AREA),
        "grid": list(GRID),
        "data_format": "netcdf",
        "download_format": "unarchived",
    }
    client.retrieve(DATASET, request, str(target))


def _precipitation_variable(dataset: xr.Dataset) -> xr.DataArray:
    name = next(
        (
            candidate
            for candidate in ("tp", "total_precipitation")
            if candidate in dataset.data_vars
        ),
        None,
    )
    if name is None:
        raise ValueError(
            "ERA5 response is missing total precipitation; found "
            f"{list(dataset.data_vars)}"
        )
    values = dataset[name]

    if "expver" in values.dims:
        versions = [
            values.isel(expver=index, drop=True)
            for index in range(values.sizes["expver"])
        ]
        values = versions[0]
        for version in versions[1:]:
            values = values.combine_first(version)

    rename = {}
    for candidates, target in (
        (("valid_time", "time"), "time"),
        (("latitude", "lat"), "latitude"),
        (("longitude", "lon"), "longitude"),
    ):
        source = next((name for name in candidates if name in values.dims), None)
        if source is None:
            raise ValueError(f"ERA5 total precipitation is missing {target}")
        if source != target:
            rename[source] = target
    values = values.rename(rename).transpose("time", "latitude", "longitude")

    unit = str(values.attrs.get("units", "")).strip().lower()
    if unit in {"m", "meter", "meters", "metre", "metres"}:
        pass
    elif unit in {"mm", "millimeter", "millimeters", "millimetre", "millimetres"}:
        values = values / 1000.0
    elif unit in {"kg m-2", "kg m**-2", "kg/m2"}:
        values = values / 1000.0
    else:
        raise ValueError(
            f"unrecognized ERA5 total precipitation units: {unit!r}"
        )
    values.attrs["units"] = "m"

    longitude = values.longitude
    if float(longitude.max()) > 180.0:
        values = values.assign_coords(
            longitude=xr.where(longitude > 180.0, longitude - 360.0, longitude)
        )
    return values.sortby("latitude", ascending=False).sortby("longitude")


def _load_precipitation(path: Path) -> xr.DataArray:
    with xr.open_dataset(path) as source:
        return _precipitation_variable(source).load()


def _daily_precipitation(
    year: int,
    hourly: xr.DataArray,
) -> xr.DataArray:
    expected_latitude = np.linspace(AREA[0], AREA[2], 101)
    expected_longitude = np.linspace(AREA[1], AREA[3], 101)
    if not np.allclose(hourly.latitude.values, expected_latitude):
        raise ValueError("ERA5 latitude grid does not match the requested grid")
    if not np.allclose(hourly.longitude.values, expected_longitude):
        raise ValueError("ERA5 longitude grid does not match the requested grid")

    start = np.datetime64(f"{year}-01-01T01", "h")
    stop = np.datetime64(f"{year + 1}-01-01T01", "h")
    expected_times = np.arange(start, stop, np.timedelta64(1, "h"))
    selected = hourly.sel(time=expected_times)
    if selected.sizes["time"] != expected_times.size:
        raise ValueError(f"ERA5 hourly precipitation is incomplete for {year}")
    if not np.array_equal(
        selected.time.values.astype("datetime64[h]"), expected_times
    ):
        raise ValueError(f"ERA5 hourly timestamps do not align for {year}")

    daily_values, days = hourly_to_daily_precipitation(
        selected.values,
        selected.time.values,
        time_axis=0,
    )
    return xr.DataArray(
        daily_values,
        dims=("time", "latitude", "longitude"),
        coords={
            "time": days,
            "latitude": selected.latitude,
            "longitude": selected.longitude,
        },
        name="precip_daily",
        attrs={
            "long_name": "daily total precipitation",
            "units": "m",
            "temporal_aggregation": (
                "sum of 24 ERA5 hourly total-precipitation accumulations"
            ),
            "time_convention": (
                "UTC day; hourly accumulation is assigned to the hour ending "
                "at its valid time"
            ),
        },
    )


def build_year(
    year: int,
    output_path: Path,
    *,
    download_directory: Path | None = None,
) -> Path:
    """Fetch ERA5 hourly total precipitation and write daily totals."""
    client = cdsapi.Client()
    output_path.parent.mkdir(parents=True, exist_ok=True)

    def load_year(directory: Path) -> xr.DataArray:
        monthly = []
        for month in range(1, 13):
            target = directory / f"era5_precip_{year}_{month:02d}.nc"
            if not target.is_file():
                _request_month(client, year, month, target)
            monthly.append(_load_precipitation(target))

        boundary = directory / f"era5_precip_boundary_{year + 1}_01_01.nc"
        if not boundary.is_file():
            _request_next_year_boundary(client, year, boundary)
        monthly.append(_load_precipitation(boundary))
        return xr.concat(monthly, dim="time").sortby("time")

    if download_directory is None:
        with tempfile.TemporaryDirectory(prefix="rcmes-era5-precip-") as temporary:
            hourly = load_year(Path(temporary))
            daily = _daily_precipitation(year, hourly)
            _write_output(year, daily, output_path)
    else:
        download_directory.mkdir(parents=True, exist_ok=True)
        hourly = load_year(download_directory)
        daily = _daily_precipitation(year, hourly)
        _write_output(year, daily, output_path)
    return output_path


def _write_output(year: int, daily: xr.DataArray, output_path: Path) -> None:
    dataset = xr.Dataset(
        {"precip_daily": daily.transpose("latitude", "longitude", "time")},
        attrs={
            "title": f"ERA5 daily total precipitation, {year}",
            "dataset": DATASET,
            "variable": "total_precipitation",
            "aggregation": (
                "hourly accumulation over preceding hour, grouped by interval "
                "start and summed to daily totals"
            ),
            "area_north_west_south_east": str(AREA),
            "grid_degrees": str(GRID),
            "units": "m of water equivalent",
        },
    )
    dataset.to_netcdf(output_path)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Download ERA5 hourly precipitation and create daily totals."
    )
    parser.add_argument("--year", type=int, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--download-directory",
        type=Path,
        help="retain monthly ERA5 source files for later reuse",
    )
    args = parser.parse_args()
    print(
        build_year(
            args.year,
            args.output,
            download_directory=args.download_directory,
        )
    )


if __name__ == "__main__":
    main()
