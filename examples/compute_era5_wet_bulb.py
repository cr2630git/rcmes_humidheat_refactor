"""Download one ERA5 year and create Davies-Jones daily wet-bulb fields.

Requires CDS credentials in ~/.cdsapirc and the ERA5 single-level dataset
terms accepted in the Copernicus Climate Data Store.
"""

from __future__ import annotations

import argparse
import calendar
import tempfile
from pathlib import Path

import cdsapi
import numpy as np
import xarray as xr

from rcmes.definitions.humid_heat import annual_percentile_mask
from rcmes.metrics.wet_bulb import (
    davies_jones_wet_bulb,
    three_hourly_to_daily_max,
)


DATASET = "reanalysis-era5-single-levels"
AREA = (50.0, -125.0, 25.0, -100.0)
GRID = (0.25, 0.25)
TIMES = [f"{hour:02d}:00" for hour in range(0, 24, 3)]


def _request_month(client: cdsapi.Client, year: int, month: int, target: Path) -> None:
    request = {
        "product_type": ["reanalysis"],
        "variable": [
            "2m_temperature",
            "2m_dewpoint_temperature",
            "surface_pressure",
        ],
        "year": [str(year)],
        "month": [f"{month:02d}"],
        "day": [
            f"{day:02d}"
            for day in range(1, calendar.monthrange(year, month)[1] + 1)
        ],
        "time": TIMES,
        "area": list(AREA),
        "grid": list(GRID),
        "data_format": "netcdf",
        "download_format": "unarchived",
    }
    client.retrieve(DATASET, request, str(target))


def _variable(dataset: xr.Dataset, names: tuple[str, ...]) -> xr.DataArray:
    for name in names:
        if name in dataset.data_vars:
            values = dataset[name]
            break
    else:
        raise ValueError(
            f"none of the expected ERA5 fields {names} found in "
            f"{list(dataset.data_vars)}"
        )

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
            raise ValueError(f"{names} is missing the {target} dimension")
        if source != target:
            rename[source] = target
    values = values.rename(rename).transpose("time", "latitude", "longitude")
    longitude = values.longitude
    if float(longitude.max()) > 180.0:
        values = values.assign_coords(
            longitude=xr.where(longitude > 180.0, longitude - 360.0, longitude)
        )
    return values.sortby("latitude", ascending=False).sortby("longitude")


def _temperature_celsius(values: xr.DataArray) -> xr.DataArray:
    unit = str(values.attrs.get("units", "")).strip().lower()
    if unit in {"k", "kelvin"}:
        return values - 273.15
    if unit in {"c", "degc", "degree_celsius", "degrees_celsius"}:
        return values
    raise ValueError(f"unrecognized ERA5 temperature units: {unit!r}")


def _pressure_pa(values: xr.DataArray) -> xr.DataArray:
    unit = str(values.attrs.get("units", "")).strip().lower()
    if unit in {"pa", "pascal", "pascals"}:
        return values
    if unit in {"hpa", "mbar", "millibar", "millibars"}:
        return values * 100.0
    raise ValueError(f"unrecognized ERA5 surface-pressure units: {unit!r}")


def _daily_wet_bulb_for_month(
    client: cdsapi.Client,
    year: int,
    month: int,
    download_directory: Path,
) -> xr.DataArray:
    target = download_directory / f"era5_surface_{year}_{month:02d}.nc"
    if not target.is_file():
        _request_month(client, year, month, target)
    with xr.open_dataset(target) as source:
        temperature = _temperature_celsius(
            _variable(source, ("t2m", "2m_temperature"))
        ).load()
        dewpoint = _temperature_celsius(
            _variable(source, ("d2m", "2m_dewpoint_temperature"))
        ).load()
        pressure = _pressure_pa(
            _variable(source, ("sp", "surface_pressure"))
        ).load()

    expected_latitude = np.linspace(AREA[0], AREA[2], 101)
    expected_longitude = np.linspace(AREA[1], AREA[3], 101)
    if not np.allclose(temperature.latitude.values, expected_latitude):
        raise ValueError("ERA5 latitude grid does not match the requested 0.25 degree grid")
    if not np.allclose(temperature.longitude.values, expected_longitude):
        raise ValueError("ERA5 longitude grid does not match the requested 0.25 degree grid")
    if not (
        temperature.shape == dewpoint.shape == pressure.shape
        and np.array_equal(temperature.time.values, dewpoint.time.values)
        and np.array_equal(temperature.time.values, pressure.time.values)
        and np.array_equal(temperature.latitude.values, dewpoint.latitude.values)
        and np.array_equal(temperature.latitude.values, pressure.latitude.values)
        and np.array_equal(temperature.longitude.values, dewpoint.longitude.values)
        and np.array_equal(temperature.longitude.values, pressure.longitude.values)
    ):
        raise ValueError("ERA5 temperature, dewpoint, and pressure grids do not align")

    actual_times = temperature.time.values.astype("datetime64[h]")
    first_time = np.datetime64(f"{year}-{month:02d}-01T00", "h")
    next_year = year + month // 12
    next_month_number = month % 12 + 1
    next_month = np.datetime64(
        f"{next_year}-{next_month_number:02d}-01T00", "h"
    )
    expected_times = np.arange(
        first_time, next_month, np.timedelta64(3, "h")
    )
    if not np.array_equal(actual_times, expected_times):
        raise ValueError(
            f"ERA5 month {year}-{month:02d} is not a complete 3-hourly series"
        )

    tw_3hourly = davies_jones_wet_bulb(
        temperature.values,
        dewpoint.values,
        pressure.values,
    )
    tw_daily = three_hourly_to_daily_max(tw_3hourly, time_axis=0)
    days = np.arange(
        first_time.astype("datetime64[D]"),
        next_month.astype("datetime64[D]"),
        np.timedelta64(1, "D"),
    )
    return xr.DataArray(
        tw_daily,
        dims=("time", "latitude", "longitude"),
        coords={
            "time": days,
            "latitude": temperature.latitude,
            "longitude": temperature.longitude,
        },
        name="tw_daily",
        attrs={
            "long_name": "daily maximum 2 m wet-bulb temperature",
            "units": "degree_Celsius",
            "wet_bulb_method": "Davies-Jones (2008), pressure dependent",
            "pressure_source": "ERA5 surface pressure",
            "near_saturation_tolerance_degC": 0.01,
        },
    )


def build_year(
    year: int,
    output_path: Path,
    *,
    download_directory: Path | None = None,
) -> Path:
    """Fetch ERA5 month-by-month, compute daily Tw and annual p95 masks."""
    client = cdsapi.Client()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    if download_directory is None:
        with tempfile.TemporaryDirectory(prefix="rcmes-era5-") as temporary:
            monthly = [
                _daily_wet_bulb_for_month(client, year, month, Path(temporary))
                for month in range(1, 13)
            ]
    else:
        download_directory.mkdir(parents=True, exist_ok=True)
        monthly = [
            _daily_wet_bulb_for_month(client, year, month, download_directory)
            for month in range(1, 13)
        ]
    tw_time_lat_lon = xr.concat(monthly, dim="time")

    tw_lat_lon_day = tw_time_lat_lon.transpose(
        "latitude", "longitude", "time"
    )
    event_mask = annual_percentile_mask(
        tw_lat_lon_day.values,
        percentile=95.0,
        day_axis=2,
    )
    humid_heat = xr.DataArray(
        event_mask.astype(np.uint8),
        dims=tw_lat_lon_day.dims,
        coords=tw_lat_lon_day.coords,
        name="humidheatdays",
        attrs={
            "long_name": "days at or above the annual wet-bulb 95th percentile",
            "threshold_percentile": 95.0,
        },
    )
    dataset = xr.Dataset(
        {
            "tw_daily": tw_lat_lon_day,
            "humidheatdays": humid_heat,
        },
        attrs={
            "title": f"ERA5 Davies-Jones wet-bulb daily maxima, {year}",
            "dataset": DATASET,
            "wet_bulb_method": "Davies-Jones (2008), pressure dependent",
            "near_saturation_tolerance_degC": 0.01,
            "era5_temporal_sampling": "hourly ERA5 fields sampled every 3 hours",
            "tw_aggregation": (
                "compute Tw at 3-hourly times; average adjacent pairs to 6-hourly; "
                "take daily maximum of the four 6-hourly means"
            ),
            "humid_heat_definition": (
                "per-grid-cell annual 95th percentile; Hazen quantile; NaNs omitted"
            ),
            "area_north_west_south_east": str(AREA),
            "grid_degrees": str(GRID),
        },
    )
    dataset.to_netcdf(output_path)
    return output_path


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Build daily ERA5 Davies-Jones wet-bulb temperature for one year."
    )
    parser.add_argument("--year", type=int, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--download-directory",
        type=Path,
        help="keep monthly ERA5 source files here and reuse them on later runs",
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
