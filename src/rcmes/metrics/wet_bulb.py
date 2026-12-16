"""Pressure-dependent Davies-Jones wet-bulb calculations for ERA5 fields."""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike, NDArray


_FREEZING_K = 273.15
_EPSILON = 0.622
_KAPPA = 0.2854
_LAMBDA = 3.504
_REFERENCE_PRESSURE_HPA = 1000.0
_SATURATION_ALPHA = 17.67
_SATURATION_BETA = 243.5
_SUPERSATURATION_TOLERANCE_C = 0.01


def davies_jones_wet_bulb(
    temperature_c: ArrayLike,
    dewpoint_c: ArrayLike,
    pressure_pa: ArrayLike,
) -> NDArray[np.float64]:
    """Calculate wet-bulb temperature (degC) from T, Td, and pressure.

    The implementation solves the Davies-Jones pseudoadiabatic wet-bulb
    equation with vectorized bisection. Temperature and dewpoint are in
    Celsius; pressure is in Pa. Nonfinite, supersaturated, or unphysical
    input tuples return NaN. ERA5's rounded fields can have dewpoint exceed
    temperature by a few thousandths of a degree; those cases are treated as
    saturated, while larger supersaturation remains invalid.
    """
    temperature, dewpoint, pressure = np.broadcast_arrays(
        np.asarray(temperature_c, dtype=np.float64),
        np.asarray(dewpoint_c, dtype=np.float64),
        np.asarray(pressure_pa, dtype=np.float64),
    )
    output = np.full(temperature.shape, np.nan, dtype=np.float64)
    flat_t = temperature.ravel()
    flat_td = dewpoint.ravel()
    flat_p = pressure.ravel() / 100.0
    valid = (
        np.isfinite(flat_t)
        & np.isfinite(flat_td)
        & np.isfinite(flat_p)
        & (flat_td <= flat_t + _SUPERSATURATION_TOLERANCE_C)
        & (flat_t + _FREEZING_K > 150.0)
        & (flat_td + _FREEZING_K > 150.0)
        & (flat_p > 0.0)
    )
    dewpoint_c = np.minimum(flat_td, flat_t)
    saturated = (
        valid
        & ((flat_t - dewpoint_c) <= _SUPERSATURATION_TOLERANCE_C)
        & (
            flat_p
            > _saturation_vapor_pressure_hpa(flat_t + _FREEZING_K)
        )
    )
    output.ravel()[saturated] = flat_t[saturated]
    valid &= ~saturated
    if not np.any(valid):
        return output

    t_k = flat_t[valid] + _FREEZING_K
    td_k = dewpoint_c[valid] + _FREEZING_K
    p_hpa = flat_p[valid]
    with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
        vapor_pressure = _saturation_vapor_pressure_hpa(td_k)
        saturation_at_t = _saturation_vapor_pressure_hpa(t_k)
        relative_humidity = vapor_pressure / saturation_at_t
        mixing_ratio_gkg = (
            1000.0 * _EPSILON * vapor_pressure / (p_hpa - vapor_pressure)
        )
        lcl_temperature = 1.0 / (
            1.0 / (t_k - 55.0) - np.log(relative_humidity) / 2840.0
        ) + 55.0

        theta_dl = (
            t_k
            * (_REFERENCE_PRESSURE_HPA / (p_hpa - vapor_pressure)) ** _KAPPA
            * (t_k / lcl_temperature) ** (mixing_ratio_gkg * 0.00028)
        )
        theta_e = theta_dl * np.exp(
            (3.036 / lcl_temperature - 0.00178)
            * mixing_ratio_gkg
            * (1.0 + 0.000448 * mixing_ratio_gkg)
        )
        equivalent_temperature = theta_e * (
            p_hpa / _REFERENCE_PRESSURE_HPA
        ) ** _KAPPA
        target = (_FREEZING_K / equivalent_temperature) ** _LAMBDA

    valid_thermo = (
        np.isfinite(relative_humidity)
        & (relative_humidity > 0.0)
        & (relative_humidity <= 1.0 + 1e-10)
        & np.isfinite(mixing_ratio_gkg)
        & np.isfinite(target)
        & (p_hpa > vapor_pressure)
        & (equivalent_temperature > 0.0)
    )
    result_indices = np.flatnonzero(valid)
    if not np.any(valid_thermo):
        return output

    t_k = t_k[valid_thermo]
    td_k = td_k[valid_thermo]
    p_hpa = p_hpa[valid_thermo]
    target = target[valid_thermo]
    result_indices = result_indices[valid_thermo]

    lower = td_k.copy()
    upper = t_k.copy()
    f_lower = _davies_jones_function(lower, p_hpa)
    f_upper = _davies_jones_function(upper, p_hpa)
    bracketed = (
        np.isfinite(f_lower)
        & np.isfinite(f_upper)
        & (f_lower >= target)
        & (f_upper <= target)
    )
    if np.any(bracketed):
        lo = lower[bracketed]
        hi = upper[bracketed]
        p = p_hpa[bracketed]
        x = target[bracketed]
        for _ in range(52):
            midpoint = (lo + hi) / 2.0
            move_lower = _davies_jones_function(midpoint, p) > x
            lo = np.where(move_lower, midpoint, lo)
            hi = np.where(move_lower, hi, midpoint)
        output.ravel()[result_indices[bracketed]] = (
            (lo + hi) / 2.0 - _FREEZING_K
        )
    return output


def three_hourly_to_daily_max(
    wet_bulb_3hourly: ArrayLike,
    *,
    time_axis: int = 0,
) -> NDArray[np.float64]:
    """Reproduce MATLAB's 3-hour -> paired 6-hour mean -> daily maximum.

    Each day must contain eight ordered 3-hour samples. Pair means propagate
    NaNs, as MATLAB ``mean`` does here; the daily maximum omits missing 6-hour
    bins, as MATLAB ``max`` does. An all-missing day remains NaN.
    """
    values = np.asarray(wet_bulb_3hourly, dtype=np.float64)
    if values.ndim == 0:
        raise ValueError("wet_bulb_3hourly must have a time axis")
    axis = int(time_axis)
    if axis < 0:
        axis += values.ndim
    if not 0 <= axis < values.ndim:
        raise ValueError(f"time_axis {time_axis} is invalid for {values.ndim}-D input")

    ordered = np.moveaxis(values, axis, 0)
    if ordered.shape[0] == 0 or ordered.shape[0] % 8:
        raise ValueError("time dimension must contain a positive multiple of 8 samples")
    grouped = ordered.reshape(
        (ordered.shape[0] // 8, 4, 2, *ordered.shape[1:])
    )
    with np.errstate(invalid="ignore"):
        six_hour = np.mean(grouped, axis=2)
    daily = np.max(np.where(np.isnan(six_hour), -np.inf, six_hour), axis=1)
    all_missing = np.all(np.isnan(six_hour), axis=1)
    daily[all_missing] = np.nan
    return np.moveaxis(daily, 0, axis)


def _saturation_vapor_pressure_hpa(temperature_k: NDArray) -> NDArray:
    temperature_c = temperature_k - _FREEZING_K
    return 6.112 * np.exp(
        _SATURATION_ALPHA
        * temperature_c
        / (temperature_c + _SATURATION_BETA)
    )


def _davies_jones_function(
    temperature_k: NDArray,
    pressure_hpa: NDArray,
) -> NDArray:
    with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
        saturation_pressure = _saturation_vapor_pressure_hpa(temperature_k)
        pressure_term = _REFERENCE_PRESSURE_HPA * (
            pressure_hpa / _REFERENCE_PRESSURE_HPA
        ) ** (_KAPPA * _LAMBDA)
        mixing_ratio = (
            _EPSILON
            * saturation_pressure
            / (pressure_term - saturation_pressure)
        )
        moist_correction = (3036.0 / temperature_k - 1.78) * (
            mixing_ratio + 0.448 * mixing_ratio**2
        )
        return (
            (_FREEZING_K / temperature_k) ** _LAMBDA
            * np.abs(1.0 - saturation_pressure / pressure_term)
            ** (_KAPPA * _LAMBDA)
            * np.exp(-_LAMBDA * moist_correction)
        )
