"""Validated study and analysis configuration."""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class GridSpec:
    """Regular latitude/longitude study grid."""

    south: float = 25.0
    north: float = 50.0
    west: float = -125.0
    east: float = -100.0
    resolution_degrees: float = 0.25

    def __post_init__(self) -> None:
        if self.south >= self.north:
            raise ValueError("south must be less than north")
        if self.west >= self.east:
            raise ValueError("west must be less than east")
        if self.resolution_degrees <= 0:
            raise ValueError("resolution_degrees must be positive")
        self._number_of_points(
            self.north - self.south, self.resolution_degrees
        )
        self._number_of_points(
            self.east - self.west, self.resolution_degrees
        )

    @staticmethod
    def _number_of_points(span: float, resolution: float | None = None) -> int:
        step = resolution
        if step is None:
            raise ValueError("resolution is required")
        intervals = span / step
        rounded = round(intervals)
        if abs(intervals - rounded) > 1e-8:
            raise ValueError("grid extent must be an integer multiple of resolution")
        return rounded + 1

    @property
    def shape(self) -> tuple[int, int]:
        """Return ``(latitude, longitude)`` cell counts, including endpoints."""
        nlat = self._number_of_points(
            self.north - self.south, self.resolution_degrees
        )
        nlon = self._number_of_points(
            self.east - self.west, self.resolution_degrees
        )
        return nlat, nlon


@dataclass(frozen=True)
class StudyConfig:
    """Study time and spatial bounds, preserving MATLAB ordinal conventions."""

    start_year: int = 2001
    end_year: int = 2023
    season_start_doy: int = 152
    season_end_doy: int = 273
    grid: GridSpec = GridSpec()

    def __post_init__(self) -> None:
        if self.start_year > self.end_year:
            raise ValueError("start_year must be less than or equal to end_year")
        if not 1 <= self.season_start_doy <= self.season_end_doy <= 366:
            raise ValueError("season day-of-year bounds must be within 1..366")

    @property
    def n_years(self) -> int:
        return self.end_year - self.start_year + 1

    @property
    def n_season_days(self) -> int:
        return self.season_end_doy - self.season_start_doy + 1

    @property
    def season_slice(self) -> slice:
        """Zero-based Python slice for the inclusive MATLAB DOY range."""
        return slice(self.season_start_doy - 1, self.season_end_doy)


@dataclass(frozen=True)
class AnalysisConfig:
    """Options shared by the pure analysis kernels."""

    study: StudyConfig = StudyConfig()
    nearby_radius_days: int = 1
    random_trials: int = 10
    random_seed: int = 0
    min_monsoon_days_per_cell: int = 20
    land_mask_threshold: float = 0.5

    def __post_init__(self) -> None:
        if self.nearby_radius_days < 0:
            raise ValueError("nearby_radius_days must be non-negative")
        if self.random_trials <= 0:
            raise ValueError("random_trials must be positive")
        if self.min_monsoon_days_per_cell < 0:
            raise ValueError("min_monsoon_days_per_cell must be non-negative")
        if not 0 <= self.land_mask_threshold <= 1:
            raise ValueError("land_mask_threshold must be in [0, 1]")
