"""Reproducible random-placement null models for event associations."""

from __future__ import annotations

from typing import Protocol

import numpy as np
from numpy.typing import ArrayLike, NDArray

from rcmes.analysis.association import nearby_event_mask


class RandomChoice(Protocol):
    """Subset of NumPy's Generator interface used by these routines."""

    def choice(self, a: int, size: int, replace: bool = ...) -> NDArray[np.intp]: ...

    def random(self, size: int) -> NDArray[np.float64]: ...


def randomize_fixed_count(
    event_count: int,
    n_days: int,
    rng: RandomChoice,
) -> NDArray[np.bool_]:
    """Place exactly ``event_count`` distinct event days among ``n_days``.

    This is the recommended null-model sampler. The count cannot exceed the
    available number of days, and all samples are reproducible when ``rng`` is
    a seeded ``numpy.random.Generator``.
    """
    _validate_counts(event_count, n_days)
    if not hasattr(rng, "choice"):
        raise TypeError("rng must provide NumPy Generator's choice method")
    occupied = np.zeros(n_days, dtype=bool)
    if event_count:
        occupied[rng.choice(n_days, size=event_count, replace=False)] = True
    return occupied


def legacy_randomize_from_uniforms(
    event_count: int,
    n_days: int,
    uniform_draws: ArrayLike,
) -> NDArray[np.bool_]:
    """Reproduce MATLAB ``round(rand*N)`` placement for supplied draws.

    The historical code samples with replacement and maps a rounded zero to
    day one. This adapter makes those semantics testable without pretending a
    NumPy RNG stream is identical to MATLAB's random stream. To reproduce an
    old MATLAB trial exactly, pass the corresponding MATLAB uniform variates.
    """
    _validate_counts(event_count, n_days)
    draws = np.asarray(uniform_draws, dtype=np.float64)
    if draws.shape != (event_count,):
        raise ValueError(
            f"expected {event_count} uniform draws, got shape {draws.shape}"
        )
    if np.any(~np.isfinite(draws)) or np.any((draws < 0) | (draws >= 1)):
        raise ValueError("uniform draws must be finite values in [0, 1)")
    one_based_days = np.floor(draws * n_days + 0.5).astype(np.int64)
    one_based_days = np.maximum(one_based_days, 1)
    occupied = np.zeros(n_days, dtype=bool)
    occupied[one_based_days - 1] = True
    return occupied


def randomized_nearby_fraction(
    humid_heat_count: int,
    event_count: int,
    *,
    n_years: int,
    days_per_year: int,
    n_trials: int = 10,
    radius: int = 1,
    rng: np.random.Generator,
) -> NDArray[np.float64]:
    """Estimate the random fraction of humid-heat days near an event.

    Each trial independently places the fixed humid-heat and event counts
    without replacement in the pooled year/day slots. Neighbor checks remain
    within each year; the final day of one JJAS season is not adjacent to the
    first day of the next. The result has one fraction per trial.
    """
    if not isinstance(n_years, (int, np.integer)) or n_years <= 0:
        raise ValueError("n_years must be a positive integer")
    if not isinstance(days_per_year, (int, np.integer)) or days_per_year <= 0:
        raise ValueError("days_per_year must be a positive integer")
    if not isinstance(n_trials, (int, np.integer)) or n_trials <= 0:
        raise ValueError("n_trials must be a positive integer")
    if not isinstance(radius, (int, np.integer)) or radius < 0:
        raise ValueError("radius must be a non-negative integer")
    n_slots = n_years * days_per_year
    _validate_counts(humid_heat_count, n_slots)
    _validate_counts(event_count, n_slots)
    if not isinstance(rng, np.random.Generator):
        raise TypeError("rng must be a numpy.random.Generator")

    if humid_heat_count == 0:
        return np.full(n_trials, np.nan, dtype=np.float64)

    fractions = np.empty(n_trials, dtype=np.float64)
    for trial in range(n_trials):
        humid_heat = randomize_fixed_count(humid_heat_count, n_slots, rng)
        event = randomize_fixed_count(event_count, n_slots, rng)
        humid_heat = humid_heat.reshape(n_years, days_per_year)
        event = event.reshape(n_years, days_per_year)
        associated = humid_heat & nearby_event_mask(
            event, day_axis=1, radius=radius
        )
        fractions[trial] = np.count_nonzero(associated) / humid_heat_count
    return fractions


def _validate_counts(event_count: int, n_days: int) -> None:
    if not isinstance(event_count, (int, np.integer)):
        raise ValueError("event_count must be an integer")
    if not isinstance(n_days, (int, np.integer)):
        raise ValueError("n_days must be an integer")
    if n_days <= 0:
        raise ValueError("n_days must be positive")
    if not 0 <= event_count <= n_days:
        raise ValueError(
            f"event_count must be between 0 and n_days ({n_days}), "
            f"got {event_count}"
        )
