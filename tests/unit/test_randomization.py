import numpy as np
import pytest

from rcmes.analysis.association import associated_humid_heat_mask
from rcmes.analysis.randomization import (
    legacy_randomize_from_uniforms,
    randomize_fixed_count,
    randomized_nearby_fraction,
)


def test_fixed_count_placement_is_unique_and_reproducible():
    first = randomize_fixed_count(17, 100, np.random.default_rng(42))
    second = randomize_fixed_count(17, 100, np.random.default_rng(42))

    np.testing.assert_array_equal(first, second)
    assert first.sum() == 17


def test_fixed_count_rejects_impossible_sample():
    with pytest.raises(ValueError, match="event_count"):
        randomize_fixed_count(4, 3, np.random.default_rng(1))


def test_legacy_placement_reproduces_rounding_and_collisions():
    result = legacy_randomize_from_uniforms(
        event_count=4,
        n_days=4,
        uniform_draws=[0.0, 0.0, 0.375, 0.999],
    )

    np.testing.assert_array_equal(result, [True, True, False, True])
    assert result.sum() == 3


def test_legacy_placement_requires_valid_uniform_draws():
    with pytest.raises(ValueError, match=r"\[0, 1\)"):
        legacy_randomize_from_uniforms(2, 4, [0.2, 1.0])


def test_random_nearby_fraction_is_reproducible_and_bounded():
    first = randomized_nearby_fraction(
        20,
        10,
        n_years=2,
        days_per_year=20,
        n_trials=5,
        rng=np.random.default_rng(52),
    )
    second = randomized_nearby_fraction(
        20,
        10,
        n_years=2,
        days_per_year=20,
        n_trials=5,
        rng=np.random.default_rng(52),
    )

    np.testing.assert_array_equal(first, second)
    assert np.all((0 <= first) & (first <= 1))


def test_random_nearby_association_does_not_join_year_boundaries():
    humid_heat = np.array([[0, 1], [0, 0]], dtype=np.int8)
    event = np.array([[0, 0], [1, 0]], dtype=np.int8)

    associated = associated_humid_heat_mask(
        humid_heat, event, day_axis=1, radius=1
    )

    np.testing.assert_array_equal(associated, np.zeros_like(humid_heat, dtype=bool))


def test_zero_humid_heat_count_has_undefined_fraction():
    fractions = randomized_nearby_fraction(
        0,
        1,
        n_years=1,
        days_per_year=5,
        n_trials=3,
        rng=np.random.default_rng(1),
    )

    assert np.all(np.isnan(fractions))
