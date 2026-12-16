import numpy as np
import pytest

from rcmes.definitions.ivt_filter import (
    lanczos_decomposition,
    lanczos_lowpass_weights,
    positive_anomaly_lowpass_fraction,
)


def test_lanczos_weights_are_symmetric_and_trimmed_to_odd_size():
    weights = lanczos_lowpass_weights(10)

    assert weights.size == 9
    np.testing.assert_array_equal(weights, weights[::-1])
    assert weights[4] == pytest.approx(0.2)


def test_lanczos_decomposition_sums_to_input_and_keeps_length():
    values = np.sin(np.linspace(0, 8 * np.pi, 200))

    low, high = lanczos_decomposition(values, 10)

    assert low.shape == high.shape == values.shape
    np.testing.assert_allclose(low + high, values, rtol=0, atol=1e-15)


def test_positive_anomaly_fraction_clips_and_omits_nonpositive_values():
    fraction = positive_anomaly_lowpass_fraction(
        [1.0, 0.0, -1.0, np.nan, 2.0], 5
    )

    assert np.isnan(fraction[1:4]).all()
    assert 0 <= fraction[0] <= 1
    assert np.isnan(fraction[4])


def test_lanczos_rejects_nonvector_or_invalid_window():
    with pytest.raises(ValueError, match="1-D"):
        lanczos_decomposition(np.ones((4, 2)), 3)
    with pytest.raises(ValueError, match="positive integer"):
        lanczos_lowpass_weights(0)
