"""Compare the Python Lanczos fraction with MATLAB helper output."""

from pathlib import Path

import numpy as np
import pytest

from rcmes.definitions.ivt_filter import positive_anomaly_lowpass_fraction
from rcmes.io.mat_compat import read_mat73


ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "saved_arrays" / "ivtarrays.mat"
REFERENCE = ROOT / "tests" / "fixtures" / "matlab_ivt_lanczos_cells.mat"
MATLAB_CELLS = [(20, 20), (40, 50), (80, 80)]
WINDOW_LENGTHS = [5, 7, 10, 15, 20]
pytestmark = pytest.mark.skipif(
    not SOURCE.is_file() or not REFERENCE.is_file(),
    reason="IVT source or generated MATLAB filter reference is unavailable",
)


@pytest.mark.parametrize("cell_index", range(len(MATLAB_CELLS)))
def test_lanczos_fraction_matches_matlab_for_all_windows(cell_index):
    lat_index, lon_index = MATLAB_CELLS[cell_index]
    anomaly = read_mat73(
        SOURCE,
        names=["ivtmags_anoms"],
        selections={
            "ivtmags_anoms": (
                lat_index - 1,
                lon_index - 1,
                slice(None),
                slice(None),
            )
        },
    )["ivtmags_anoms"]
    for window_index, window_length in enumerate(WINDOW_LENGTHS):
        expected = read_mat73(
            REFERENCE,
            names=["ivt_lf_fraction"],
            selections={
                "ivt_lf_fraction": (
                    slice(None),
                    slice(None),
                    cell_index,
                    window_index,
                )
            },
        )["ivt_lf_fraction"]
        actual = positive_anomaly_lowpass_fraction(
            anomaly.reshape(-1, order="F"), window_length=window_length
        ).reshape(anomaly.shape, order="F")
        np.testing.assert_allclose(
            actual,
            expected,
            rtol=1e-12,
            atol=1e-12,
            equal_nan=True,
        )
