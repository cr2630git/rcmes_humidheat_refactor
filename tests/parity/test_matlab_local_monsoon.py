"""Compare the local monsoon rule with saved MATLAB day masks."""

from pathlib import Path

import numpy as np
import pytest

from rcmes.definitions.ivt_filter import positive_anomaly_lowpass_fraction
from rcmes.definitions.monsoon import define_local_monsoon
from rcmes.io.mat_compat import read_mat73


ROOT = Path(__file__).resolve().parents[2]
IVT_SOURCE = ROOT / "saved_arrays" / "ivtarrays.mat"
PRECIP_SOURCE = ROOT / "saved_arrays" / "preciparrays.mat"
MATLAB_OUTPUT = ROOT / "saved_arrays" / "saved_days.mat"
MATLAB_CELLS = [(20, 20), (40, 50), (80, 80)]
pytestmark = pytest.mark.skipif(
    not all(path.is_file() for path in (IVT_SOURCE, PRECIP_SOURCE, MATLAB_OUTPUT)),
    reason="IVT, precipitation, or MATLAB monsoon arrays are unavailable",
)


def _read_cell(path, name, cell):
    lat_index, lon_index = cell
    return read_mat73(
        path,
        names=[name],
        selections={
            name: (
                lat_index - 1,
                lon_index - 1,
                slice(None),
                slice(None),
            )
        },
    )[name]


@pytest.mark.parametrize("cell", MATLAB_CELLS)
def test_local_monsoon_mask_matches_saved_matlab(cell):
    anomalies = _read_cell(IVT_SOURCE, "ivtmags_anoms", cell)
    low_frequency_fraction = positive_anomaly_lowpass_fraction(
        anomalies.reshape(-1, order="F"), window_length=20
    ).reshape(anomalies.shape, order="F")
    magnitude_percentile = _read_cell(
        IVT_SOURCE, "ivtmags_pctiles", cell
    )
    direction = _read_cell(IVT_SOURCE, "ivtdirs", cell)
    precipitation = _read_cell(
        PRECIP_SOURCE, "summer2pctprecipdays", cell
    )
    actual_mask = define_local_monsoon(
        low_frequency_fraction,
        magnitude_percentile,
        direction,
        precipitation,
        day_axis=0,
    )
    actual = np.where(actual_mask, 1.0, np.nan)
    expected = _read_cell(MATLAB_OUTPUT, "monsoondays_new", cell)

    np.testing.assert_equal(actual, expected)
