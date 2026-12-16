"""Compare the precipitation threshold categories with MATLAB saved arrays."""

from pathlib import Path

import numpy as np
import pytest

from rcmes.definitions.precipitation import summer_precipitation_categories
from rcmes.io.mat_compat import read_mat73


ROOT = Path(__file__).resolve().parents[2]
MAT_FILE = ROOT / "saved_arrays" / "preciparrays.mat"
pytestmark = pytest.mark.skipif(
    not MAT_FILE.is_file(),
    reason="MATLAB precipitation reference arrays are unavailable",
)


@pytest.mark.parametrize("lat_index,lon_index", [(20, 20), (40, 50), (80, 80)])
def test_summer_precipitation_categories_match_matlab(lat_index, lon_index):
    names = [
        "precip_daily_allyears",
        "summer0p5pctprecipdays",
        "summer1pctprecipdays",
        "summer2pctprecipdays",
    ]
    data = read_mat73(
        MAT_FILE,
        names=names,
        selections={
            name: (lat_index, lon_index, slice(None), slice(None))
            for name in names
        },
    )
    actual = summer_precipitation_categories(
        data["precip_daily_allyears"],
        day_axis=0,
        season_slice=slice(151, 273),
    )
    np.testing.assert_array_equal(
        actual.between_0_5_and_1_percent,
        data["summer0p5pctprecipdays"] == 1,
    )
    np.testing.assert_array_equal(
        actual.between_1_and_2_percent,
        data["summer1pctprecipdays"] == 1,
    )
    np.testing.assert_array_equal(
        actual.above_2_percent,
        data["summer2pctprecipdays"] == 1,
    )
