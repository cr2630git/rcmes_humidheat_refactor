"""Integration test for the first saved-array analysis command."""

from pathlib import Path

import numpy as np
import pytest
import xarray as xr

from rcmes.cli import main
from rcmes.io.mat_compat import read_mat73


ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "saved_arrays" / "saved_countsandfractions_hybridflavor1.mat"
REFERENCE = ROOT / "tests" / "fixtures" / "matlab_relative_risk_hybrid1.mat"
pytestmark = pytest.mark.skipif(
    not SOURCE.is_file() or not REFERENCE.is_file(),
    reason="saved MATLAB inputs or relative-risk reference are unavailable",
)


def test_saved_array_cli_writes_coordinate_and_provenance_netcdf(tmp_path):
    output = tmp_path / "nested" / "relative-risk.nc"

    assert (
        main(
            [
                "analyze",
                "relative-risk",
                "--input-mat",
                str(SOURCE),
                "--output",
                str(output),
                "--flavor",
                "1",
            ]
        )
        == 0
    )

    reference = read_mat73(
        REFERENCE,
        names=[
            "relrisk_hhnearar",
            "relrisk_hhnearmonsoon",
            "relrisk_hhnearboth",
        ],
    )
    with xr.open_dataset(output) as dataset:
        np.testing.assert_array_equal(dataset.latitude.values[[0, -1]], [50, 25])
        np.testing.assert_array_equal(dataset.longitude.values[[0, -1]], [-125, -100])
        np.testing.assert_allclose(
            dataset["relative_risk_ar"].values,
            reference["relrisk_hhnearar"],
            rtol=1e-12,
            atol=1e-12,
            equal_nan=True,
        )
        np.testing.assert_allclose(
            dataset["relative_risk_monsoon"].values,
            reference["relrisk_hhnearmonsoon"],
            rtol=1e-12,
            atol=1e-12,
            equal_nan=True,
        )
        np.testing.assert_allclose(
            dataset["relative_risk_both"].values,
            reference["relrisk_hhnearboth"],
            rtol=1e-12,
            atol=1e-12,
            equal_nan=True,
        )
        assert dataset.attrs["monsoon_flavor"] == 1
        assert len(dataset.attrs["source_sha256"]) == 64
