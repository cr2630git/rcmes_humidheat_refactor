"""Saved-array analysis orchestration for MATLAB-produced inputs."""

from __future__ import annotations

from pathlib import Path

import numpy as np

from rcmes.analysis.relative_risk import RelativeRiskResult, derive_relative_risk
from rcmes.config import StudyConfig
from rcmes.io.mat_compat import read_mat73


_RELATIVE_RISK_CASES = {
    "ar": ("hhneararc", "frachhnearar_bytrial"),
    "monsoon": ("hhnearmonsoonc", "frachhnearmonsoon_bytrial"),
    "both": ("hhnearbothc", "frachhnearboth_bytrial"),
}


def compute_saved_relative_risk(
    input_mat: str | Path,
    study: StudyConfig = StudyConfig(),
) -> dict[str, RelativeRiskResult]:
    """Compute full-grid relative risk from one saved MATLAB result file."""
    data = read_mat73(
        input_mat,
        names=[
            "hhc",
            *(
                name
                for case in _RELATIVE_RISK_CASES.values()
                for name in case
            ),
        ],
    )
    expected_counts_shape = (*study.grid.shape, study.n_years)
    if data["hhc"].shape != expected_counts_shape:
        raise ValueError(
            f"hhc has shape {data['hhc'].shape}; expected {expected_counts_shape}"
        )

    results: dict[str, RelativeRiskResult] = {}
    for metric, (observed_name, trials_name) in _RELATIVE_RISK_CASES.items():
        if data[observed_name].shape != expected_counts_shape:
            raise ValueError(
                f"{observed_name} has shape {data[observed_name].shape}; "
                f"expected {expected_counts_shape}"
            )
        trials = data[trials_name]
        if trials.ndim != 3 or trials.shape[1:] != study.grid.shape:
            raise ValueError(
                f"{trials_name} has shape {trials.shape}; expected "
                f"(trial, {study.grid.shape[0]}, {study.grid.shape[1]})"
            )
        results[metric] = derive_relative_risk(
            data["hhc"],
            data[observed_name],
            trials,
            year_axis=-1,
            trial_axis=0,
        )
    return results


def validate_relative_risk_results(
    results: dict[str, RelativeRiskResult],
    study: StudyConfig = StudyConfig(),
) -> None:
    """Reject incomplete or wrongly shaped results before serialization."""
    if set(results) != set(_RELATIVE_RISK_CASES):
        raise ValueError(
            f"results must contain exactly {sorted(_RELATIVE_RISK_CASES)}"
        )
    for metric, result in results.items():
        for field in result:
            if np.shape(field) != study.grid.shape:
                raise ValueError(
                    f"{metric} result has shape {np.shape(field)}; "
                    f"expected {study.grid.shape}"
                )
