import pytest

from rcmes.config import AnalysisConfig, GridSpec, StudyConfig


def test_default_config_matches_matlab_domain_and_season():
    config = AnalysisConfig()

    assert config.study.grid.shape == (101, 101)
    assert config.study.n_years == 23
    assert config.study.n_season_days == 122
    assert config.study.season_slice == slice(151, 273)
    assert config.random_trials == 10


def test_grid_requires_extent_to_align_to_resolution():
    with pytest.raises(ValueError, match="integer multiple"):
        GridSpec(south=25, north=50, west=-125, east=-100.1)


def test_invalid_season_and_year_ranges_are_rejected():
    with pytest.raises(ValueError, match="season"):
        StudyConfig(season_start_doy=274, season_end_doy=273)
    with pytest.raises(ValueError, match="start_year"):
        StudyConfig(start_year=2024, end_year=2023)


def test_analysis_options_are_validated():
    with pytest.raises(ValueError, match="random_trials"):
        AnalysisConfig(random_trials=0)
