# rcmes_humidheat_refactor
# RCMES humid-heat analysis

This repository contains a Python refactoring that reproduces and extends the analyses 
of the 2025-28 "Regional Climate Model Evaluation System" project that relate humid 
heat to atmospheric rivers and monsoon activity in the western US.
The original Matlab script is `rcmes_mainanalysis.m`.

The newly developed Python package lives in `src/rcmes`; `examples/` contains cloud-data workflows and `tests/` contains unit and MATLAB-parity checks. 'python_results' contains relative-risk outputs that can be compared against MATLAB-derived equivalents, specifically aiming toward those illustrated in 'key_figures_matlab'. 

ERA5 inputs are from the cloud-based Copernicus Data Store, while other analyses without cloud capabilities require having downloaded data arrays on hand.

## Set up

Using Conda, create a virtual environment running Python 3.13.9.

Download this repository folder (e.g. RCMES_2025-28) and navigate to it, then activate the virtual environment:

```bash
cd "/path/to/RCMES_2025-28"
conda activate heatstressenv
python --version
```

Install the optional dependencies for cloud retrieval and NetCDF processing
(and pytest for tests):

```bash
python -m pip install -e '.[science,test]'
```

Create output folders before using them, for example:
`mkdir -p python_results output`. The example programs create the parent
directory for their output file, but preparing folders explicitly helps keep
results organized.

## Analyze saved relative-risk arrays

Run the CLI as a module from the repository root. `PYTHONPATH=src` makes the
package importable without relying on the current directory or running
`cli.py` directly:

```bash
PYTHONPATH=src python -m rcmes.cli analyze relative-risk \
  --input-mat saved_arrays/saved_countsandfractions_hybridflavor1.mat \
  --output python_results/relative_risk_hybridflavor1.nc \
  --flavor 1
```

The NetCDF file contains coordinate-aware maps, including
`relative_risk_monsoon`. The flavor-1 monsoon result has been checked against
the MATLAB-produced map; the broader MATLAB parity suite also confirms
full-grid relative-risk agreement to floating-point precision.

## Retrieve ERA5 and compute daily products

Before cloud downloads, accept the ERA5 single-level dataset terms in the
Copernicus Climate Data Store and configure CDS API credentials in the file
`~/.cdsapirc`.

Compute pressure-dependent Davies–Jones wet-bulb temperature and its daily
maximum (about 15 minutes per year, depending on CDS availability):

```bash
PYTHONPATH=src python examples/compute_era5_wet_bulb.py \
  --year 2020 \
  --output output/era5_tw_2020.nc \
  --download-directory output/era5_inputs_2020
```

Retrieve ERA5 hourly total precipitation and aggregate it to daily totals:

```bash
PYTHONPATH=src python examples/download_era5_precipitation.py \
  --year 2020 \
  --output output/era5_precip_2020.nc \
  --download-directory output/era5_precip_inputs_2020
```

The download-directory options retain monthly source files so later runs can
reuse them. Wet-bulb output includes `tw_daily` and `humidheatdays`;
precipitation output includes `precip_daily` in meters of water equivalent.
Precipitation is summed from all 24 hourly accumulations per UTC day. Because
the original MATLAB workflow used 3-hourly precipitation and its interval
labeling may differ, compare daily timestamps and values before treating the
new series as exact MATLAB parity.

## Validate changes

From the repository root, run:

```bash
PYTHONPATH=src python -m pytest tests/unit tests/parity -q
```


