# Data preparation and exploratory analysis

This folder prepares hourly HF radar surface-current velocities for winter and summer 2025 and analyzes missingness, dependence, and forecast-pair availability across the common study domain.

## Run the workflow

Download `CODAR_EASTCOAST_2025.mat` from the [HF Radar Data release](https://github.com/abhishekthakur2641/ocean-surface-current-forecasting/releases/tag/data-2025-v1) and place it in `data-preparation-and-eda/`. Run the scripts from this directory so their relative paths resolve correctly. Install the R packages loaded by the scripts you plan to run, including `R.matlab` and `TideHarmonics` for preprocessing.

Run preprocessing first. The four analysis scripts can then read the generated files from the same directory.

| Script | What it does |
| --- | --- |
| [`01_data_preprocessing.R`](01_data_preprocessing.R) | Reads the MATLAB file, builds the seasonal datasets and common-location CSV, and creates the imputed and tidally adjusted datasets. |
| [`02_missingness_winter_summer.R`](02_missingness_winter_summer.R) | Summarizes and plots data coverage and missingness by season. |
| [`03_eda_winter_summer.R`](03_eda_winter_summer.R) | Compares the original, imputed, and tidally adjusted series and summarizes spatial and temporal dependence. |
| [`04_forecast_pair_availability.R`](04_forecast_pair_availability.R) | Summarizes the availability of forecast–observation pairs across forecast horizons. |
| [`05_mean_variance_stability.R`](05_mean_variance_stability.R) | Examines the stability of the series’ means and variances. |

## Seasonal files

| File or suffix | Contents |
| --- | --- |
| `common_locations_winter_summer.csv` | Grid locations shared by both seasons. |
| `NA100` | Seasonal data before filtering to the common study domain. |
| `NA50` | Original observations on the common domain, with missing values retained. |
| `Imp50` | Series completed by imputation for exploratory analysis. |
| `ImpTidalAdj50` | Completed series after tidal adjustment for exploratory analysis. |

For model fitting, copy the two seasonal `NA50` CSVs to the working directories described in the [methodology README](../methodology/README.md). The release also provides those two files directly. Selected summaries and figures are available in the [results folder](../results/README.md).
