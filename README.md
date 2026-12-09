# Forecasting Ocean Surface Currents

This repository contains the analysis code, summary tables, and figures for a study of hourly HF radar surface-current velocities in the Mid-Atlantic. The study compares Gauss–Markov benchmarks with sparse UV-ARX and MV-ARX models, with and without neighboring predictors. Forecasts cover 1–12 hours ahead at 2,320 common locations in winter and summer 2025.

## Download the data

Download the three files individually from the [HF Radar Data release (`data-2025-v1`)](https://github.com/abhishekthakur2641/ocean-surface-current-forecasting/releases/tag/data-2025-v1). Place them in the following directories in your local checkout.

| File | Directory | Use |
| --- | --- | --- |
| `CODAR_EASTCOAST_2025.mat` | `data-preparation-and-eda/` | Input for data preprocessing |
| `hf_radar_winter_NA50.csv` | `methodology/` | Winter forecasting input |
| `hf_radar_summer_NA50.csv` | `methodology/` | Summer forecasting input |

GitHub lists the datasets separately from the source-code archives. The two seasonal CSVs let you start with model fitting. To regenerate them, run [`01_data_preprocessing.R`](data-preparation-and-eda/01_data_preprocessing.R) from `data-preparation-and-eda/` and copy its two `NA50` CSV outputs into `methodology/`.

## Repository layout

| Directory | Contents |
| --- | --- |
| [`data-preparation-and-eda/`](data-preparation-and-eda/) | Preprocessing, missingness analysis, exploratory analysis, forecast-pair availability, and stability checks |
| [`methodology/`](methodology/) | R and MATLAB forecasting code, SLURM job arrays, and scripts that combine location-level outputs |
| [`results/scripts/`](results/scripts/) | Forecast evaluation and coefficient-dependence analysis |
| [`results/summaries/`](results/summaries/), [`results/tables/`](results/tables/), and [`results/figures/`](results/figures/) | Included CSV and text summaries, LaTeX tables, and figures |

## Reproduce the analysis

1. **Set up the environment.** The SLURM scripts load R 4.6.1. The GM and GM-I benchmarks also require MATLAB. Adjust the SLURM partition and module names for your cluster. Install the R packages loaded by the scripts you plan to run. These include `TideHarmonics`, `glmnet`, `fDMA`, and `arrow` for the methodology and output aggregation, and `duckdb` for results analysis.
2. **Run the forecasts by season.** In a separate working directory for each season, use a copy of `methodology/`, create a `logs/` directory, and set `DATA_FILE` in [`common_setup.R`](methodology/common_setup.R) to the corresponding CSV. Submit the `submit_method*_array.sh` jobs from that directory. For each season, run UV-ARX (method 1) and UV-ARX-N (method 2) first and let their jobs finish before starting the corresponding MV-ARX (method 3) and MV-ARX-N (method 4) jobs. This order reduces computation time for the corresponding multivariate models.

   The job names map to models as follows.

   | Script suffix | Forecasting model |
   | --- | --- |
   | `method0_array.sh` | GM |
   | `method0_with_impute_array.sh` | GM-I |
   | `method1_array.sh` | UV-ARX |
   | `method2_array.sh` | UV-ARX-N |
   | `method3_array.sh` | MV-ARX |
   | `method4_array.sh` | MV-ARX-N |

3. **Combine and analyze the forecasts.** After each array completes, run its matching `submit_combine_method*.sh` script from the same seasonal directory. Make the combined outputs available in `winter/` and `summer/` below your analysis working directory. From that directory, run [`all_results.R`](results/scripts/all_results.R) with `PLOT_ONLY=FALSE` to recompute summaries. Its default plot-only mode expects precomputed inputs in `Combined Analysis R/csv/`. The repository includes selected summaries and figures for inspection. A full rerun requires generating the location-level forecast outputs.

   To recompute the coefficient-dependence results, first set `SAVE_COMBINED_FORECASTS` and `SAVE_COMBINED_RESIDUALS` to `TRUE` in `all_results.R` and run it with `PLOT_ONLY=FALSE`. Then, from the same analysis working directory, run [`coefficient_dependence_results.R`](results/scripts/coefficient_dependence_results.R) with `PLOT_ONLY=FALSE`. It reads the seasonal coefficient Parquet files and the combined forecast and residual-diagnostic files, then writes its outputs under `Coefficient Dependence Analysis/`.
