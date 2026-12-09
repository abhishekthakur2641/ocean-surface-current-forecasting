# Forecasting Ocean Surface Currents

This repository contains code, figures, and tables for forecasting hourly HF radar surface-current velocities in the Mid-Atlantic. The study compares Gauss–Markov benchmarks with sparse UV-ARX and MV-ARX models, with and without neighboring predictors, for 1–12-hour forecasts at 2,320 locations in winter and summer 2025.

## Download the data

The [HF Radar Data release (`data-2025-v1`)](https://github.com/abhishekthakur2641/ocean-surface-current-forecasting/releases/tag/data-2025-v1) contains the raw MATLAB file and both seasonal forecasting CSVs. The guides below explain where to place each file.

## Reproduce the analysis

1. [**Data preparation and exploratory analysis**](data-preparation-and-eda/README.md) — Prepare the seasonal data and reproduce the missingness and exploratory analyses. If you start with the released seasonal CSVs, proceed to step 2.
2. [**Forecasting methodology**](methodology/README.md) — Set up the seasonal SLURM jobs and combine their outputs. For each season, finish UV-ARX and UV-ARX-N before starting the corresponding multivariate models.
3. [**Results and coefficient dependence**](results/README.md) — Recompute the main results and coefficient-dependence outputs, or browse the included summaries, tables, and figures.
