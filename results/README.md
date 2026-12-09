# Forecast evaluation and coefficient dependence

The repository includes selected [summaries](summaries/), [LaTeX tables](tables/), and [figures](figures/) for inspection. To recompute them, start with the combined seasonal outputs from the [forecasting jobs](../methodology/README.md).

## Recompute the main results

Use a working directory with the combined winter files in `winter/` and summer files in `summer/`. The scripts resolve input and output paths relative to this directory. The commands below assume you run from the repository root with those two seasonal directories in place.

For a run that also feeds the coefficient-dependence analysis, set `SAVE_COMBINED_FORECASTS` and `SAVE_COMBINED_RESIDUALS` to `TRUE` in [`all_results.R`](scripts/all_results.R) before starting it.

```bash
PLOT_ONLY=FALSE Rscript results/scripts/all_results.R
```

The script writes CSV summaries, LaTeX tables, and figures under `Combined Analysis R/`. With the two save flags enabled, it also writes `hourly_forecasts_both_seasons.parquet` and `residual_diagnostics_both_seasons.parquet` to `Combined Analysis R/combined/`.

## Recompute coefficient-dependence results

After the main results finish, run [`coefficient_dependence_results.R`](scripts/coefficient_dependence_results.R) from the same working directory. It reads the two combined Parquet files above and the four sparse ARX models’ coefficient Parquet files in each seasonal directory. If the default cluster checkpoint path is unavailable, set `COEF_CHECKPOINT_DIR` to a writable directory.

```bash
PLOT_ONLY=FALSE Rscript results/scripts/coefficient_dependence_results.R
```

The script writes tables and plots under `Coefficient Dependence Analysis/`, including cross-component and neighbor coefficient indices and their relationships with residual dependence and forecast performance.

Both scripts default to plot-only mode. That mode reads previously generated CSV summaries from each script’s output directory.
