# Forecasting methodology

This folder contains the R and MATLAB forecast implementations and the SLURM scripts that fit models and combine their outputs. Download the seasonal CSVs using the [data instructions](../README.md#download-the-data).

## Prepare each season

Use a separate copy of this folder for winter and summer, place the corresponding `NA50` CSV in each copy, and create a `logs/` directory before submitting jobs. Set `DATA_FILE` in [`common_setup.R`](common_setup.R) to the seasonal CSV. This file also holds the training-window length, forecast horizons, lag orders, and bootstrap settings. Adjust the SLURM partition and module names for your cluster. GM and GM-I require MATLAB.

## Submit and combine jobs

Submit the array and combine jobs from the seasonal working directory. Each array has 2,320 tasks, one per location. Run the matching combine job after its array completes successfully.

| Model | Forecast array | Combine job |
| --- | --- | --- |
| GM | [`submit_method0_array.sh`](submit_method0_array.sh) | [`submit_combine_method0.sh`](submit_combine_method0.sh) |
| GM-I | [`submit_method0_with_impute_array.sh`](submit_method0_with_impute_array.sh) | [`submit_combine_method0_with_impute.sh`](submit_combine_method0_with_impute.sh) |
| UV-ARX | [`submit_method1_array.sh`](submit_method1_array.sh) | [`submit_combine_method1.sh`](submit_combine_method1.sh) |
| UV-ARX-N | [`submit_method2_array.sh`](submit_method2_array.sh) | [`submit_combine_method2.sh`](submit_combine_method2.sh) |
| MV-ARX | [`submit_method3_array.sh`](submit_method3_array.sh) | [`submit_combine_method3.sh`](submit_combine_method3.sh) |
| MV-ARX-N | [`submit_method4_array.sh`](submit_method4_array.sh) | [`submit_combine_method4.sh`](submit_combine_method4.sh) |

Run UV-ARX and UV-ARX-N first, as described in the [main workflow](../README.md#reproduce-the-analysis). For MV-ARX-N, finish the MV-ARX array first as well. When the own-location and neighbor lag orders match, method 4 can reuse the location-level MV-ARX coefficient Parquet files from method 3. Keep those part files available until method 4 finishes. If they are in a different directory, set `METHOD3_DIR` to that directory before submitting method 4.

Keep the combined winter and summer outputs in separate folders. See the [results workflow](../results/README.md) for the expected analysis layout.
