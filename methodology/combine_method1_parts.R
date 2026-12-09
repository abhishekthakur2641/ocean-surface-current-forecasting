library(dplyr)
library(readr)

expected_parts <- 2320L

# -------------------- All coefficients --------------------
coef_files <- list.files(
  pattern = "^coefficients_uv_arx_part[0-9]+\\.parquet$",
  full.names = TRUE
)
if (length(coef_files) != expected_parts) {
  stop("Expected ", expected_parts,
       " coefficient part files, but found ", length(coef_files), ".")
}
coef_ds <- arrow::open_dataset(coef_files)
arrow::write_parquet(
  coef_ds %>%
    dplyr::collect() %>%
    dplyr::arrange(loc_id, window_id, response, predictor),
  sink = "coefficients_uv_arx.parquet",
  compression = "zstd"
)

# -------------------- Max Lags Results --------------------
max_lags_files <- list.files(
  pattern="^max_lags_uv_arx_part[0-9]+\\.csv$",
  full.names=TRUE
)

if (length(max_lags_files) != expected_parts) {
  stop(
    "Expected ", expected_parts,
    " max lags part files, but found ",
    length(max_lags_files), "."
  )
}

max_lags_uv <- max_lags_files %>%
  lapply(readr::read_csv, show_col_types=FALSE) %>%
  dplyr::bind_rows() %>%
  dplyr::arrange(loc_id, window_id)

readr::write_csv(
  max_lags_uv,
  "max_lags_uv_arx.csv"
)

# -------------------- Hourly forecasts --------------------
hourly_files <- list.files(
  pattern="^hourly_forecast_uv_arx_12hours_part[0-9]+\\.csv$",
  full.names=TRUE
)

if (length(hourly_files) != expected_parts) {
  stop(
    "Expected ", expected_parts,
    " hourly forecast part files, but found ",
    length(hourly_files), "."
  )
}

hourly_uv <- hourly_files %>%
  lapply(readr::read_csv, show_col_types=FALSE) %>%
  dplyr::bind_rows() %>%
  dplyr::arrange(loc_id, window_id, horizon)

readr::write_csv(
  hourly_uv,
  "hourly_forecast_uv_arx_12hours.csv"
)


# -------------------- Residual diagnostics --------------------
res_files <- list.files(
  pattern="^residual_diagnostics_uv_arx_part[0-9]+\\.csv$",
  full.names=TRUE
)

if (length(res_files) != expected_parts) {
  stop(
    "Expected ", expected_parts,
    " residual diagnostic part files, but found ",
    length(res_files), "."
  )
}

res_diag_uv <- res_files %>%
  lapply(readr::read_csv, show_col_types=FALSE) %>%
  dplyr::bind_rows() %>%
  dplyr::arrange(loc_id, window_id)

readr::write_csv(
  res_diag_uv,
  "residual_diagnostics_uv_arx.csv"
)


# -------------------- Variance ratios --------------------
var_files <- list.files(
  pattern="^tidal_variance_ratio_all_windows_part[0-9]+\\.csv$",
  full.names=TRUE
)

if (length(var_files) != expected_parts) {
  stop(
    "Expected ", expected_parts,
    " tidal variance ratio part files, but found ",
    length(var_files), "."
  )
}

variance_df <- var_files %>%
  lapply(readr::read_csv, show_col_types=FALSE) %>%
  dplyr::bind_rows() %>%
  dplyr::arrange(loc_id, window_id)

readr::write_csv(
  variance_df,
  "tidal_variance_ratio_all_windows.csv"
)

cat("All Method 1 parts combined successfully.\n")