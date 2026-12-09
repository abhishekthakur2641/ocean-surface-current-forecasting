library(dplyr)
library(readr)

expected_parts <- 2320L

# -------------------- All coefficients --------------------

coef_files <- list.files(
  pattern = "^coefficients_mv_arx_part[0-9]+\\.parquet$",
  full.names = TRUE
)

if (length(coef_files) != expected_parts) {
  stop(
    "Expected ", expected_parts,
    " coefficient part files, but found ",
    length(coef_files), "."
  )
}

# Read all coefficient part files
coef_ds <- arrow::open_dataset(coef_files)

# Combine and save as one Parquet file
arrow::write_parquet(
  coef_ds %>%
    dplyr::collect() %>%
    dplyr::arrange(loc_id, window_id, response, predictor),
  sink = "coefficients_mv_arx.parquet",
  compression = "zstd"
)

# -------------------- Maximum selected lags --------------------
max_lags_files <- list.files(
  pattern = "^max_lags_mv_arx_part[0-9]+\\.csv$",
  full.names = TRUE
)

if (length(max_lags_files) != expected_parts) {
  stop(
    "Expected ", expected_parts,
    " max lags part files, but found ",
    length(max_lags_files), "."
  )
}

max_lags_mv <- max_lags_files %>%
  lapply(readr::read_csv, show_col_types = FALSE) %>%
  dplyr::bind_rows() %>%
  dplyr::arrange(loc_id, window_id)

readr::write_csv(
  max_lags_mv,
  "max_lags_mv_arx.csv"
)

# -------------------- Hourly forecasts --------------------
hourly_files <- list.files(
  pattern="^hourly_forecast_mv_arx_12hours_part[0-9]+\\.csv$",
  full.names=TRUE
)

if (length(hourly_files) != expected_parts) {
  stop(
    "Expected ", expected_parts,
    " hourly forecast part files, but found ",
    length(hourly_files), "."
  )
}

hourly_mv <- hourly_files %>%
  lapply(readr::read_csv, show_col_types=FALSE) %>%
  dplyr::bind_rows() %>%
  dplyr::arrange(loc_id, window_id, horizon)

readr::write_csv(
  hourly_mv,
  "hourly_forecast_mv_arx_12hours.csv"
)

# -------------------- Residual diagnostics --------------------
res_files <- list.files(
  pattern="^residual_diagnostics_mv_arx_part[0-9]+\\.csv$",
  full.names=TRUE
)

if (length(res_files) != expected_parts) {
  stop(
    "Expected ", expected_parts,
    " residual diagnostic part files, but found ",
    length(res_files), "."
  )
}

res_diag_mv <- res_files %>%
  lapply(readr::read_csv, show_col_types=FALSE) %>%
  dplyr::bind_rows() %>%
  dplyr::arrange(loc_id, window_id)

readr::write_csv(
  res_diag_mv,
  "residual_diagnostics_mv_arx.csv"
)

cat("All Method 3 parts combined successfully.\n")
