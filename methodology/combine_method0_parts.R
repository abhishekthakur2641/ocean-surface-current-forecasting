library(dplyr)
library(readr)

expected_parts <- 2320L

# -------------------- Hourly forecasts --------------------

hourly_files <- list.files(
  pattern = "^hourly_forecast_gm_without_impute_12hours_part[0-9]+\\.csv$",
  full.names = TRUE
)

if (length(hourly_files) != expected_parts) {
  stop(
    "Expected ", expected_parts,
    " hourly forecast part files, but found ",
    length(hourly_files), "."
  )
}

hourly_gm <- hourly_files %>%
  lapply(readr::read_csv, show_col_types = FALSE) %>%
  dplyr::bind_rows() %>%
  dplyr::arrange(loc_id, window_id, horizon)

readr::write_csv(
  hourly_gm,
  "hourly_forecast_gm_without_impute_12hours.csv"
)


cat("All Method 0 Gauss-Markov parts combined successfully.\n")