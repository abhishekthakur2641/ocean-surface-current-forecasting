library(dplyr)
library(readr)
library(DBI)
library(duckdb)

expected_parts <- 2320L

# -------------------- All coefficients --------------------

coef_files <- list.files(
  pattern = "^coefficients_uv_arx_neighbor_part[0-9]+\\.parquet$",
  full.names = TRUE
)

if (length(coef_files) != expected_parts) {
  stop(
    "Expected ", expected_parts,
    " coefficient part files, but found ",
    length(coef_files), "."
  )
}

# Stream coefficients directly to Parquet without global sorting.
combine_coefficients <- function(files, output) {
  temp_dir <- tempfile(pattern = "duckdb_spill_", tmpdir = Sys.getenv("DUCKDB_TEMP_ROOT", tempdir()))
  if (!dir.create(temp_dir)) stop("Cannot create DuckDB temporary directory: ", temp_dir)
  temp_output <- tempfile(pattern = paste0(output, "."), tmpdir = getwd(), fileext = ".parquet")
  con <- DBI::dbConnect(duckdb::duckdb(), dbdir = ":memory:")
  on.exit({DBI::dbDisconnect(con, shutdown = TRUE); unlink(temp_dir, recursive = TRUE); unlink(temp_output)}, add = TRUE)
  quote_sql <- function(x) as.character(DBI::dbQuoteString(con, x))
  threads <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4"))
  DBI::dbExecute(con, paste0("SET threads = ", threads))
  DBI::dbExecute(con, paste0("SET memory_limit = ", quote_sql(Sys.getenv("DUCKDB_MEMORY_LIMIT", "16GB"))))
  DBI::dbExecute(con, paste0("SET temp_directory = ", quote_sql(temp_dir)))
  DBI::dbExecute(con, "SET preserve_insertion_order = false")
  inputs <- paste(quote_sql(normalizePath(files, mustWork = TRUE)), collapse = ", ")
  query <- paste0("COPY (SELECT * FROM read_parquet([", inputs, "], union_by_name = true)) TO ", quote_sql(temp_output), " (FORMAT PARQUET, COMPRESSION ZSTD, ROW_GROUP_SIZE 100000)")
  message("Combining ", length(files), " coefficient parts: ", output)
  DBI::dbExecute(con, query)
  input_rows <- DBI::dbGetQuery(con, paste0("SELECT count(*) AS n FROM read_parquet([", inputs, "], union_by_name = true)"))$n
  output_rows <- DBI::dbGetQuery(con, paste0("SELECT count(*) AS n FROM read_parquet(", quote_sql(temp_output), ")"))$n
  if (!isTRUE(input_rows == output_rows)) stop("Coefficient row count mismatch: ", input_rows, " vs ", output_rows)
  message("Validated coefficient rows: ", input_rows)
  if (!file.rename(temp_output, output)) stop("Cannot publish output: ", output)
  message("Coefficient aggregation complete: ", output)
}
combine_coefficients(coef_files, "coefficients_uv_arx_neighbor.parquet")
gc(verbose = FALSE)

# -------------------- Maximum selected lags --------------------
max_lags_files <- list.files(
  pattern = "^max_lags_uv_arx_neighbor_part[0-9]+\\.csv$",
  full.names = TRUE
)

if (length(max_lags_files) != expected_parts) {
  stop(
    "Expected ", expected_parts,
    " max lags part files, but found ",
    length(max_lags_files), "."
  )
}

max_lags_uv_neighbor <- max_lags_files %>%
  lapply(readr::read_csv, show_col_types = FALSE) %>%
  dplyr::bind_rows() %>%
  dplyr::arrange(loc_id, window_id)

readr::write_csv(
  max_lags_uv_neighbor,
  "max_lags_uv_arx_neighbor.csv"
)
rm(max_lags_uv_neighbor)
gc(verbose = FALSE)

# -------------------- Hourly forecasts --------------------
hourly_files <- list.files(
  pattern="^hourly_forecast_uv_arx_neighbor_12hours_part[0-9]+\\.csv$",
  full.names=TRUE
)

if (length(hourly_files) != expected_parts) {
  stop(
    "Expected ", expected_parts,
    " hourly forecast part files, but found ",
    length(hourly_files), "."
  )
}

hourly_uv_neighbor <- hourly_files %>%
  lapply(readr::read_csv, show_col_types=FALSE) %>%
  dplyr::bind_rows() %>%
  dplyr::arrange(loc_id, window_id, horizon)

readr::write_csv(
  hourly_uv_neighbor,
  "hourly_forecast_uv_arx_neighbor_12hours.csv"
)
rm(hourly_uv_neighbor)
gc(verbose = FALSE)

# -------------------- Residual diagnostics --------------------
res_files <- list.files(
  pattern="^residual_diagnostics_uv_arx_neighbor_part[0-9]+\\.csv$",
  full.names=TRUE
)

if (length(res_files) != expected_parts) {
  stop(
    "Expected ", expected_parts,
    " residual diagnostic part files, but found ",
    length(res_files), "."
  )
}

res_diag_uv_neighbor <- res_files %>%
  lapply(readr::read_csv, show_col_types=FALSE) %>%
  dplyr::bind_rows() %>%
  dplyr::arrange(loc_id, window_id)

readr::write_csv(
  res_diag_uv_neighbor,
  "residual_diagnostics_uv_arx_neighbor.csv"
)
rm(res_diag_uv_neighbor)
gc(verbose = FALSE)

cat("All Method 2 parts combined successfully.\n")
