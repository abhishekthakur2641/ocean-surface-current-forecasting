# ============================================================
# REGIONAL RESULTS, DIAGNOSTICS AND PLOTTING: WINTER AND SUMMER
# ============================================================
# Run from ocean_currents (containing winter and summer), or set ROOT and season_dirs below.
# Large forecast files are processed one method at a time.

library(data.table)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(maps)
library(arrow)
library(DBI)
library(duckdb)

H <- 12L
ROOT <- getwd()
OUT <- file.path(ROOT, "Combined Analysis R")

for (folder in c("combined", "csv", "tex", "png", "audit")) {
  dir.create(file.path(OUT, folder), recursive = TRUE, showWarnings = FALSE)
}

ANALYZE_LOCATIONS <- TRUE
ANALYZE_HOURLY_FORECASTS <- TRUE
ANALYZE_RESIDUALS <- TRUE
ANALYZE_TIDAL_VARIANCE <- TRUE
ANALYZE_MAX_LAGS <- TRUE
ANALYZE_COEFFICIENTS <- FALSE

SAVE_COMBINED_LOCATIONS <- FALSE
SAVE_COMBINED_FORECASTS <- FALSE
SAVE_COMBINED_RESIDUALS <- FALSE
SAVE_COMBINED_TIDAL_VARIANCE <- FALSE
SAVE_COMBINED_MAX_LAGS <- FALSE
SAVE_COMBINED_COEFFICIENTS <- FALSE
SAVE_SUMMARY_CSV <- TRUE
SAVE_TEX_TABLES <- TRUE
SAVE_PLOTS <- TRUE
seasons <- c("Winter", "Summer")
season_dirs <- c(Winter = "winter", Summer = "summer")
season_path <- function(season, filename) file.path(ROOT, unname(season_dirs[season]), filename)
methods <- c("Gauss-Markov without imputation", "Gauss-Markov", "Sparse MV ARX", "Sparse UV ARX", "Sparse MV ARX-neighbor", "Sparse UV ARX-neighbor")
method_labels <- setNames(c("GM", "GM-I", "MV-ARX", "UV-ARX", "MV-ARX-N", "UV-ARX-N"), methods)
arx_methods <- methods[3:6]
arx_suffixes <- c("mv_arx", "uv_arx", "mv_arx_neighbor", "uv_arx_neighbor")
max_lag_files <- paste0("max_lags_", arx_suffixes, ".csv")
coefficient_files <- paste0("coefficients_", arx_suffixes, ".parquet")
forecast_files <- paste0("hourly_forecast_", c("gm_without_impute", "gm", arx_suffixes), "_12hours.csv")
diagnostic_files <- paste0("residual_diagnostics_", arx_suffixes, ".csv")

# ============================================================
# USEFUL FUNCTIONS
# ============================================================

rmse <- function(actual, forecasted) {
  valid <- is.finite(actual) & is.finite(forecasted)
  if (!any(valid)) return(NA_real_)
  sqrt(mean((actual[valid] - forecasted[valid])^2))
}

mae <- function(actual, forecasted) {
  valid <- is.finite(actual) & is.finite(forecasted)
  if (!any(valid)) return(NA_real_)
  mean(abs(actual[valid] - forecasted[valid]))
}

smape <- function(actual, forecasted) {
  valid <- is.finite(actual) & is.finite(forecasted)
  if (!any(valid)) return(NA_real_)
  a <- actual[valid]; f <- forecasted[valid]
  mean(ifelse(abs(a) + abs(f) == 0, 0,
              200 * abs(a - f) / pmax(abs(a) + abs(f), 1e-8)))
}

bias <- function(actual, forecasted) {
  valid <- is.finite(actual) & is.finite(forecasted)
  if (!any(valid)) return(NA_real_)
  mean(forecasted[valid] - actual[valid])
}

safe_mean <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  mean(x)
}

safe_median <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  median(x)
}

safe_ratio <- function(numerator, denominator) {
  ifelse(is.finite(denominator) & denominator > 0,
         numerator / denominator, NA_real_)
}

read_result <- function(season, filename, method = NULL) {
  filename_full <- season_path(season, filename)
  if (!file.exists(filename_full)) stop("File not found: ", filename_full)
  message("Reading: ", filename_full)
  x <- data.table::fread(filename_full, showProgress = TRUE)
  x$Season <- season
  if (!is.null(method)) x$method <- method
  as_tibble(x)
}

save_csv <- function(data, filename, folder = "csv") {
  data.table::fwrite(data, file.path(OUT, folder, paste0(filename, ".csv")))
}

# Simple LaTeX tabular output, suitable for input into a manuscript.
latex_escape <- function(x) {
  x <- gsub("\\\\", "\\\\textbackslash{}", as.character(x), fixed = TRUE)
  x <- gsub("_", "\\\\_", x, fixed = TRUE)
  x <- gsub("%", "\\\\%", x, fixed = TRUE)
  x <- gsub("&", "\\\\&", x, fixed = TRUE)
  x
}

save_tex <- function(data, filename, caption = filename, max_rows = 60L) {
  if (nrow(data) == 0L) return(invisible(NULL))
  dd <- as.data.frame(utils::head(data, max_rows))
  for (j in seq_along(dd)) {
    if (is.numeric(dd[[j]])) {
      dd[[j]] <- ifelse(is.finite(dd[[j]]), sprintf("%.3f", dd[[j]]), "--")
    } else {
      dd[[j]] <- latex_escape(dd[[j]])
    }
  }
  header <- paste(latex_escape(names(dd)), collapse = " & ")
  rows <- apply(dd, 1, function(x) paste0(paste(x, collapse = " & "), " \\\\"))
  lines <- c("\\begin{table}[htbp]", "\\centering",
             paste0("\\caption{", latex_escape(caption), "}"),
             paste0("\\begin{tabular}{", paste(rep("l", ncol(dd)), collapse = ""), "}"),
             "\\hline", paste0(header, " \\\\"), "\\hline", rows,
             "\\hline", "\\end{tabular}", "\\end{table}")
  writeLines(lines, file.path(OUT, "tex", paste0(filename, ".tex")))
}

save_results <- function(data, filename, tex = TRUE) {
  if ("method" %in% names(data)) {
    data <- data %>% mutate(method = factor(method, levels = methods)) %>% arrange(method)
  }
  if (SAVE_SUMMARY_CSV) save_csv(data, filename)
  if (tex && SAVE_TEX_TABLES) save_tex(data, filename, gsub("_", " ", filename))
}

# Stage each already-loaded table separately; DuckDB streams the final single Parquet file.
staging_dir <- tempfile("parquet_staging_", tmpdir = tempdir())
dir.create(staging_dir)
combined_parts <- new.env(parent = emptyenv())
append_parquet <- function(data, filename, first_file = FALSE) {
  parts <- if (first_file || !exists(filename, envir = combined_parts, inherits = FALSE)) character() else combined_parts[[filename]]
  path <- file.path(staging_dir, paste0(filename, "_", length(parts) + 1L, ".parquet"))
  arrow::write_parquet(data, path, compression = "zstd")
  combined_parts[[filename]] <- c(parts, path)
}

# DuckDB scans Parquet directly without collecting all rows into R.
# A temporary output is used so an incomplete COPY cannot replace an existing result.
combine_parquet_files <- function(paths, filename, seasons_in = NULL, methods_in = NULL) {
  con <- DBI::dbConnect(duckdb::duckdb(), dbdir = ":memory:")
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)
  duckdb_memory <- Sys.getenv("DUCKDB_MEMORY_LIMIT", unset = "16GB")
  duckdb_threads <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "2")))
  if (is.na(duckdb_threads) || duckdb_threads < 1L) stop("Invalid DuckDB thread count")
  DBI::dbExecute(con, paste0("SET memory_limit = ", as.character(DBI::dbQuoteString(con, duckdb_memory))))
  DBI::dbExecute(con, paste0("SET threads = ", duckdb_threads))
  DBI::dbExecute(con, "SET preserve_insertion_order = false")
  q <- function(x) as.character(DBI::dbQuoteString(con, x))
  DBI::dbExecute(con, paste0("SET temp_directory = ", q(file.path(staging_dir, "duckdb_temp"))))
  if (is.null(seasons_in)) {
    query <- paste0("SELECT * FROM read_parquet([", paste(q(paths), collapse = ", "), "], union_by_name = true)")
  } else {
    stopifnot(length(paths) == length(seasons_in), length(paths) == length(methods_in))
    queries <- vapply(seq_along(paths), function(i) {
      cols <- names(arrow::open_dataset(paths[i], format = "parquet"))
      drop_cols <- intersect(c("method", "Season"), cols)
      projection <- if (length(drop_cols)) paste0("* EXCLUDE (", paste(drop_cols, collapse = ", "), ")") else "*"
      paste0("SELECT ", projection, ", ", q(seasons_in[i]), " AS Season, ", q(methods_in[i]), " AS method FROM read_parquet(", q(paths[i]), ")")
    }, character(1))
    query <- paste(queries, collapse = " UNION ALL BY NAME ")
  }
  target <- file.path(OUT, "combined", filename)
  temporary <- tempfile("combined_", tmpdir = dirname(target), fileext = ".parquet")
  on.exit(unlink(temporary), add = TRUE)
  DBI::dbExecute(con, paste0("COPY (", query, ") TO ", q(temporary), " (FORMAT PARQUET, COMPRESSION ZSTD, ROW_GROUP_SIZE 100000)"))
  input_rows <- DBI::dbGetQuery(con, paste0("SELECT count(*) AS n FROM (", query, ") AS source"))$n
  output_rows <- DBI::dbGetQuery(con, paste0("SELECT count(*) AS n FROM read_parquet(", q(temporary), ")"))$n
  if (!isTRUE(input_rows == output_rows)) stop("Row count mismatch: ", filename)
  message("Validated rows: ", input_rows)
  if (!file.rename(temporary, target)) stop("Cannot move combined file: ", target)
  message("Saved: ", target)
  invisible(target)
}

# Regional performance is the mean of location-specific metrics,
# following the aggregation used in results(1).R.
calculate_hourly_metrics <- function(data) {
  data %>%
    group_by(Season, method, loc_id, lat, lon, horizon) %>%
    summarise(
      n_forecasts = n(),
      n_valid_u = sum(is.finite(actual_u) & is.finite(pred_u)),
      n_valid_v = sum(is.finite(actual_v) & is.finite(pred_v)),
      RMSE_u = rmse(actual_u, pred_u), RMSE_v = rmse(actual_v, pred_v),
      MAE_u = mae(actual_u, pred_u), MAE_v = mae(actual_v, pred_v),
      sMAPE_u = smape(actual_u, pred_u), sMAPE_v = smape(actual_v, pred_v),
      Bias_u = bias(actual_u, pred_u), Bias_v = bias(actual_v, pred_v),
      .groups = "drop"
    )
}

# GM-relative scaled MAE uses matched location, window and horizon.
# This is not the conventional in-sample naive-forecast MASE.
calculate_gm_comparison <- function(data, gm_reference) {
  keys <- c("loc_id", "window_id", "horizon")
  if (anyDuplicated(data[keys]) || anyDuplicated(gm_reference[keys])) {
    stop("Duplicate location/window/horizon keys in GM comparison")
  }
  gm <- gm_reference %>%
    select(all_of(keys), gm_actual_u = actual_u, gm_pred_u = pred_u,
           gm_actual_v = actual_v, gm_pred_v = pred_v)
  matched <- data %>% inner_join(gm, by = keys)
  for (component in c("u", "v")) {
    a <- paste0("actual_", component)
    p <- paste0("pred_", component)
    ga <- paste0("gm_actual_", component)
    gp <- paste0("gm_pred_", component)
    valid <- is.finite(matched[[a]]) & is.finite(matched[[p]]) &
      is.finite(matched[[ga]]) & is.finite(matched[[gp]]) &
      abs(matched[[a]] - matched[[ga]]) < 1e-7
    matched[[paste0("valid_", component)]] <- valid
    matched[[paste0("error_", component)]] <- ifelse(valid,
      abs(matched[[a]] - matched[[p]]), NA_real_)
    matched[[paste0("gm_error_", component)]] <- ifelse(valid,
      abs(matched[[a]] - matched[[gp]]), NA_real_)
  }
  matched %>%
    group_by(Season, method, loc_id, lat, lon, horizon) %>%
    summarise(
      n_paired_u = sum(valid_u), n_paired_v = sum(valid_v),
      MAE_u = safe_mean(error_u), MAE_v = safe_mean(error_v),
      GM_MAE_u = safe_mean(gm_error_u), GM_MAE_v = safe_mean(gm_error_v),
      RMSE_u = sqrt(safe_mean(error_u^2)), RMSE_v = sqrt(safe_mean(error_v^2)),
      GM_RMSE_u = sqrt(safe_mean(gm_error_u^2)),
      GM_RMSE_v = sqrt(safe_mean(gm_error_v^2)),
      .groups = "drop"
    ) %>%
    mutate(
      MASE_u = safe_ratio(MAE_u, GM_MAE_u),
      MASE_v = safe_ratio(MAE_v, GM_MAE_v),
      RMSE_improvement_u = 100 * (1 - safe_ratio(RMSE_u, GM_RMSE_u)),
      RMSE_improvement_v = 100 * (1 - safe_ratio(RMSE_v, GM_RMSE_v))
    )
}

# Identify prediction interval columns.
find_interval_columns <- function(columns, component, level) {
  lower <- paste0("lower_", component, "_", level)
  upper <- paste0("upper_", component, "_", level)
  if (all(c(lower, upper) %in% columns)) {
    return(c(lower, upper))
  }
  character(0)
}

calculate_intervals <- function(data) {
  summaries <- list()
  for (component in c("u", "v")) {
    for (level in c(90, 95, 99)) {
      bounds <- find_interval_columns(names(data), component, level)
      if (length(bounds) != 2L) next
      actual <- paste0("actual_", component)
      dd <- data %>%
        filter(is.finite(.data[[actual]]), is.finite(.data[[bounds[1]]]),
               is.finite(.data[[bounds[2]]]),
               .data[[bounds[2]]] >= .data[[bounds[1]]]) %>%
        group_by(Season, method, horizon) %>%
        summarise(
          n_valid = n(),
          PICP = 100 * mean(.data[[actual]] >= .data[[bounds[1]]] &
                              .data[[actual]] <= .data[[bounds[2]]]),
          MICW = mean(.data[[bounds[2]]] - .data[[bounds[1]]]),
          .groups = "drop"
        ) %>% mutate(component = component, level = level)
      summaries[[length(summaries) + 1L]] <- dd
    }
  }
  bind_rows(summaries)
}

# ============================================================
# PLOTTING FUNCTIONS
# ============================================================

plot_metric_uv_by_horizon <- function(data, metric = "RMSE", title_text = NULL) {
  dd <- data %>%
    select(Season, method, horizon, all_of(c(paste0(metric, "_u"), paste0(metric, "_v")))) %>%
    pivot_longer(cols = all_of(c(paste0(metric, "_u"), paste0(metric, "_v"))),
                 names_to = "component", values_to = "value") %>%
    mutate(component = ifelse(grepl("_u$", component),
                              "Eastward (u)", "Northward (v)"),
           method = factor(method, levels = methods))
  ggplot(dd, aes(x = horizon, y = value, color = method, group = method)) +
    geom_line(linewidth = 0.8) + geom_point(size = 1.5) +
    facet_grid(component ~ Season, scales = "free_y") +
    scale_x_continuous(breaks = 1:H) +
    labs(x = "Forecast Horizon (hours)", y = metric, color = "Method",
         title = title_text) +
    theme_bw() + theme(legend.position = "bottom",
                       plot.title = element_text(hjust = 0.5, face = "bold"))
}

plot_spatial_heatmap <- function(data, variable, title_text, legend_text = NULL,
                                 limits = NULL) {
  if (is.null(legend_text)) legend_text <- variable
  world_map <- ggplot2::map_data("world")
  lon_range <- range(data$lon, na.rm = TRUE)
  lat_range <- range(data$lat, na.rm = TRUE)
  p <- ggplot() +
    geom_polygon(data = world_map, aes(long, lat, group = group),
                 fill = "grey90", color = "grey50", linewidth = 0.2) +
    geom_tile(data = data, aes(x = lon, y = lat, fill = .data[[variable]])) +
    geom_path(data = world_map, aes(long, lat, group = group),
              color = "grey30", linewidth = 0.2) +
    facet_grid(component ~ Season) +
    coord_fixed(xlim = lon_range + c(-0.5, 0.5),
                ylim = lat_range + c(-0.5, 0.5), expand = FALSE) +
    labs(x = "Longitude", y = "Latitude", fill = legend_text,
         title = title_text) + theme_minimal()
  if (is.null(limits)) p + scale_fill_viridis_c() else
    p + scale_fill_viridis_c(limits = limits)
}

plot_all_methods_heatmap_uv <- function(data, statistic = "RMSE", title_text = NULL) {
  dd <- data %>%
    select(Season, method, loc_id, lat, lon,
           all_of(c(paste0(statistic, "_u"), paste0(statistic, "_v")))) %>%
    pivot_longer(cols = all_of(c(paste0(statistic, "_u"), paste0(statistic, "_v"))),
                 names_to = "component", values_to = "value") %>%
    mutate(component = factor(ifelse(grepl("_u$", component), "u", "v"), levels = c("u", "v")), Season = factor(Season, levels = seasons),
           method = factor(method, levels = methods))
  world_map <- ggplot2::map_data("world")
  ggplot() +
    geom_polygon(data = world_map, aes(long, lat, group = group),
                 fill = "grey90", color = "grey50", linewidth = 0.2) +
    geom_tile(data = dd, aes(lon, lat, fill = value)) +
    geom_path(data = world_map, aes(long, lat, group = group),
              color = "grey30", linewidth = 0.2) +
    facet_grid(Season + component ~ method, drop = FALSE, labeller = labeller(method = as_labeller(method_labels))) +
    scale_fill_viridis_c(name = statistic,
                         limits = quantile(dd$value, 
                                           probs = c(0.05, 0.95), na.rm = TRUE),
                         oob = scales::squish) +
    coord_fixed(xlim = range(dd$lon, na.rm = TRUE) + c(-0.5, 0.5),
                ylim = range(dd$lat, na.rm = TRUE) + c(-0.5, 0.5), expand = FALSE) +
    labs(x = "Longitude", y = "Latitude", title = title_text) +
    theme_minimal() + theme(legend.position = "bottom")
}


# Plot output switch (all existing plot calls use this wrapper).
ggsave <- function(filename, plot, width = 14, height = 9, ...) {
  if (!SAVE_PLOTS) return(invisible(NULL))
  plot <- plot + theme(text = element_text(size = 18), plot.title = element_blank(), plot.subtitle = element_blank(), axis.title = element_text(size = 22), axis.text = element_text(size = 18), strip.text = element_text(size = 20, face = "bold"), legend.title = element_text(size = 20), legend.text = element_text(size = 18), legend.position = "bottom", legend.box.spacing = grid::unit(0.5, "cm"), panel.spacing = grid::unit(0.8, "lines"))
  for (aesthetic in c("fill", "colour")) {
    sc <- plot$scales$get_scales(aesthetic)
    if (!is.null(sc) && !sc$is_discrete()) {
      g <- guide_colourbar(barwidth = grid::unit(0.65 * width, "in"), barheight = grid::unit(0.25, "in"), title.position = "top", title.hjust = 0.5)
      if (aesthetic == "fill") plot <- plot + guides(fill = g) else plot <- plot + guides(colour = g)
    }
  }
  if (!is.null(plot$mapping$colour) && identical(rlang::as_label(plot$mapping$colour), "method")) {
    plot <- plot + scale_color_discrete(labels = function(x) unname(method_labels[x]), guide = guide_legend(nrow = 2, byrow = TRUE))
  }
  ggplot2::ggsave(filename = filename, plot = plot, width = width, height = height, ...)
}
run_module <- function(name, enabled, code) {
  start <- Sys.time()
  status <- "SKIPPED"
  on.exit({
    entry <- data.frame(module = name, status = status, seconds = as.numeric(difftime(Sys.time(), start, units = "secs")))
    data.table::fwrite(entry, file.path(OUT, "audit", paste0("module_status_", run_id, ".csv")), append = file.exists(file.path(OUT, "audit", paste0("module_status_", run_id, ".csv"))))
    message(name, ": ", status)
    gc(verbose = FALSE)
  }, add = TRUE)
  if (!enabled) return(invisible(NULL))
  status <- "FAILED"
  message("Starting: ", name)
  eval(substitute(code), envir = parent.frame())
  status <- "COMPLETED"
  invisible(NULL)
}

if (Sys.getenv("PLOT_ONLY", "TRUE") == "TRUE") {
  read_summary <- function(n) data.table::fread(file.path(OUT, "csv", paste0(n, ".csv"))) %>% as_tibble()
  variance_summary <- read_summary("tidal_variance_by_location")
  hourly_result_df <- read_summary("hourly_results_by_location_horizon")
  gm_comparison_df <- read_summary("gm_paired_results_by_location_horizon")
  hourly_regional_result_df <- read_summary("hourly_regional_results_12hours")
  gm_hourly_summary <- read_summary("gm_relative_by_horizon")
  rolling_summary <- read_summary("rolling_summary_metrics")
  gm_location_summary <- read_summary("gm_relative_metrics_by_location")
  interval_df <- read_summary("prediction_interval_by_horizon")
  tidal_performance_summary <- read_summary("tidal_group_performance_by_horizon")
  tidal_gm_summary <- read_summary("tidal_group_gm_improvement_by_horizon")
  res_diag_summary <- read_summary("residual_diagnostics_by_location")
  res_cor_selected <- read_summary("residual_correlation_selected_windows")
  lag_maximum_by_location <- read_summary("max_lags_maximum_by_location")
  selected_windows <- c(1L, 100L, 200L, 300L, 400L, 492L)
world_map <- ggplot2::map_data("world")

p_tidal <- variance_summary %>%
  pivot_longer(c(var_ratio_u, var_ratio_v),
               names_to = "component",
               values_to = "variance_ratio") %>%
  mutate(component = ifelse(component == "var_ratio_u", "u", "v")) %>%
  ggplot() +
  geom_polygon(data = world_map,
               aes(long, lat, group = group),
               fill = "grey90", color = "grey50",
               linewidth = 0.2) +
  geom_tile(aes(lon, lat, fill = variance_ratio)) +
  geom_path(data = world_map,
            aes(long, lat, group = group),
            color = "grey30", linewidth = 0.2) +
  facet_grid(component ~ Season) +
  scale_fill_viridis_c(name = "Variance ratio") +
  coord_fixed(
    xlim = range(variance_summary$lon, na.rm = TRUE) + c(-0.5, 0.5),
    ylim = range(variance_summary$lat, na.rm = TRUE) + c(-0.5, 0.5),
    expand = FALSE
  ) +
  labs(x = "Longitude", y = "Latitude",
       title = "Tidal Variance Ratio") +
  theme_minimal()
ggsave(file.path(OUT, "png", "heatmap_tidal_variance_ratio.png"),
       p_tidal, width = 10, height = 7, dpi = 300)

selected_horizons <- seq_len(H)
world_map <- ggplot2::map_data("world")
# Generate heatmaps for each metric and selected horizon
for (metric in c("RMSE", "MAE", "sMAPE", "MASE")) {
  # Convert u and v metrics into long format
  spatial_source <- if (metric == "MASE") gm_comparison_df else hourly_result_df
  spatial_data <- spatial_source %>%
    filter(horizon %in% selected_horizons) %>%
    select(Season, method, loc_id, lat, lon, horizon,
           all_of(c(paste0(metric, "_u"), paste0(metric, "_v")))) %>%
    pivot_longer(
      cols = all_of(c(paste0(metric, "_u"), paste0(metric, "_v"))), 
      names_to = "component", values_to = "value") %>%
    mutate(component = factor(ifelse(grepl("_u$", component), "u", "v"), levels = c("u", "v")), Season = factor(Season, levels = seasons),
           method = factor(method, levels = methods)) %>%
    filter(is.finite(value))
  
  # Use common color limits across all horizons,
  # methods and seasons for a given metric.
  if (metric == "Bias") {
    max_abs <- max(abs(spatial_data$value), na.rm = TRUE)
    color_limits <- c(-max_abs, max_abs)
  } else {
    color_limits <- quantile(spatial_data$value, probs = c(0.05, 0.95), na.rm = TRUE)
  }
  for (hh in selected_horizons) {
    dd <- spatial_data %>%
      filter(horizon == hh)
    p <- ggplot() +
      geom_polygon(data = world_map, aes(x = long, y = lat, group = group),
        fill = "grey90", color = "grey60", linewidth = 0.15) +
      geom_tile(data = dd, aes(x = lon, y = lat, fill = value)) +
      geom_path(data = world_map,
        aes(x = long, y = lat, group = group), color = "grey30", linewidth = 0.2) +
      facet_grid(Season + component ~ method, drop = FALSE, labeller = labeller(method = as_labeller(method_labels))) +
      coord_fixed(
        xlim = range(dd$lon, na.rm = TRUE) + c(-0.5, 0.5),
        ylim = range(dd$lat, na.rm = TRUE) + c(-0.5, 0.5),
        expand = FALSE) +
      labs(x = "Longitude", y = "Latitude",
        title = paste0("Spatial Distribution of ", metric, " at h = ", hh, " Hours"), fill = metric) +
      theme_minimal() +
      theme(legend.position = "bottom",
            plot.title = element_text(hjust = 0.5, face = "bold"))
    if (metric == "Bias") {
      p <- p +
        scale_fill_gradient2(low = "blue", mid = "white", high = "red",
                             midpoint = 0, limits = color_limits, oob = scales::squish)
    } else {
      p <- p + scale_fill_viridis_c(limits = color_limits, oob = scales::squish)
    }
    ggsave(filename = file.path(OUT, "png",
        paste0("spatial_", tolower(metric), "_h", hh, ".png")),
        plot = p, width = 24, height = 14, dpi = 300)
  }
}

for (metric in c("RMSE", "MAE", "Bias", "sMAPE")) {
  p <- plot_metric_uv_by_horizon(hourly_regional_result_df, metric,
                                 paste(metric, "by Forecast Horizon"))
  ggsave(file.path(OUT, "png", paste0(tolower(metric), "_vs_horizon.png")),
         p, width = 14, height = 9, dpi = 300)
}
for (metric in c("MASE", "RMSE_improvement")) {
  p <- plot_metric_uv_by_horizon(gm_hourly_summary, metric,
                                 paste(metric, "relative to GM"))
  ggsave(file.path(OUT, "png", paste0(tolower(metric), "_vs_horizon.png")),
         p, width = 14, height = 9, dpi = 300)
}

# ============================================================
# SAVE FIGURES: SPATIAL PERFORMANCE AND GM IMPROVEMENT
# ============================================================

for (metric in c("RMSE", "MAE", "sMAPE", "log_RMSE", "log_MAE")) {
  p <- plot_all_methods_heatmap_uv(rolling_summary, metric,
                                   paste("Spatial Distribution of", metric))
  ggsave(file.path(OUT, "png", paste0("heatmap_", tolower(metric), "_all_methods.png")),
         p, width = 24, height = 14, dpi = 300)
}

  dd <- gm_location_summary %>% filter(method %in% methods[-1]) %>%
    select(Season, method, loc_id, lat, lon, RMSE_improvement_u, RMSE_improvement_v) %>%
    pivot_longer(c(RMSE_improvement_u, RMSE_improvement_v),
                 names_to = "component", values_to = "improvement") %>%
    mutate(component = factor(ifelse(grepl("_u$", component), "u", "v"), levels = c("u", "v")), Season = factor(Season, levels = seasons), method = factor(method, levels = methods[-1]))
  world_map <- ggplot2::map_data("world")
  p <- ggplot() +
    geom_polygon(data = world_map, aes(long, lat, group = group),
                 fill = "grey90", color = "grey50", linewidth = 0.2) +
    geom_tile(data = dd, aes(lon, lat, fill = improvement)) +
    geom_path(data = world_map, aes(long, lat, group = group),
              color = "grey30", linewidth = 0.2) +
    facet_grid(Season + component ~ method, drop = FALSE, labeller = labeller(method = as_labeller(method_labels))) +
    scale_fill_gradientn(
      colours = c("firebrick3", "#D1D5DB", "steelblue4"),
      values = scales::rescale(c(-5, 0, 70), from = c(-5, 70)),
      limits = c(-5, 70), breaks = c(-5, 0, 10, 20, 30, 40, 50, 60, 70),
      labels = c("\u2264-5", "0", "10", "20", "30", "40", "50", "60", "\u226570"), oob = scales::squish, name = "RMSE reduction (%)") +
    coord_fixed(xlim = range(dd$lon) + c(-0.5, 0.5),
                ylim = range(dd$lat) + c(-0.5, 0.5), expand = FALSE) +
    labs(x = "Longitude", y = "Latitude",
         title = NULL) +
    theme_minimal()
  ggsave(file.path(OUT, "png", "heatmap_gm_improvement_all_methods.png"), p, width = 24, height = 14, dpi = 300)

interval_df <- interval_df %>% mutate(method = factor(method, levels = methods))

if (nrow(interval_df) > 0) {
  for (metric in c("PICP", "MICW")) {
    p <- ggplot(interval_df,
                aes(horizon, .data[[metric]],
                    color = method, group = method)) +
      geom_line() +
      geom_point(size = 1.2) +
      facet_grid(component + level ~ Season) +
      scale_x_continuous(breaks = 1:H) +
      labs(x = "Forecast Horizon (hours)",
           y = metric, color = "Method") +
      theme_bw() +
      theme(legend.position = "bottom")
    if (metric == "PICP") {
      reference_df <- data.frame(
        level = c(90, 95, 99),
        nominal_coverage = c(90, 95, 99)
      )
      p <- p +
        geom_hline(
          data = reference_df,
          aes(yintercept = nominal_coverage),
          inherit.aes = FALSE,
          linetype = "dashed",
          color = "black",
          linewidth = 0.4
        )
    }
    ggsave(file.path(OUT, "png",
                     paste0("prediction_interval_", tolower(metric), ".png")),
      p, width = 14, height = 12, dpi = 300
    )
  }
}

# Plot RMSE and MAE across all 12 horizons
for (metric_name in c("RMSE", "MAE")) {
  dd <- tidal_performance_summary %>%
    filter(Metric == metric_name) %>%
    mutate(
      method = factor(method, levels = methods),
      tidal_group = factor(
        tidal_group, levels = c("Low", "High")
      )
    )
  p <- ggplot(dd, aes(horizon, mean_value, color = method, group = method)) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 1.2) +
    facet_grid(Season + component ~ tidal_group, scales = "free_y") +
    scale_x_continuous(breaks = c(1, 3, 6, 9, 12)) +
    labs(x = "Forecast Horizon (hours)", y = metric_name, color = "Method",
      title = paste(metric_name, "by Tidal Variance Ratio Group")
    ) +
    theme_bw() +
    theme(legend.position = "bottom")
  ggsave(file.path(OUT, "png", paste0("tidal_group_", tolower(metric_name), ".png")),
    p, width = 15, height = 12, dpi = 300)
}

# Plot GM-relative RMSE improvement
p_gm <- tidal_gm_summary %>%
  mutate(
    method = factor(method, levels = methods[-1]),
    tidal_group = factor(
      tidal_group, levels = c("Low", "High")
    )
  ) %>%
  ggplot(
    aes(
      horizon, mean_improvement,
      color = method, group = method
    )
  ) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.2) +
  facet_grid(
    Season + component ~ tidal_group,
    scales = "free_y"
  ) +
  scale_x_continuous(breaks = c(1, 3, 6, 9, 12)) +
  labs(
    x = "Forecast Horizon (hours)",
    y = "RMSE Reduction vs GM (%)",
    color = "Method",
    title = "RMSE Improvement vs GM by Tidal Variance Group"
  ) +
  theme_bw() +
  theme(legend.position = "bottom")

ggsave(file.path(OUT, "png", "tidal_group_gm_rmse_improvement.png"), p_gm, 
       width = 15, height = 12, dpi = 300)

world <- map_data("world")
if (exists("res_diag_summary")) {
  for (test in c("LB","ML","ARCH")) {
    dd <- res_diag_summary %>%
      select(Season,method,lat,lon,
             all_of(c(paste0(test,"_u_reject_pct"),paste0(test,"_v_reject_pct")))) %>%
      pivot_longer(starts_with(test),names_to="component",values_to="reject_pct") %>%
      mutate(component=ifelse(grepl("_u_",component),"u","v"), method = factor(method, levels = arx_methods), Season = factor(Season, levels = seasons))
    p <- ggplot()+
      geom_polygon(data=world,aes(long,lat,group=group),fill="grey90",color="grey60",linewidth=0.15)+
      geom_tile(data=dd,aes(lon,lat,fill=reject_pct))+
      facet_grid(Season+component~method, drop = FALSE, labeller = labeller(method = as_labeller(method_labels)))+
      scale_fill_viridis_c(limits=c(0,100),name="Rejection (%)")+
      coord_fixed(xlim=c(-77,-69),ylim=c(36,43),expand=FALSE)+
      labs(x="Longitude",y="Latitude",title=paste(test,"Residual Test Rejection Rate"))+
      theme_minimal()
    ggsave(file.path(OUT,"png",paste0("heatmap_",tolower(test),"_rejection.png")),
           p,width=20,height=13,dpi=300)
  }
}
if (SAVE_PLOTS) {
  world <- map_data("world")
  xlim <- range(res_diag_summary$lon, na.rm = TRUE) + c(-0.5, 0.5)
  ylim <- range(res_diag_summary$lat, na.rm = TRUE) + c(-0.5, 0.5)
  for (w in selected_windows) {
    dd <- res_cor_selected %>% filter(window_id == w) %>% mutate(Season = factor(Season, levels = seasons), method = factor(method, levels = arx_methods))
    # Invisible facet scaffold retains panels even if a season has no records at this window.
    panels <- expand.grid(Season = factor(seasons, levels = seasons), method = factor(arx_methods, levels = arx_methods))
    p <- ggplot() + geom_blank(data = panels, aes(x = mean(xlim), y = mean(ylim))) + geom_polygon(data = world, aes(long, lat, group = group), fill = "grey90", color = "grey60", linewidth = 0.15) + geom_tile(data = dd, aes(lon, lat, fill = res_cor_uv)) + geom_path(data = world, aes(long, lat, group = group), color = "grey30", linewidth = 0.2) + facet_grid(Season ~ method, drop = FALSE, labeller = labeller(method = as_labeller(method_labels))) + scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0, limits = c(-1, 1), breaks = seq(-1, 1, 0.5), na.value = "grey70", name = "Residual correlation") + coord_fixed(xlim = xlim, ylim = ylim, expand = FALSE) + labs(x = "Longitude", y = "Latitude", title = paste("Residual u-v correlation: window", w)) + theme_minimal() + theme(legend.position = "bottom")
    ggsave(file.path(OUT, "png", paste0("heatmap_residual_correlation_w", w, ".png")), p, width = 20, height = 9, dpi = 300)
  }
}
if (SAVE_PLOTS) {
  world <- map_data("world")
  for (stat in c("max_own_lag", "max_neigh_lag", "max_overall_lag")) {
    dd <- lag_maximum_by_location %>% select(Season, method, loc_id, lat, lon, all_of(c(stat, paste0(stat, "_u"), paste0(stat, "_v")))) %>% pivot_longer(cols = all_of(c(stat, paste0(stat, "_u"), paste0(stat, "_v"))), names_to = "component", values_to = "lag") %>% mutate(component = factor(ifelse(component == stat, "Joint", ifelse(grepl("_u$", component), "u", "v")), levels = c("u", "v", "Joint")), Season = factor(Season, levels = seasons), method = factor(method, levels = arx_methods))
    p <- ggplot() + geom_polygon(data = world, aes(long, lat, group = group), fill = "grey90", color = "grey60", linewidth = 0.15) + geom_tile(data = dd, aes(lon, lat, fill = lag)) + geom_path(data = world, aes(long, lat, group = group), color = "grey30", linewidth = 0.2) + facet_grid(Season + component ~ method, drop = FALSE, labeller = labeller(method = as_labeller(method_labels))) + scale_fill_viridis_c(limits = c(1, 48), na.value = "grey70", name = "Maximum lag (hours)") + coord_fixed(xlim = range(dd$lon, na.rm = TRUE) + c(-0.5, 0.5), ylim = range(dd$lat, na.rm = TRUE) + c(-0.5, 0.5), expand = FALSE) + labs(x = "Longitude", y = "Latitude", title = paste("Maximum over rolling windows:", gsub("_", " ", stat)), subtitle = "Grey = no selected lag or not applicable") + theme_minimal() + theme(legend.position = "bottom")
    ggsave(file.path(OUT, "png", paste0("heatmap_", stat, ".png")), p, width = 20, height = 18, dpi = 300)
  }
}
  unlink(staging_dir, recursive = TRUE)
  message("Plot-only results complete")
  quit(save = "no", status = 0)
}

run_id <- paste0(format(Sys.time(), "%Y%m%d_%H%M%S"), "_", Sys.getpid())
cat("R temporary directory:", tempdir(), "\n")
system2("df", c("-h", tempdir(), Sys.getenv("HOME")))
required_files <- character()
if (ANALYZE_LOCATIONS || SAVE_COMBINED_LOCATIONS) required_files <- c(required_files, "all_locations.csv")
if (ANALYZE_HOURLY_FORECASTS || SAVE_COMBINED_FORECASTS) required_files <- c(required_files, forecast_files)
if (ANALYZE_RESIDUALS || SAVE_COMBINED_RESIDUALS) required_files <- c(required_files, diagnostic_files)
if (ANALYZE_TIDAL_VARIANCE || SAVE_COMBINED_TIDAL_VARIANCE) required_files <- c(required_files, "tidal_variance_ratio_all_windows.csv")
if (ANALYZE_MAX_LAGS || SAVE_COMBINED_MAX_LAGS) required_files <- c(required_files, max_lag_files)
if (ANALYZE_COEFFICIENTS || SAVE_COMBINED_COEFFICIENTS) required_files <- c(required_files, coefficient_files)
if (!length(required_files)) message("All dataset modules disabled.")
input_manifest <- expand.grid(Season = seasons, filename = required_files,
                              stringsAsFactors = FALSE) %>%
  mutate(path = season_path(Season, filename),
         exists = file.exists(path),
         size_GB = file.info(path)$size / 1e9)
save_csv(input_manifest, paste0("input_manifest_", run_id), "audit")
if (any(!input_manifest$exists | is.na(input_manifest$size_GB) | input_manifest$size_GB <= 0)) {
  stop("Some input files are missing. See run-specific audit input manifest")
}

run_module("locations", ANALYZE_LOCATIONS || SAVE_COMBINED_LOCATIONS, {
all_locations_list <- list()
for (season in seasons) {
  all_loc <- read_result(season, "all_locations.csv")
  all_locations_list[[season]] <- all_loc
if (SAVE_COMBINED_LOCATIONS) {
  append_parquet(all_loc, "all_locations_both_seasons.parquet", season == "Winter")

}
}
if (ANALYZE_LOCATIONS) {
all_loc <- bind_rows(all_locations_list)
save_results(all_loc, "all_locations", tex = FALSE)

}
rm(all_locations_list)
  for (filename in ls(combined_parts)) {
    combine_parquet_files(combined_parts[[filename]], filename)
    unlink(combined_parts[[filename]])
    rm(list = filename, envir = combined_parts)
  }

})

run_module("tidal_variance", ANALYZE_TIDAL_VARIANCE || SAVE_COMBINED_TIDAL_VARIANCE, {
variance_list <- list()
for (season in seasons) {
  variance_df <- read_result(season, "tidal_variance_ratio_all_windows.csv")
if (SAVE_COMBINED_TIDAL_VARIANCE) {
  append_parquet(variance_df, "tidal_variance_ratio_both_seasons.parquet", season == "Winter")

}
if (ANALYZE_TIDAL_VARIANCE) {
  variance_list[[season]] <- variance_df %>%
    group_by(Season, loc_id, lat, lon) %>%
    summarise(n_windows = n(),
              var_ratio_u = safe_mean(var_ratio_u),
              var_ratio_v = safe_mean(var_ratio_v), .groups = "drop")

}
  rm(variance_df)
}
if (ANALYZE_TIDAL_VARIANCE) {
variance_summary <- bind_rows(variance_list)
save_results(variance_summary, "tidal_variance_by_location", tex = FALSE)
tidal_groups <- variance_summary %>%
  pivot_longer(
    cols = c(var_ratio_u, var_ratio_v),
    names_to = "component",
    values_to = "variance_ratio"
  ) %>%
  mutate(component = sub("var_ratio_", "", component)) %>%
  group_by(Season, component) %>%
  mutate(
    q25 = quantile(variance_ratio, 0.25, na.rm = TRUE),
    q75 = quantile(variance_ratio, 0.75, na.rm = TRUE),
    tidal_group = case_when(
      !is.finite(variance_ratio) ~ NA_character_,
      variance_ratio <= q25 ~ "Low",
      variance_ratio >= q75 ~ "High",
      TRUE ~ "Middle"
    )
  ) %>%
  ungroup()
save_results(tidal_groups, "tidal_variance_location_groups", tex = FALSE)

# Record group sizes and thresholds
tidal_group_counts <- tidal_groups %>%
  group_by(Season, component, tidal_group) %>%
  summarise(
    n_locations = n(),
    q25 = first(q25),
    q75 = first(q75),
    .groups = "drop"
  )
save_results(tidal_group_counts, "tidal_variance_group_counts")
world_map <- ggplot2::map_data("world")

p_tidal <- variance_summary %>%
  pivot_longer(c(var_ratio_u, var_ratio_v),
               names_to = "component",
               values_to = "variance_ratio") %>%
  mutate(component = ifelse(component == "var_ratio_u", "u", "v")) %>%
  ggplot() +
  geom_polygon(data = world_map,
               aes(long, lat, group = group),
               fill = "grey90", color = "grey50",
               linewidth = 0.2) +
  geom_tile(aes(lon, lat, fill = variance_ratio)) +
  geom_path(data = world_map,
            aes(long, lat, group = group),
            color = "grey30", linewidth = 0.2) +
  facet_grid(component ~ Season) +
  scale_fill_viridis_c(name = "Variance ratio") +
  coord_fixed(
    xlim = range(variance_summary$lon, na.rm = TRUE) + c(-0.5, 0.5),
    ylim = range(variance_summary$lat, na.rm = TRUE) + c(-0.5, 0.5),
    expand = FALSE
  ) +
  labs(x = "Longitude", y = "Latitude",
       title = "Tidal Variance Ratio") +
  theme_minimal()
ggsave(file.path(OUT, "png", "heatmap_tidal_variance_ratio.png"),
       p_tidal, width = 10, height = 7, dpi = 300)

}
rm(variance_list)
  for (filename in ls(combined_parts)) {
    combine_parquet_files(combined_parts[[filename]], filename)
    unlink(combined_parts[[filename]])
    rm(list = filename, envir = combined_parts)
  }

})

run_module("hourly_forecasts", ANALYZE_HOURLY_FORECASTS || SAVE_COMBINED_FORECASTS, {
hourly_metrics_list <- list()
gm_comparison_list <- list()
interval_list <- list()
error_tail_list <- list()
largest_errors_list <- list()
for (season in seasons) {
  # Keep the GM forecasts for exact paired comparison with each ARX method.
  hourly_gm <- read_result(season, forecast_files[1], methods[1])
  keys <- c("loc_id", "window_id", "horizon")
  if (anyDuplicated(hourly_gm[keys])) stop("Duplicate GM forecast keys")

  for (i in seq_along(methods)) {
    method <- methods[i]
    hourly_df <- if (i == 1L) hourly_gm else
      read_result(season, forecast_files[i], method)
    needed <- c(keys, "lat", "lon", "actual_u", "pred_u", "actual_v", "pred_v")
    if (!all(needed %in% names(hourly_df))) {
      stop("Missing forecast columns in ", method, ": ",
           paste(setdiff(needed, names(hourly_df)), collapse = ", "))
    }
    if (anyDuplicated(hourly_df[keys])) stop("Duplicate forecast keys: ", method)

    if (SAVE_COMBINED_FORECASTS) {
      append_parquet(hourly_df, "hourly_forecasts_both_seasons.parquet",
                 season == "Winter" && i == 1L)
    }

if (ANALYZE_HOURLY_FORECASTS) {
    hourly_metrics_list[[paste(season, method)]] <- calculate_hourly_metrics(hourly_df)
    gm_comparison_list[[paste(season, method)]] <-
      calculate_gm_comparison(hourly_df, hourly_gm)
    interval_list[[paste(season, method)]] <- calculate_intervals(hourly_df)

    # Error-tail audit to investigate extreme GM RMSE values.
    for (component in c("u", "v")) {
      actual <- paste0("actual_", component)
      predicted <- paste0("pred_", component)
      errors <- hourly_df %>%
        filter(is.finite(.data[[actual]]), is.finite(.data[[predicted]])) %>%
        transmute(Season, method, loc_id, lat, lon, window_id, horizon,
                  component = component, actual = .data[[actual]],
                  predicted = .data[[predicted]],
                  abs_error = abs(.data[[actual]] - .data[[predicted]]))
      error_tail_list[[paste(season, method, component)]] <- errors %>%
        group_by(Season, method, component, horizon) %>%
        summarise(n_valid = n(), MAE = mean(abs_error),
                  RMSE = sqrt(mean(abs_error^2)),
                  max_abs_error = max(abs_error),
                  p99_abs_error = as.numeric(quantile(abs_error, 0.99)),
                  p999_abs_error = as.numeric(quantile(abs_error, 0.999)),
                  n_errors_gt_1 = sum(abs_error > 1),
                  n_errors_gt_2 = sum(abs_error > 2), .groups = "drop")
      largest_errors_list[[paste(season, method, component)]] <- errors %>%
        slice_max(abs_error, n = 50, with_ties = FALSE)
      rm(errors)
    }

}
    if (i != 1L) rm(hourly_df)
    gc(verbose = FALSE)
  }
  rm(hourly_gm)
  gc(verbose = FALSE)
}
if (ANALYZE_HOURLY_FORECASTS) {
hourly_result_df <- bind_rows(hourly_metrics_list)
gm_comparison_df <- bind_rows(gm_comparison_list)
interval_df <- bind_rows(interval_list)
save_results(hourly_result_df, "hourly_results_by_location_horizon", tex = FALSE)
save_results(gm_comparison_df, "gm_paired_results_by_location_horizon", tex = FALSE)
save_results(filter(gm_comparison_df, method == "Gauss-Markov"), "gm_with_imputation_paired_results", tex = FALSE)
save_results(bind_rows(error_tail_list), "error_tail_diagnostics")
save_results(bind_rows(largest_errors_list), "largest_forecast_errors", tex = FALSE)
if (nrow(interval_df) > 0) save_results(interval_df, "prediction_interval_by_horizon")
hourly_regional_result_df <- hourly_result_df %>%
  group_by(Season, method, horizon) %>%
  summarise(n_locations = n_distinct(loc_id),
            RMSE_u = safe_mean(RMSE_u), RMSE_v = safe_mean(RMSE_v),
            MAE_u = safe_mean(MAE_u), MAE_v = safe_mean(MAE_v),
            sMAPE_u = safe_mean(sMAPE_u), sMAPE_v = safe_mean(sMAPE_v),
            Bias_u = safe_mean(Bias_u), Bias_v = safe_mean(Bias_v),
            .groups = "drop") %>%
  arrange(Season, method, horizon)
save_results(hourly_regional_result_df, "hourly_regional_results_12hours")

hourly_n <- hourly_result_df %>%
  group_by(Season, method, horizon) %>%
  summarise(n_locations = n_distinct(loc_id),
            n_forecasts = sum(n_forecasts),
            n_valid_u = sum(n_valid_u), n_valid_v = sum(n_valid_v),
            .groups = "drop")
save_results(hourly_n, "hourly_sample_size")

# ============================================================
# SPATIAL HEATMAPS AT SELECTED FORECAST HORIZONS
# h = 1, 2, 3, 6, 9, 12
# ============================================================

selected_horizons <- seq_len(H)
world_map <- ggplot2::map_data("world")
# Generate heatmaps for each metric and selected horizon
for (metric in c("RMSE", "MAE", "sMAPE", "MASE")) {
  # Convert u and v metrics into long format
  spatial_source <- if (metric == "MASE") gm_comparison_df else hourly_result_df
  spatial_data <- spatial_source %>%
    filter(horizon %in% selected_horizons) %>%
    select(Season, method, loc_id, lat, lon, horizon,
           all_of(c(paste0(metric, "_u"), paste0(metric, "_v")))) %>%
    pivot_longer(
      cols = all_of(c(paste0(metric, "_u"), paste0(metric, "_v"))), 
      names_to = "component", values_to = "value") %>%
    mutate(component = factor(ifelse(grepl("_u$", component), "u", "v"), levels = c("u", "v")), Season = factor(Season, levels = seasons),
           method = factor(method, levels = methods)) %>%
    filter(is.finite(value))
  
  # Use common color limits across all horizons,
  # methods and seasons for a given metric.
  if (metric == "Bias") {
    max_abs <- max(abs(spatial_data$value), na.rm = TRUE)
    color_limits <- c(-max_abs, max_abs)
  } else {
    color_limits <- quantile(spatial_data$value, probs = c(0.05, 0.95), na.rm = TRUE)
  }
  for (hh in selected_horizons) {
    dd <- spatial_data %>%
      filter(horizon == hh)
    p <- ggplot() +
      geom_polygon(data = world_map, aes(x = long, y = lat, group = group),
        fill = "grey90", color = "grey60", linewidth = 0.15) +
      geom_tile(data = dd, aes(x = lon, y = lat, fill = value)) +
      geom_path(data = world_map,
        aes(x = long, y = lat, group = group), color = "grey30", linewidth = 0.2) +
      facet_grid(Season + component ~ method, drop = FALSE, labeller = labeller(method = as_labeller(method_labels))) +
      coord_fixed(
        xlim = range(dd$lon, na.rm = TRUE) + c(-0.5, 0.5),
        ylim = range(dd$lat, na.rm = TRUE) + c(-0.5, 0.5),
        expand = FALSE) +
      labs(x = "Longitude", y = "Latitude",
        title = paste0("Spatial Distribution of ", metric, " at h = ", hh, " Hours"), fill = metric) +
      theme_minimal() +
      theme(legend.position = "bottom",
            plot.title = element_text(hjust = 0.5, face = "bold"))
    if (metric == "Bias") {
      p <- p +
        scale_fill_gradient2(low = "blue", mid = "white", high = "red",
                             midpoint = 0, limits = color_limits, oob = scales::squish)
    } else {
      p <- p + scale_fill_viridis_c(limits = color_limits, oob = scales::squish)
    }
    ggsave(filename = file.path(OUT, "png",
        paste0("spatial_", tolower(metric), "_h", hh, ".png")),
        plot = p, width = 24, height = 14, dpi = 300)
  }
}

# ============================================================
# OVERALL FORECAST METRICS BY LOCATION AND METHOD
# ============================================================

rolling_summary <- hourly_result_df %>%
  group_by(Season, method, loc_id, lat, lon) %>%
  summarise(n_horizons = n_distinct(horizon),
            RMSE_u = safe_mean(RMSE_u), RMSE_v = safe_mean(RMSE_v),
            MAE_u = safe_mean(MAE_u), MAE_v = safe_mean(MAE_v),
            sMAPE_u = safe_mean(sMAPE_u), sMAPE_v = safe_mean(sMAPE_v),
            Bias_u = safe_mean(Bias_u), Bias_v = safe_mean(Bias_v),
            .groups = "drop") %>%
  mutate(log_RMSE_u = ifelse(RMSE_u > 0, log(RMSE_u), NA_real_),
         log_RMSE_v = ifelse(RMSE_v > 0, log(RMSE_v), NA_real_),
         log_MAE_u = ifelse(MAE_u > 0, log(MAE_u), NA_real_),
         log_MAE_v = ifelse(MAE_v > 0, log(MAE_v), NA_real_))
save_results(rolling_summary, "rolling_summary_metrics", tex = FALSE)

overall_rolling_summary <- rolling_summary %>%
  group_by(Season, method) %>%
  summarise(n_locations = n_distinct(loc_id),
            RMSE_u = safe_mean(RMSE_u), RMSE_v = safe_mean(RMSE_v),
            MAE_u = safe_mean(MAE_u), MAE_v = safe_mean(MAE_v),
            sMAPE_u = safe_mean(sMAPE_u), sMAPE_v = safe_mean(sMAPE_v),
            Bias_u = safe_mean(Bias_u), Bias_v = safe_mean(Bias_v),
            .groups = "drop")
save_results(overall_rolling_summary, "overall_rolling_method_summary")

# ============================================================
# GM-RELATIVE MASE AND SPATIAL IMPROVEMENT
# ============================================================

# Mean location-specific horizon RMSE is compared with the corresponding GM
# RMSE from the same matched forecast-observation pairs.
gm_location_summary <- gm_comparison_df %>%
  group_by(Season, method, loc_id, lat, lon) %>%
  summarise(MAE_u = safe_mean(MAE_u), MAE_v = safe_mean(MAE_v),
            GM_MAE_u = safe_mean(GM_MAE_u), GM_MAE_v = safe_mean(GM_MAE_v),
            RMSE_u = safe_mean(RMSE_u), RMSE_v = safe_mean(RMSE_v),
            GM_RMSE_u = safe_mean(GM_RMSE_u),
            GM_RMSE_v = safe_mean(GM_RMSE_v), .groups = "drop") %>%
  mutate(MASE_u = safe_ratio(MAE_u, GM_MAE_u),
         MASE_v = safe_ratio(MAE_v, GM_MAE_v),
         RMSE_improvement_u = 100 * (1 - safe_ratio(RMSE_u, GM_RMSE_u)),
         RMSE_improvement_v = 100 * (1 - safe_ratio(RMSE_v, GM_RMSE_v)))
save_results(gm_location_summary, "gm_relative_metrics_by_location", tex = FALSE)

gm_location_improvement_summary <- gm_location_summary %>%
  select(Season,method,loc_id,RMSE_improvement_u,RMSE_improvement_v) %>%
  pivot_longer(cols=starts_with("RMSE_improvement_"),names_to="Component",values_to="RMSE_improvement") %>%
  mutate(Component=sub("RMSE_improvement_","",Component)) %>%
  group_by(Season,method,Component) %>%
  summarise(n_locations=n_distinct(loc_id),
            n_valid=sum(!is.na(RMSE_improvement)),
            n_improved=sum(RMSE_improvement>0,na.rm=TRUE),
            n_worse=sum(RMSE_improvement<0,na.rm=TRUE),
            n_equal=sum(RMSE_improvement==0,na.rm=TRUE),
            pct_improved=100*n_improved/n_valid,
            pct_worse=100*n_worse/n_valid,
            pct_equal=100*n_equal/n_valid,.groups="drop") %>%
  arrange(Season,method,Component)
gm_location_improvement_export <- gm_location_improvement_summary %>%
  mutate(across(starts_with("pct_"),~sprintf("%.4f",.x)))
save_results(gm_location_improvement_export, "gm_location_improvement_summary")

gm_overall_summary <- gm_location_summary %>%
  group_by(Season,method) %>%
  summarise(n_locations=n_distinct(loc_id),
            pct_locations_improved_u=100*mean(RMSE_improvement_u>0,na.rm=TRUE),
            pct_locations_improved_v=100*mean(RMSE_improvement_v>0,na.rm=TRUE),
            MASE_u=safe_mean(MASE_u),MASE_v=safe_mean(MASE_v),
            RMSE_improvement_u=safe_mean(RMSE_improvement_u),
            RMSE_improvement_v=safe_mean(RMSE_improvement_v),
            .groups="drop")
save_results(gm_overall_summary,"gm_relative_overall_summary")

gm_hourly_summary <- gm_comparison_df %>%
  group_by(Season, method, horizon) %>%
  summarise(n_locations = n_distinct(loc_id),
            MASE_u = safe_mean(MASE_u), MASE_v = safe_mean(MASE_v),
            RMSE_improvement_u = safe_mean(RMSE_improvement_u),
            RMSE_improvement_v = safe_mean(RMSE_improvement_v),
            .groups = "drop")
save_results(gm_hourly_summary, "gm_relative_by_horizon")
winter_summary <- rolling_summary %>%
  filter(Season == "Winter") %>%
  select(method, loc_id, lat, lon, RMSE_u, RMSE_v, MAE_u, MAE_v) %>%
  rename_with(~ paste0(.x, "_Winter"), c(RMSE_u, RMSE_v, MAE_u, MAE_v))
summer_summary <- rolling_summary %>%
  filter(Season == "Summer") %>%
  select(method, loc_id, lat, lon, RMSE_u, RMSE_v, MAE_u, MAE_v) %>%
  rename_with(~ paste0(.x, "_Summer"), c(RMSE_u, RMSE_v, MAE_u, MAE_v))
seasonal_comparison <- inner_join(winter_summary, summer_summary,
                                  by = c("method", "lat", "lon"), suffix = c("_Winter", "_Summer")) %>%
  mutate(RMSE_difference_u = RMSE_u_Summer - RMSE_u_Winter,
         RMSE_difference_v = RMSE_v_Summer - RMSE_v_Winter,
         MAE_difference_u = MAE_u_Summer - MAE_u_Winter,
         MAE_difference_v = MAE_v_Summer - MAE_v_Winter)
save_results(seasonal_comparison, "winter_summer_by_location", tex = FALSE)

seasonal_summary <- seasonal_comparison %>%
  group_by(method) %>%
  summarise(n_locations = n_distinct(loc_id_Winter),
            across(starts_with("RMSE_difference"), safe_mean),
            across(starts_with("MAE_difference"), safe_mean), .groups = "drop")
save_results(seasonal_summary, "winter_summer_summary")

# ============================================================
# SPATIAL INFORMATION AND JOINT MODELING COMPARISONS
# ============================================================

model_pairs <- list(
  "UV neighbor benefit" = c("Sparse UV ARX", "Sparse UV ARX-neighbor"),
  "MV neighbor benefit" = c("Sparse MV ARX", "Sparse MV ARX-neighbor"),
  "Joint modeling" = c("Sparse UV ARX", "Sparse MV ARX"),
  "Joint modeling with neighbors" = c("Sparse UV ARX-neighbor", "Sparse MV ARX-neighbor")
)
model_comparison_list <- list()
for (comparison in names(model_pairs)) {
  pair <- model_pairs[[comparison]]
  a <- rolling_summary %>% filter(method == pair[1]) %>%
    select(Season, loc_id, RMSE_u, RMSE_v) %>%
    rename(RMSE_A_u = RMSE_u, RMSE_A_v = RMSE_v)
  b <- rolling_summary %>% filter(method == pair[2]) %>%
    select(Season, loc_id, RMSE_u, RMSE_v) %>%
    rename(RMSE_B_u = RMSE_u, RMSE_B_v = RMSE_v)
  model_comparison_list[[comparison]] <- inner_join(a, b,
      by = c("Season", "loc_id")) %>%
    mutate(comparison = comparison, method_A = pair[1], method_B = pair[2],
           improvement_u = 100 * (1 - safe_ratio(RMSE_B_u, RMSE_A_u)),
           improvement_v = 100 * (1 - safe_ratio(RMSE_B_v, RMSE_A_v)))
}
model_comparison_df <- bind_rows(model_comparison_list)
save_results(model_comparison_df, "model_comparison_by_location", tex = FALSE)
model_comparison_summary <- model_comparison_df %>%
  group_by(Season, comparison, method_A, method_B) %>%
  summarise(n_locations = n_distinct(loc_id),
            mean_improvement_u = safe_mean(improvement_u),
            mean_improvement_v = safe_mean(improvement_v),
            median_improvement_u = safe_median(improvement_u),
            median_improvement_v = safe_median(improvement_v),
            pct_locations_improved_u = 100 * mean(improvement_u > 0, na.rm = TRUE),
            pct_locations_improved_v = 100 * mean(improvement_v > 0, na.rm = TRUE),
            .groups = "drop")
save_results(model_comparison_summary, "model_comparison_summary")
for (metric in c("RMSE", "MAE", "Bias", "sMAPE")) {
  p <- plot_metric_uv_by_horizon(hourly_regional_result_df, metric,
                                 paste(metric, "by Forecast Horizon"))
  ggsave(file.path(OUT, "png", paste0(tolower(metric), "_vs_horizon.png")),
         p, width = 14, height = 9, dpi = 300)
}
for (metric in c("MASE", "RMSE_improvement")) {
  p <- plot_metric_uv_by_horizon(gm_hourly_summary, metric,
                                 paste(metric, "relative to GM"))
  ggsave(file.path(OUT, "png", paste0(tolower(metric), "_vs_horizon.png")),
         p, width = 14, height = 9, dpi = 300)
}

# ============================================================
# SAVE FIGURES: SPATIAL PERFORMANCE AND GM IMPROVEMENT
# ============================================================

for (metric in c("RMSE", "MAE", "sMAPE", "log_RMSE", "log_MAE")) {
  p <- plot_all_methods_heatmap_uv(rolling_summary, metric,
                                   paste("Spatial Distribution of", metric))
  ggsave(file.path(OUT, "png", paste0("heatmap_", tolower(metric), "_all_methods.png")),
         p, width = 24, height = 14, dpi = 300)
}

  dd <- gm_location_summary %>% filter(method %in% methods[-1]) %>%
    select(Season, method, loc_id, lat, lon, RMSE_improvement_u, RMSE_improvement_v) %>%
    pivot_longer(c(RMSE_improvement_u, RMSE_improvement_v),
                 names_to = "component", values_to = "improvement") %>%
    mutate(component = factor(ifelse(grepl("_u$", component), "u", "v"), levels = c("u", "v")), Season = factor(Season, levels = seasons), method = factor(method, levels = methods[-1]))
  world_map <- ggplot2::map_data("world")
  p <- ggplot() +
    geom_polygon(data = world_map, aes(long, lat, group = group),
                 fill = "grey90", color = "grey50", linewidth = 0.2) +
    geom_tile(data = dd, aes(lon, lat, fill = improvement)) +
    geom_path(data = world_map, aes(long, lat, group = group),
              color = "grey30", linewidth = 0.2) +
    facet_grid(Season + component ~ method, drop = FALSE, labeller = labeller(method = as_labeller(method_labels))) +
    scale_fill_gradientn(
      colours = c("firebrick3", "#D1D5DB", "steelblue4"),
      values = scales::rescale(c(-5, 0, 70), from = c(-5, 70)),
      limits = c(-5, 70), breaks = c(-5, 0, 10, 20, 30, 40, 50, 60, 70),
      labels = c("\u2264-5", "0", "10", "20", "30", "40", "50", "60", "\u226570"), oob = scales::squish, name = "RMSE reduction (%)") +
    coord_fixed(xlim = range(dd$lon) + c(-0.5, 0.5),
                ylim = range(dd$lat) + c(-0.5, 0.5), expand = FALSE) +
    labs(x = "Longitude", y = "Latitude",
         title = NULL) +
    theme_minimal()
  ggsave(file.path(OUT, "png", "heatmap_gm_improvement_all_methods.png"), p, width = 24, height = 14, dpi = 300)

interval_df <- interval_df %>% mutate(method = factor(method, levels = methods))

if (nrow(interval_df) > 0) {
  for (metric in c("PICP", "MICW")) {
    p <- ggplot(interval_df,
                aes(horizon, .data[[metric]],
                    color = method, group = method)) +
      geom_line() +
      geom_point(size = 1.2) +
      facet_grid(component + level ~ Season) +
      scale_x_continuous(breaks = 1:H) +
      labs(x = "Forecast Horizon (hours)",
           y = metric, color = "Method") +
      theme_bw() +
      theme(legend.position = "bottom")
    if (metric == "PICP") {
      reference_df <- data.frame(
        level = c(90, 95, 99),
        nominal_coverage = c(90, 95, 99)
      )
      p <- p +
        geom_hline(
          data = reference_df,
          aes(yintercept = nominal_coverage),
          inherit.aes = FALSE,
          linetype = "dashed",
          color = "black",
          linewidth = 0.4
        )
    }
    ggsave(file.path(OUT, "png",
                     paste0("prediction_interval_", tolower(metric), ".png")),
      p, width = 14, height = 12, dpi = 300
    )
  }
}

}
rm(hourly_metrics_list, gm_comparison_list, interval_list, error_tail_list, largest_errors_list)
  for (filename in ls(combined_parts)) {
    combine_parquet_files(combined_parts[[filename]], filename)
    unlink(combined_parts[[filename]])
    rm(list = filename, envir = combined_parts)
  }

})

run_module("tidal_forecast_comparison", ANALYZE_TIDAL_VARIANCE && ANALYZE_HOURLY_FORECASTS, {
tidal_performance <- hourly_result_df %>%
  select(
    Season, method, loc_id, horizon,
    RMSE_u, RMSE_v, MAE_u, MAE_v
  ) %>%
  pivot_longer(
    cols = c(RMSE_u, RMSE_v, MAE_u, MAE_v),
    names_to = c("Metric", "component"),
    names_pattern = "^(RMSE|MAE)_(u|v)$",
    values_to = "value"
  ) %>%
  inner_join(
    tidal_groups %>%
      select(Season, loc_id, component,
             variance_ratio, tidal_group),
    by = c("Season", "loc_id", "component")
  ) %>%
  filter(tidal_group %in% c("Low", "High"))

# Mean location-level metrics for each horizon
tidal_performance_summary <- tidal_performance %>%
  group_by(
    Season, component, tidal_group,
    method, Metric, horizon
  ) %>%
  summarise(
    n_locations = sum(is.finite(value)),
    mean_value = safe_mean(value),
    median_value = safe_median(value),
    .groups = "drop"
  )
save_results(tidal_performance_summary, "tidal_group_performance_by_horizon", tex = FALSE)

# Plot RMSE and MAE across all 12 horizons
for (metric_name in c("RMSE", "MAE")) {
  dd <- tidal_performance_summary %>%
    filter(Metric == metric_name) %>%
    mutate(
      method = factor(method, levels = methods),
      tidal_group = factor(
        tidal_group, levels = c("Low", "High")
      )
    )
  p <- ggplot(dd, aes(horizon, mean_value, color = method, group = method)) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 1.2) +
    facet_grid(Season + component ~ tidal_group, scales = "free_y") +
    scale_x_continuous(breaks = c(1, 3, 6, 9, 12)) +
    labs(x = "Forecast Horizon (hours)", y = metric_name, color = "Method",
      title = paste(metric_name, "by Tidal Variance Ratio Group")
    ) +
    theme_bw() +
    theme(legend.position = "bottom")
  ggsave(file.path(OUT, "png", paste0("tidal_group_", tolower(metric_name), ".png")),
    p, width = 15, height = 12, dpi = 300)
}

# ------------------------------------------------------------
# GM-RELATIVE RMSE IMPROVEMENT BY TIDAL GROUP
# Use existing paired GM comparison results.
# ------------------------------------------------------------

tidal_gm_improvement <- gm_comparison_df %>%
  select(
    Season, method, loc_id, horizon,
    RMSE_improvement_u, RMSE_improvement_v
  ) %>%
  pivot_longer(
    cols = c(RMSE_improvement_u, RMSE_improvement_v),
    names_to = "component",
    values_to = "RMSE_improvement"
  ) %>%
  mutate(
    component = sub("RMSE_improvement_", "", component)
  ) %>%
  inner_join(
    tidal_groups %>%
      select(Season, loc_id, component,
             variance_ratio, tidal_group),
    by = c("Season", "loc_id", "component")
  ) %>%
  filter(
    tidal_group %in% c("Low", "High"),
    method != methods[1]
  )

tidal_gm_summary <- tidal_gm_improvement %>%
  group_by(
    Season, component, tidal_group, method, horizon
  ) %>%
  summarise(
    n_locations = sum(is.finite(RMSE_improvement)),
    mean_improvement = safe_mean(RMSE_improvement),
    median_improvement = safe_median(RMSE_improvement),
    pct_locations_improved = if (
      any(is.finite(RMSE_improvement))
    ) {
      100 * mean(
        RMSE_improvement[is.finite(RMSE_improvement)] > 0
      )
    } else NA_real_,
    .groups = "drop"
  )
save_results(tidal_gm_summary, "tidal_group_gm_improvement_by_horizon", tex = FALSE)

# Plot GM-relative RMSE improvement
p_gm <- tidal_gm_summary %>%
  mutate(
    method = factor(method, levels = methods[-1]),
    tidal_group = factor(
      tidal_group, levels = c("Low", "High")
    )
  ) %>%
  ggplot(
    aes(
      horizon, mean_improvement,
      color = method, group = method
    )
  ) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.2) +
  facet_grid(
    Season + component ~ tidal_group,
    scales = "free_y"
  ) +
  scale_x_continuous(breaks = c(1, 3, 6, 9, 12)) +
  labs(
    x = "Forecast Horizon (hours)",
    y = "RMSE Reduction vs GM (%)",
    color = "Method",
    title = "RMSE Improvement vs GM by Tidal Variance Group"
  ) +
  theme_bw() +
  theme(legend.position = "bottom")

ggsave(file.path(OUT, "png", "tidal_group_gm_rmse_improvement.png"), p_gm, 
       width = 15, height = 12, dpi = 300)

})

if (ANALYZE_HOURLY_FORECASTS) { rm(hourly_result_df, gm_comparison_df, interval_df); gc(verbose = FALSE) }
if (ANALYZE_TIDAL_VARIANCE && ANALYZE_HOURLY_FORECASTS) { rm(tidal_performance, tidal_gm_improvement); gc(verbose = FALSE) }

run_module("residuals", ANALYZE_RESIDUALS || SAVE_COMBINED_RESIDUALS, {
residual_list <- list()
for (season in seasons) {
  for (i in seq_along(diagnostic_files)) {
    diagnostics <- read_result(season, diagnostic_files[i], arx_methods[i])
if (ANALYZE_RESIDUALS) {
    residual_list[[paste(season, arx_methods[i])]] <- diagnostics

}
if (SAVE_COMBINED_RESIDUALS) {
    append_parquet(diagnostics, "residual_diagnostics_both_seasons.parquet",
               season == "Winter" && i == 1L)

}
}
}
if (ANALYZE_RESIDUALS) {
res_diag_df <- bind_rows(residual_list)
required_diagnostics <- c("LB_u", "LB_v", "ML_u", "ML_v", "ARCH_u", "ARCH_v",
                          "res_cor_uv", "strongest_CCF")
if (all(required_diagnostics %in% names(res_diag_df))) {
  res_diag_significant <- res_diag_df %>%
    filter(if_any(all_of(required_diagnostics[1:6]), ~ .x < 0.05))
  save_results(res_diag_significant, "residual_diagnostics_significant", tex = FALSE)

  res_diag_summary <- res_diag_df %>%
    group_by(Season, method, loc_id, lat, lon) %>%
    summarise(n_windows = n(),
              across(all_of(required_diagnostics[1:6]),
                     list(reject_pct = ~ 100 * mean(.x < 0.05, na.rm = TRUE),
                          median = ~ safe_median(.x))),
              mean_abs_cor_uv = safe_mean(abs(res_cor_uv)),
              median_abs_cor_uv = safe_median(abs(res_cor_uv)),
              mean_abs_CCF = safe_mean(abs(strongest_CCF)),
              median_abs_CCF = safe_median(abs(strongest_CCF)),
              .groups = "drop")
  save_results(res_diag_summary, "residual_diagnostics_by_location", tex = FALSE)

  diagnostic_measures <- names(res_diag_summary)[grepl("reject_pct|median|mean_abs", names(res_diag_summary))]
  overall_res_diag_summary <- res_diag_summary %>%
    group_by(Season, method) %>%
    summarise(n_locations = n_distinct(loc_id),
              across(all_of(diagnostic_measures), safe_mean), .groups = "drop")
  save_results(overall_res_diag_summary, "overall_residual_diagnostic_summary")

  for (test in c("LB", "ML", "ARCH")) {
    problem_locations <- res_diag_summary %>%
      filter(.data[[paste0(test, "_u_reject_pct")]] > 20 |
             .data[[paste0(test, "_v_reject_pct")]] > 20)
    save_results(problem_locations, paste0("problem_locations_", test), tex = FALSE)
  }
} else {
  warning("Some residual diagnostic columns were not found: ",
          paste(setdiff(required_diagnostics, names(res_diag_df)), collapse = ", "))
}
world <- map_data("world")
if (exists("res_diag_summary")) {
  for (test in c("LB","ML","ARCH")) {
    dd <- res_diag_summary %>%
      select(Season,method,lat,lon,
             all_of(c(paste0(test,"_u_reject_pct"),paste0(test,"_v_reject_pct")))) %>%
      pivot_longer(starts_with(test),names_to="component",values_to="reject_pct") %>%
      mutate(component=ifelse(grepl("_u_",component),"u","v"), method = factor(method, levels = arx_methods), Season = factor(Season, levels = seasons))
    p <- ggplot()+
      geom_polygon(data=world,aes(long,lat,group=group),fill="grey90",color="grey60",linewidth=0.15)+
      geom_tile(data=dd,aes(lon,lat,fill=reject_pct))+
      facet_grid(Season+component~method, drop = FALSE, labeller = labeller(method = as_labeller(method_labels)))+
      scale_fill_viridis_c(limits=c(0,100),name="Rejection (%)")+
      coord_fixed(xlim=c(-77,-69),ylim=c(36,43),expand=FALSE)+
      labs(x="Longitude",y="Latitude",title=paste(test,"Residual Test Rejection Rate"))+
      theme_minimal()
    ggsave(file.path(OUT,"png",paste0("heatmap_",tolower(test),"_rejection.png")),
           p,width=20,height=13,dpi=300)
  }
}
# Signed contemporaneous residual correlation, not absolute correlation or CCF.
selected_windows <- c(1L, 100L, 200L, 300L, 400L, 492L)
res_cor_selected <- res_diag_df %>% filter(window_id %in% selected_windows) %>% select(Season, method, loc_id, lat, lon, window_id, res_cor_uv)
save_results(res_cor_selected, "residual_correlation_selected_windows", tex = FALSE)
if (SAVE_PLOTS) {
  world <- map_data("world")
  xlim <- range(res_diag_df$lon, na.rm = TRUE) + c(-0.5, 0.5)
  ylim <- range(res_diag_df$lat, na.rm = TRUE) + c(-0.5, 0.5)
  for (w in selected_windows) {
    dd <- res_cor_selected %>% filter(window_id == w) %>% mutate(Season = factor(Season, levels = seasons), method = factor(method, levels = arx_methods))
    # Invisible facet scaffold retains panels even if a season has no records at this window.
    panels <- expand.grid(Season = factor(seasons, levels = seasons), method = factor(arx_methods, levels = arx_methods))
    p <- ggplot() + geom_blank(data = panels, aes(x = mean(xlim), y = mean(ylim))) + geom_polygon(data = world, aes(long, lat, group = group), fill = "grey90", color = "grey60", linewidth = 0.15) + geom_tile(data = dd, aes(lon, lat, fill = res_cor_uv)) + geom_path(data = world, aes(long, lat, group = group), color = "grey30", linewidth = 0.2) + facet_grid(Season ~ method, drop = FALSE, labeller = labeller(method = as_labeller(method_labels))) + scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0, limits = c(-1, 1), breaks = seq(-1, 1, 0.5), na.value = "grey70", name = "Residual correlation") + coord_fixed(xlim = xlim, ylim = ylim, expand = FALSE) + labs(x = "Longitude", y = "Latitude", title = paste("Residual u-v correlation: window", w)) + theme_minimal() + theme(legend.position = "bottom")
    ggsave(file.path(OUT, "png", paste0("heatmap_residual_correlation_w", w, ".png")), p, width = 20, height = 9, dpi = 300)
  }
}
rm(res_diag_df)
if (exists("res_diag_significant", inherits = FALSE)) rm(res_diag_significant)

}
rm(residual_list, diagnostics)
  for (filename in ls(combined_parts)) {
    combine_parquet_files(combined_parts[[filename]], filename)
    unlink(combined_parts[[filename]])
    rm(list = filename, envir = combined_parts)
  }

})

run_module("max_lags", ANALYZE_MAX_LAGS || SAVE_COMBINED_MAX_LAGS, {
max_lag_list <- list()
lag_columns <- c("max_own_lag_u", "max_neigh_lag_u", "max_own_lag_v", "max_neigh_lag_v", "max_own_lag", "max_neigh_lag", "max_overall_lag")
for (season in seasons) {
  for (i in seq_along(arx_methods)) {
    method <- arx_methods[i]
    key <- paste(season, method)
    lag_df <- read_result(season, max_lag_files[i], method)
    if (!all(lag_columns %in% names(lag_df))) stop("Missing maximum lag columns: ", key)
if (ANALYZE_MAX_LAGS) {
    max_lag_list[[key]] <- lag_df

}
if (SAVE_COMBINED_MAX_LAGS) {
    append_parquet(lag_df, "max_lags_both_seasons.parquet", season == seasons[1] && i == 1L)

}
}
}
if (ANALYZE_MAX_LAGS) {
max_lag_df <- bind_rows(max_lag_list)
max_lag_summary <- max_lag_df %>% group_by(Season, method, loc_id, lat, lon) %>% summarise(n_windows = n(), across(all_of(lag_columns), list(mean = safe_mean, median = safe_median)), .groups = "drop")
max_lag_regional_summary <- max_lag_summary %>% group_by(Season, method) %>% summarise(n_locations = n_distinct(loc_id), across(all_of(setdiff(names(max_lag_summary), c("Season", "method", "loc_id", "lat", "lon", "n_windows"))), safe_mean), .groups = "drop")
save_results(max_lag_summary, "max_lags_by_location", tex = FALSE)
save_results(max_lag_regional_summary, "max_lags_regional_summary")
# Maximum over all available rolling windows, separately by response and jointly.
safe_max <- function(x) { if (any(is.finite(x))) max(x[is.finite(x)]) else NA_real_ }
lag_maximum_by_location <- max_lag_df %>% group_by(Season, method, loc_id, lat, lon) %>% summarise(n_windows = n(), across(all_of(lag_columns), safe_max), .groups = "drop") %>% mutate(max_overall_lag_u = ifelse(is.na(max_own_lag_u) & is.na(max_neigh_lag_u), NA_real_, pmax(max_own_lag_u, max_neigh_lag_u, na.rm = TRUE)), max_overall_lag_v = ifelse(is.na(max_own_lag_v) & is.na(max_neigh_lag_v), NA_real_, pmax(max_own_lag_v, max_neigh_lag_v, na.rm = TRUE)))
save_results(lag_maximum_by_location, "max_lags_maximum_by_location", tex = FALSE)
if (SAVE_PLOTS) {
  world <- map_data("world")
  for (stat in c("max_own_lag", "max_neigh_lag", "max_overall_lag")) {
    dd <- lag_maximum_by_location %>% select(Season, method, loc_id, lat, lon, all_of(c(stat, paste0(stat, "_u"), paste0(stat, "_v")))) %>% pivot_longer(cols = all_of(c(stat, paste0(stat, "_u"), paste0(stat, "_v"))), names_to = "component", values_to = "lag") %>% mutate(component = factor(ifelse(component == stat, "Joint", ifelse(grepl("_u$", component), "u", "v")), levels = c("u", "v", "Joint")), Season = factor(Season, levels = seasons), method = factor(method, levels = arx_methods))
    p <- ggplot() + geom_polygon(data = world, aes(long, lat, group = group), fill = "grey90", color = "grey60", linewidth = 0.15) + geom_tile(data = dd, aes(lon, lat, fill = lag)) + geom_path(data = world, aes(long, lat, group = group), color = "grey30", linewidth = 0.2) + facet_grid(Season + component ~ method, drop = FALSE, labeller = labeller(method = as_labeller(method_labels))) + scale_fill_viridis_c(limits = c(1, 48), na.value = "grey70", name = "Maximum lag (hours)") + coord_fixed(xlim = range(dd$lon, na.rm = TRUE) + c(-0.5, 0.5), ylim = range(dd$lat, na.rm = TRUE) + c(-0.5, 0.5), expand = FALSE) + labs(x = "Longitude", y = "Latitude", title = paste("Maximum over rolling windows:", gsub("_", " ", stat)), subtitle = "Grey = no selected lag or not applicable") + theme_minimal() + theme(legend.position = "bottom")
    ggsave(file.path(OUT, "png", paste0("heatmap_", stat, ".png")), p, width = 20, height = 18, dpi = 300)
  }
}
rm(max_lag_df)

}
rm(max_lag_list, lag_df)
  for (filename in ls(combined_parts)) {
    combine_parquet_files(combined_parts[[filename]], filename)
    unlink(combined_parts[[filename]])
    rm(list = filename, envir = combined_parts)
  }

})

run_module("coefficient_analysis", ANALYZE_COEFFICIENTS, {
coefficient_summary_list <- list()
coef_columns <- c("loc_id", "lat", "lon", "window_id", "origin", "response", "predictor", "estimate", "bootstrap_se", "bootstrap_selection_frequency", "lambda", "n_train", "B")
for (season in seasons) {
  for (i in seq_along(arx_methods)) {
    method <- arx_methods[i]
    key <- paste(season, method)
    path <- season_path(season, coefficient_files[i])
    message("Opening coefficient dataset: ", path)
    ds <- arrow::open_dataset(path, format = "parquet")
    if (!all(coef_columns %in% names(ds))) stop("Missing coefficient columns: ", key)
    con <- DBI::dbConnect(duckdb::duckdb(), dbdir = ":memory:")
    coef_summary <- tryCatch({
      q <- function(x) as.character(DBI::dbQuoteString(con, x))
      DBI::dbExecute(con, paste0("SET memory_limit = ", q(Sys.getenv("DUCKDB_MEMORY_LIMIT", "16GB"))))
      DBI::dbExecute(con, paste0("SET threads = ", as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "2"))))
      DBI::dbExecute(con, paste0("SET temp_directory = ", q(file.path(staging_dir, "coef_spill"))))
      DBI::dbGetQuery(con, paste0("SELECT response, predictor, count(*) AS n_records, count(*) FILTER (WHERE estimate <> 0 AND NOT isnan(estimate)) AS n_selected, avg(estimate) FILTER (WHERE NOT isnan(estimate)) AS mean_estimate, avg(bootstrap_se) FILTER (WHERE NOT isnan(bootstrap_se)) AS mean_bootstrap_se, avg(bootstrap_selection_frequency) FILTER (WHERE NOT isnan(bootstrap_selection_frequency)) AS mean_bootstrap_selection_frequency FROM read_parquet(", q(path), ") GROUP BY response, predictor"))
    }, finally = DBI::dbDisconnect(con, shutdown = TRUE))
    coef_summary <- as_tibble(coef_summary) %>% mutate(Season = season, method = method, point_selection_frequency = as.numeric(n_selected) / as.numeric(n_records))
    coefficient_summary_list[[key]] <- coef_summary
}
}
coefficient_summary_df <- bind_rows(coefficient_summary_list)
save_results(coefficient_summary_df, "coefficient_summary_by_predictor", tex = FALSE)

})

run_module("coefficient_combination", SAVE_COMBINED_COEFFICIENTS, {
coef_manifest <- expand.grid(i = seq_along(arx_methods), Season = seasons, stringsAsFactors = FALSE)
coef_paths <- mapply(function(season, i) season_path(season, coefficient_files[i]), coef_manifest$Season, coef_manifest$i, USE.NAMES = FALSE)
combine_parquet_files(coef_paths, "coefficients_both_seasons.parquet", coef_manifest$Season, arx_methods[coef_manifest$i])

})
unlink(staging_dir, recursive = TRUE)
writeLines(c(
  "Combined raw datasets use ZSTD-compressed Parquet; summary tables use CSV. DuckDB streams the combined files; forecast metrics still require substantial RAM.",
  "Regional RMSE is the mean of location-specific RMSE, as in results(1).R.",
  "Overall RMSE first averages across horizons at each location, then across locations.",
  "GM-relative MASE is model MAE / GM without imputation MAE on identical valid location/window/horizon pairs.",
  "This GM-relative measure differs from conventional in-sample-naive MASE.",
  "Spatial improvement compares location-wise horizon-averaged RMSE against matched GM without imputation RMSE.",
  "Prediction interval figures require recognized lower and upper bound column names.",
  "Benchmark for all GM-relative comparisons: Gauss-Markov without imputation.",
  "Maximum lag maps show maxima across rolling windows; residual correlation maps use signed correlation and fixed limits [-1, 1].",
  "No coastal/offshore classification is inferred without a defined coastline distance."
), file.path(OUT, "audit", "methodology_notes.txt"))

message("Analysis complete. Outputs saved in: ", OUT)
