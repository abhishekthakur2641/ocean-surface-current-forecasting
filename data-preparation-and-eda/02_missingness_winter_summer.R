# ============================================================
# HF RADAR MISSING-VALUE ANALYSIS: WINTER VS SUMMER
#
# IMPORTANT:
# Analyze original observations on the common winter-summer spatial domain.
# ============================================================

library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)
library(lubridate)
library(xtable)
library(maps)

# ------------------------------------------------------------
# 1. File names and output folders
# ------------------------------------------------------------

common_file <- "common_locations_winter_summer.csv"

files <- tribble(
  ~season, ~file,
  "Winter", "hf_radar_winter_NA50.csv",
  "Summer", "hf_radar_summer_NA50.csv"
)


out_dir   <- "missingness_winter_summer"
plot_dir  <- file.path(out_dir, "plots")
table_dir <- file.path(out_dir, "tables")

dir.create(out_dir, showWarnings = FALSE)
dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(table_dir, showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------
# 2. Helper functions
# ------------------------------------------------------------

parse_time <- function(x) {
  if (inherits(x, "POSIXt")) return(as.POSIXct(x, tz="UTC"))
  x <- as.character(x)

  x <- ifelse(
    grepl("^\\d{4}-\\d{2}-\\d{2}$", x),
    paste0(x, " 00:00:00"),
    x
  )

  ymd_hms(x, tz = "UTC", quiet = TRUE)
}

save_latex <- function(df, filename, caption, label, digits = 2) {

  tab <- xtable(
    df,
    caption = caption,
    label = label,
    digits = digits
  )

  print(
    tab,
    file = file.path(table_dir, filename),
    include.rownames = FALSE,
    floating = TRUE,
    table.placement = "htbp",
    caption.placement = "top"
  )
}

# ------------------------------------------------------------
# 3. Read final common locations
# ------------------------------------------------------------

common_locations <- read_csv(
  common_file,
  show_col_types = FALSE
)

if (anyDuplicated(common_locations)) {
  stop("Duplicate lat-lon pairs found in common_locations.")
}

cat(
  "Final common Winter-Summer locations:",
  nrow(common_locations),
  "\n"
)

# ------------------------------------------------------------
# 4. Read seasonal observations on the common domain
# ------------------------------------------------------------

read_season <- function(season, file) {

  if (!file.exists(file)) {
    stop("File not found: ", file)
  }

  x <- read_csv(
    file,
    show_col_types = FALSE
  ) %>%
    mutate(
      time = parse_time(time),
      season = season
    ) %>%
    arrange(lat, lon, time)

  if (anyNA(x$time)) {
    stop("Unparsed timestamps found in: ", file)
  }

  stopifnot(nrow(x) > 0L, !anyNA(x$lat), !anyNA(x$lon), !anyDuplicated(x[c("lat", "lon", "time")]))
  expected_times <- seq(min(x$time), max(x$time), by="hour")
  stopifnot(identical(as.numeric(sort(unique(x$time))), as.numeric(expected_times)), nrow(x) == nrow(distinct(x, lat, lon)) * length(expected_times))
  stopifnot(all(is.na(x$u) | is.finite(x$u)), all(is.na(x$v) | is.finite(x$v)), !anyNA(x$imputation), all(x$imputation == as.integer(is.na(x$u) | is.na(x$v))))
  x
}

data_list <- lapply(
  seq_len(nrow(files)),
  function(i) {

    read_season(
      files$season[i],
      files$file[i]
    )
  }
)

names(data_list) <- files$season
season_levels <- c("Winter", "Summer")

# Validate the supplied common domain and component-wise missingness threshold.
stopifnot(nrow(common_locations) > 0L, !anyNA(common_locations[c("lat", "lon")]))
for (ss in season_levels) {
  x <- data_list[[ss]]
  locs <- distinct(x, lat, lon)
  stopifnot(nrow(locs) == nrow(common_locations), nrow(anti_join(locs, common_locations, by=c("lat", "lon"))) == 0L)
  rates <- x %>% group_by(lat, lon) %>% summarise(missing_u=mean(is.na(u)), missing_v=mean(is.na(v)), .groups="drop")
  stopifnot(all(rates$missing_u < 0.5), all(rates$missing_v < 0.5))
}
rm(x, locs, rates)

# ------------------------------------------------------------
# 5. Seasonal data coverage
#
# ------------------------------------------------------------

coverage_table <- bind_rows(
  lapply(
    data_list,
    function(x) {

      x %>%
        summarise(
          Season = first(season),
          Locations = n_distinct(paste(lat, lon)),
          Timestamps = n_distinct(time),
          Rows = n()
        )
    }
  )
) %>%
  mutate(
    Season = factor(
      Season,
      levels = c("Winter", "Summer")
    )
  ) %>%
  arrange(Season)

write_csv(coverage_table, file.path(table_dir, "missingness_data_coverage.csv"))
# coverage_table <- read_csv(file.path(table_dir, "missingness_data_coverage.csv"), show_col_types=FALSE) %>% mutate(Season=factor(Season, levels=c("Winter", "Summer")))

save_latex(
  coverage_table,
  "missingness_data_coverage.tex",
  "Spatial and temporal coverage on the common seasonal domain.",
  "tab:missing_coverage",
  digits = 0
)

print(coverage_table)

# ------------------------------------------------------------
# 6. Missingness summary function
# ------------------------------------------------------------

missingness_summary <- function(df) {

  season_name <- unique(df$season)

  overall <- df %>%
    summarise(
      Season = season_name,
      Locations = n_distinct(paste(lat, lon)),
      Total = n(),
      `u missing` = sum(is.na(u)),
      `v missing` = sum(is.na(v)),
      `u missing (%)` = 100 * mean(is.na(u)),
      `v missing (%)` = 100 * mean(is.na(v)),
      incomplete_pairs = sum(is.na(u) | is.na(v)),
      incomplete_pairs_pct = 100 * mean(is.na(u) | is.na(v)),
      discordant_missingness = sum(xor(is.na(u), is.na(v)))
    )

  by_loc <- df %>%
    group_by(lat, lon) %>%
    summarise(
      missing_u = 100 * mean(is.na(u)),
      missing_v = 100 * mean(is.na(v)),
      missing_pair = 100 * mean(is.na(u) | is.na(v)),
      .groups = "drop"
    ) %>%
    pivot_longer(
      c(missing_u, missing_v, missing_pair),
      names_to = "component",
      names_prefix = "missing_",
      values_to = "missing_pct"
    ) %>%
    mutate(
      Season = season_name
    )

  by_time <- df %>%
    group_by(time) %>%
    summarise(
      missing_u = 100 * mean(is.na(u)),
      missing_v = 100 * mean(is.na(v)),
      missing_pair = 100 * mean(is.na(u) | is.na(v)),
      .groups = "drop"
    ) %>%
    pivot_longer(
      c(missing_u, missing_v, missing_pair),
      names_to = "component",
      names_prefix = "missing_",
      values_to = "missing_pct"
    ) %>%
    mutate(
      Season = season_name
    )
  
  return(list(
    overall = overall,
    by_loc = by_loc,
    by_time = by_time
  ))
}

results <- lapply(
  data_list,
  missingness_summary
)

overall_all <- bind_rows(
  lapply(results, `[[`, "overall")
)

by_loc_all <- bind_rows(
  lapply(results, `[[`, "by_loc")
)

by_time_all <- bind_rows(
  lapply(results, `[[`, "by_time")
)


season_levels <- c(
  "Winter",
  "Summer"
)

overall_all <- overall_all %>%
  mutate(
    Season = factor(
      Season,
      levels = season_levels
    )
  ) %>%
  arrange(Season)

by_loc_all <- by_loc_all %>%
  mutate(
    Season = factor(
      Season,
      levels = season_levels
    )
  )

by_time_all <- by_time_all %>%
  mutate(
    Season = factor(
      Season,
      levels = season_levels
    )
  )

# All three summaries must agree on a complete rectangular hourly grid.
for (cc in c("u", "v", "pair")) {
  ref <- overall_all[[switch(cc, u="u missing (%)", v="v missing (%)", pair="incomplete_pairs_pct")]]
  for (tab in list(by_loc_all, by_time_all)) {
    check <- tab %>% filter(component == cc) %>% group_by(Season) %>% summarise(pct=mean(missing_pct), .groups="drop") %>% arrange(Season)
    stopifnot(isTRUE(all.equal(check$pct, ref, tolerance=1e-10)))
  }
}

# ------------------------------------------------------------
# 7. Overall missingness table
# ------------------------------------------------------------

write_csv(overall_all, file.path(table_dir, "missingness_overall.csv"))
# overall_all <- read_csv(file.path(table_dir, "missingness_overall.csv"), show_col_types=FALSE)

save_latex(
  overall_all,
  "missingness_overall.tex",
  "Overall missingness by season on the common spatial domain.",
  "tab:missing_overall",
  digits = 2
)

print(overall_all)

# ------------------------------------------------------------
# 8. Missingness bins by location
# ------------------------------------------------------------

bin_breaks <- c(
  -0.0001,
  0,
  10,
  20,
  30,
  40,
  50,
  100
)

bin_labels <- c(
  "0%",
  ">0--10%",
  ">10--20%",
  ">20--30%",
  ">30--40%",
  ">40--50%",
  ">50--100%"
)

by_loc_bins <- by_loc_all %>%
  mutate(
    missing_bin = cut(
      missing_pct,
      breaks = bin_breaks,
      labels = bin_labels,
      right = TRUE,
      include.lowest = TRUE
    )
  ) %>%
  group_by(
    Season,
    component,
    missing_bin
  ) %>%
  summarise(
    n_locations = n(),
    .groups = "drop"
  ) %>%
  complete(
    Season,
    component,
    missing_bin,
    fill = list(n_locations = 0)
  ) %>%
  pivot_wider(
    names_from = missing_bin,
    values_from = n_locations
  ) %>%
  arrange(
    Season,
    component
  )

write_csv(by_loc_bins, file.path(table_dir, "missingness_bins_by_location.csv"))
# by_loc_bins <- read_csv(file.path(table_dir, "missingness_bins_by_location.csv"), show_col_types=FALSE)

save_latex(
  mutate(by_loc_bins, component=if_else(component == "pair", if (all(overall_all$discordant_missingness == 0)) "u and v" else "Incomplete (u, v) pairs", component)),
  "missingness_bins_by_location.tex",
  paste(
    "Number of spatial locations in missingness-percentage",
    "categories by season."
  ),
  "tab:missing_bins_location",
  digits = 0
)

by_loc_bins

# ------------------------------------------------------------
# 9. Missingness bins by timestamp
# ------------------------------------------------------------

by_time_bins <- by_time_all %>%
  mutate(
    missing_bin = cut(
      missing_pct,
      breaks = bin_breaks,
      labels = bin_labels,
      right = TRUE,
      include.lowest = TRUE
    )
  ) %>%
  group_by(
    Season,
    component,
    missing_bin
  ) %>%
  summarise(
    n_times = n(),
    .groups = "drop"
  ) %>%
  complete(
    Season,
    component,
    missing_bin,
    fill = list(n_times = 0)
  ) %>%
  pivot_wider(
    names_from = missing_bin,
    values_from = n_times
  ) %>%
  arrange(
    Season,
    component
  )

write_csv(by_time_bins, file.path(table_dir, "missingness_bins_by_time.csv"))
# by_time_bins <- read_csv(file.path(table_dir, "missingness_bins_by_time.csv"), show_col_types=FALSE)

save_latex(
  mutate(by_time_bins, component=if_else(component == "pair", if (all(overall_all$discordant_missingness == 0)) "u and v" else "Incomplete (u, v) pairs", component)),
  "missingness_bins_by_time.tex",
  paste(
    "Number of hourly timestamps in missingness-percentage",
    "categories by season."
  ),
  "tab:missing_bins_time",
  digits = 0
)

by_time_bins


# ------------------------------------------------------------
# 10. Spatial and temporal missingness summaries and plots
# ------------------------------------------------------------
write_csv(by_loc_all, file.path(table_dir, "missingness_by_location.csv"))
# by_loc_all <- read_csv(file.path(table_dir, "missingness_by_location.csv"), show_col_types=FALSE) %>% mutate(Season=factor(Season, levels=season_levels))
write_csv(by_time_all, file.path(table_dir, "missingness_by_time.csv"))
# by_time_all <- read_csv(file.path(table_dir, "missingness_by_time.csv"), col_types=cols(time=col_datetime()), show_col_types=FALSE) %>% mutate(Season=factor(Season, levels=season_levels))

# Only suppress redundant component plots if missingness masks agree row by row.
identical_masks <- all(vapply(data_list, function(x) all(is.na(x$u) == is.na(x$v)), logical(1)))
plot_components <- if (identical_masks) "pair" else c("u", "v", "pair")
component_labels <- c(u="u", v="v", pair=if (identical_masks) "u and v" else "Incomplete (u, v) pairs")
world_map <- map_data("world")
lon_limits <- range(by_loc_all$lon) + c(-0.5, 0.5)
lat_limits <- range(by_loc_all$lat) + c(-0.5, 0.5)
plot_theme <- theme_minimal(base_size=14) + theme(panel.grid.minor=element_blank(), axis.title=element_text(size=16), strip.text=element_text(size=14), legend.position="bottom", legend.title=element_text(size=14))
map_base <- ggplot() + geom_polygon(data=world_map, aes(long, lat, group=group), fill="grey90", color="grey40", linewidth=0.25) + coord_quickmap(xlim=lon_limits, ylim=lat_limits, expand=FALSE) + labs(x="Longitude", y="Latitude") + plot_theme
for (cc in plot_components) {
  p_spatial <- map_base + geom_point(data=filter(by_loc_all, component == cc), aes(lon, lat, color=missing_pct), size=0.8) + facet_wrap(~Season, nrow=1) + scale_color_viridis_c(option="plasma", limits=c(0, if (cc == "pair" && !identical_masks) 100 else 50), breaks=if (cc == "pair" && !identical_masks) seq(0,100,20) else seq(0,50,10), name=paste0(component_labels[[cc]], " missing (%)"), guide=guide_colorbar(barwidth=grid::unit(12,"cm")))
  ggsave(file.path(plot_dir, paste0("missingness_spatial_", cc, ".png")), p_spatial, width=10, height=6, dpi=300)
}
p_time <- ggplot(filter(by_time_all, component %in% plot_components), aes(time, missing_pct)) +
  geom_line(linewidth = 0.35) +
  facet_wrap(vars(Season, component), ncol = 1, scales = "free_x", labeller = labeller(component = component_labels)) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25)) +
  labs(x = "Time (UTC)", y = "Missing (%)") +
  plot_theme
# Separate seasons to avoid a long empty interval between seasonal periods.
ggsave(file.path(plot_dir, "missingness_over_time.png"), p_time, width = 12, height = if (identical_masks) 7 else 18, dpi = 300)

# ------------------------------------------------------------
# 11. Hour-of-day patterns and smoothed missingness periodograms
# ------------------------------------------------------------
hourly_pattern <- by_time_all %>% mutate(hour=hour(time)) %>% group_by(Season, component, hour) %>% summarise(mean_missing_pct=mean(missing_pct), .groups="drop")
write_csv(hourly_pattern, file.path(table_dir, "missingness_by_hour_of_day.csv"))
# hourly_pattern <- read_csv(file.path(table_dir, "missingness_by_hour_of_day.csv"), show_col_types=FALSE) %>% mutate(Season=factor(Season, levels=season_levels))
p_hour <- ggplot(filter(hourly_pattern, component %in% plot_components), aes(hour, mean_missing_pct)) + geom_line(linewidth=0.7) + geom_point(size=1) + facet_grid(component ~ Season, labeller=labeller(component=component_labels)) + scale_x_continuous(breaks=seq(0,23,3)) + labs(x="Hour of day (UTC)", y="Mean missing (%)") + plot_theme
ggsave(file.path(plot_dir, "missingness_hour_of_day.png"), p_hour, width=11, height=if (identical_masks) 5 else 10, dpi=300)

spectral_groups <- by_time_all %>% filter(component %in% plot_components) %>% group_by(Season, component) %>% group_split()
spectral_results <- lapply(spectral_groups, function(x) {
  z <- arrange(x, time)$missing_pct
  key <- x[1, c("Season", "component")]
  if (length(z) < 8L || sd(z) == 0) return(list(curve=NULL, peak=mutate(key, Peak_Frequency=NA_real_, Peak_Period_Hours=NA_real_)))
  sp <- spectrum(z, spans=3, taper=0, log="no", plot=FALSE)
  k <- which.max(sp$spec)
  list(curve=bind_cols(key[rep(1L,length(sp$freq)), ], tibble(frequency=sp$freq, spectral_density=as.numeric(sp$spec))), peak=mutate(key, Peak_Frequency=sp$freq[k], Peak_Period_Hours=1/sp$freq[k]))
})
periodogram_table <- bind_rows(lapply(spectral_results, `[[`, "peak"))
periodogram_curves <- bind_rows(lapply(spectral_results, `[[`, "curve"))
write_csv(periodogram_table, file.path(table_dir, "missingness_periodogram_peaks.csv"))
# periodogram_table <- read_csv(file.path(table_dir, "missingness_periodogram_peaks.csv"), show_col_types=FALSE)
save_latex(mutate(periodogram_table, component=unname(component_labels[component])), "missingness_periodogram_peaks.tex", "Dominant frequencies in hourly missingness by season.", "tab:missing_periodogram", digits=4)
spectrum_plot_data <- periodogram_curves
if (nrow(spectrum_plot_data) > 0L) {
  p_spectrum <- ggplot(spectrum_plot_data, aes(frequency, spectral_density)) + geom_line(linewidth=0.5) + facet_grid(component ~ Season, scales="free_y", labeller=labeller(component=component_labels)) + labs(x="Frequency (cycles/hour)", y="Spectral density") + plot_theme
  ggsave(file.path(plot_dir, "missingness_periodogram.png"), p_spectrum, width=11, height=if (identical_masks) 5 else 10, dpi=300)
} else {
  warning("No periodogram curves available for the selected components.")
}

# ------------------------------------------------------------
# 12. Rolling-window missingness in the forecasting domain
# ------------------------------------------------------------
# Configurable model settings, not dataset dimensions.
train_window <- 1080L
step_hours <- 1L
H <- 12L
stopifnot(train_window > 0L, step_hours > 0L, H > 0L)
rolling_parts <- lapply(season_levels, function(ss) {
  x <- data_list[[ss]]
  if (n_distinct(x$time) < train_window + H) return(tibble())
  x %>% group_by(lat, lon) %>% group_modify(~ {
    d <- arrange(.x, time)
    N <- nrow(d)
    if (N < train_window + H) return(tibble())
    origins <- seq.int(train_window, N-H, by=step_hours)
    counts <- function(mask, start, end) { cs <- c(0, cumsum(mask)); cs[end+1L] - cs[start] }
    starts <- origins-train_window+1L
    mu <- counts(is.na(d$u), starts, origins)
    mv <- counts(is.na(d$v), starts, origins)
    mp <- counts(d$imputation == 1L, starts, origins)
    observed_test <- counts(d$imputation == 0L, origins+1L, origins+H)
    tibble(window_id=seq_along(origins), origin=d$time[origins], train_missing_u_pct=100*mu/train_window, train_missing_v_pct=100*mv/train_window, train_incomplete_pair_pct=100*mp/train_window, observed_test_pairs=observed_test, has_observed_test=observed_test > 0L, gm_no_impute_missingness_eligible=mu/train_window <= 0.5 & mv/train_window <= 0.5)
  }) %>% ungroup() %>% mutate(Season=factor(ss, levels=season_levels))
})
rolling <- bind_rows(rolling_parts)
if (nrow(rolling) > 0L) {
  rolling_summary <- rolling %>% group_by(Season, window_id, origin) %>% summarise(n_locations=n(), mean_missing_u_pct=mean(train_missing_u_pct), mean_missing_v_pct=mean(train_missing_v_pct), mean_incomplete_pair_pct=mean(train_incomplete_pair_pct), median_incomplete_pair_pct=median(train_incomplete_pair_pct), q25_incomplete_pair_pct=quantile(train_incomplete_pair_pct,0.25), q75_incomplete_pair_pct=quantile(train_incomplete_pair_pct,0.75), locations_with_observed_test=sum(has_observed_test), locations_gm_missingness_eligible=sum(gm_no_impute_missingness_eligible), locations_gm_missingness_and_test_eligible=sum(gm_no_impute_missingness_eligible & has_observed_test), observed_test_pairs=sum(observed_test_pairs), .groups="drop")
  write_csv(rolling_summary, file.path(table_dir, "rolling_window_missingness.csv"))
  # rolling_summary <- read_csv(file.path(table_dir, "rolling_window_missingness.csv"), col_types=cols(origin=col_datetime()), show_col_types=FALSE)
  p_rolling <- ggplot(rolling_summary, aes(window_id, median_incomplete_pair_pct)) + geom_ribbon(aes(ymin=q25_incomplete_pair_pct, ymax=q75_incomplete_pair_pct), fill="grey75") + geom_line(linewidth=0.7) + facet_wrap(~Season, nrow=1) + labs(x="Rolling window", y=if (identical_masks) "Training u and v missing (%)" else "Training incomplete (u, v) pairs (%)") + plot_theme
  ggsave(file.path(plot_dir, "rolling_window_missingness.png"), p_rolling, width=11, height=5, dpi=300)
} else warning("No rolling windows for the configured training length and horizon.")
# Eligibility above is based only on missingness and observed verification,
# not successful model fitting or finite predictions. Horizon-specific counts
# are handled by forecast_pair_availability.R.
cat("Missingness analysis completed. Identical u/v masks: ", identical_masks, "\n", sep="")
