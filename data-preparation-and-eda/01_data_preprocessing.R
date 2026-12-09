library(R.matlab)
library(dplyr)
library(tidyr)
library(lubridate)
library(readr)
library(stringr)
library(ggplot2)
library(maps)
library(TideHarmonics)

# ============================================================
# 1. READ ORIGINAL MAT FILE
# ============================================================

mat_data <- readMat("CODAR_EASTCOAST_2025.mat")

names(mat_data)

# Check dimensions
dim(mat_data$u)
dim(mat_data$v)
dim(mat_data$uerr)
dim(mat_data$verr)

length(mat_data$time)
length(mat_data$lat)
length(mat_data$lon)


# ============================================================
# 2. EXTRACT COORDINATES AND CONVERT TIME
# ============================================================

lat <- as.numeric(mat_data$lat)
lon <- as.numeric(mat_data$lon)

mat_time <- as.numeric(mat_data$time)

# MATLAB datenum -> POSIXct
time <- as.POSIXct(
  (mat_time - 719529) * 86400,
  origin = "1970-01-01",
  tz = "UTC"
)

# Round timestamps to nearest hour
time <- round_date(time, unit = "hour")

# ============================================================
# 3. RESOLVE DUPLICATE TIMESTAMPS
# ============================================================

# Start by keeping every original time slice
keep_time_idx <- rep(TRUE, length(time))

# Find timestamps occurring more than once
duplicate_times <- unique(time[duplicated(time)])

if (length(duplicate_times) > 0) {
  
  cat(
    "\nDuplicate timestamps detected:",
    length(duplicate_times),
    "\n"
  )
  
  for (d in seq_along(duplicate_times)) {
    
    # Preserve POSIXct class
    tt <- duplicate_times[d]
    
    # Original MAT indices having this timestamp
    idx_dup <- which(time == tt)
    
    # Number of grid cells where both u and v are available
    n_valid <- sapply(
      idx_dup,
      function(i) {
        sum(
          is.finite(mat_data$u[i, , ]) &
            is.finite(mat_data$v[i, , ])
        )
      }
    )
    
    # Keep the duplicate slice with greatest spatial coverage
    best_idx <- idx_dup[which.max(n_valid)]
    
    # Remove all other slices for this timestamp
    remove_idx <- setdiff(idx_dup, best_idx)
    
    keep_time_idx[remove_idx] <- FALSE
    
    cat(
      "Time:",
      format(tt, "%Y-%m-%d %H:%M:%S"),
      "| indices:",
      paste(idx_dup, collapse = ", "),
      "| valid pairs:",
      paste(n_valid, collapse = ", "),
      "| keeping:",
      best_idx,
      "\n"
    )
  }
  
} else {
  
  cat("\nNo duplicate timestamps detected.\n")
}

cat(
  "Original time slices:", length(time), "\n",
  "Retained time slices:", sum(keep_time_idx), "\n",
  "Removed duplicate slices:", sum(!keep_time_idx), "\n"
)

# Verify that retained timestamps are now unique
if (anyDuplicated(time[keep_time_idx])) {
  stop("Duplicate timestamps remain after duplicate resolution.")
}

cat(
  "Unique retained timestamps:",
  length(unique(time[keep_time_idx])),
  "\n"
)


# ============================================================
# 4. CREATE FULL LONG-FORM CSV FROM ORIGINAL MAT FILE
# ============================================================

# Keep cells where at least one of u or v is available
keep <- !(is.nan(mat_data$u) & is.nan(mat_data$v))

# Remove source time slices rejected during duplicate resolution
keep[!keep_time_idx, , ] <- FALSE

# Get time-lat-lon array indices
idx <- which(
  keep,
  arr.ind = TRUE
)

# Create long-format dataset
data <- data.frame(
  time = time[idx[, 1]],
  lat  = lat[idx[, 2]],
  lon  = lon[idx[, 3]],
  u    = mat_data$u[keep],
  v    = mat_data$v[keep]
)

# Save full CSV
write_csv(
  data,
  "hf_radar_ver2_full_export.csv"
)
# data <- read_csv("hf_radar_ver2_full_export.csv", show_col_types=FALSE)

cat("\nFull CSV saved.\n")
cat("Rows:", nrow(data), "\n")
cat("Unique times:", n_distinct(data$time), "\n")
cat(
  "Unique locations:",
  nrow(distinct(data, lat, lon)),
  "\n"
)

# ------------------------------------------------------------
# Figure 1: HFR study area and observational locations
# ------------------------------------------------------------

# Unique HFR locations in the original dataset
study_locations <- data %>%
  distinct(lat, lon)

range(data$lat)
range(data$lon)
range(data$time)

cat("Number of spatial locations:", nrow(study_locations), "\n")


# World map
world_map <- map_data("world")


# Geographic limits with a small margin
lon_limits <- range(
  study_locations$lon,
  na.rm = TRUE
) + c(-0.5, 0.5)

lat_limits <- range(
  study_locations$lat,
  na.rm = TRUE
) + c(-0.5, 0.5)


# Study-area map
p_study_area <- ggplot() +
  
  geom_polygon(
    data = world_map,
    aes(
      x = long,
      y = lat,
      group = group
    ),
    fill = "grey90",
    color = "grey40",
    linewidth = 0.3
  ) +
  
  geom_point(
    data = study_locations,
    aes(
      x = lon,
      y = lat
    ),
    size = 0.45,
    alpha = 0.8
  ) +
  
  coord_quickmap(
    xlim = lon_limits,
    ylim = lat_limits,
    expand = FALSE
  ) +
  
  labs(
    x = "Longitude",
    y = "Latitude"
  ) +
  
  theme_minimal(
    base_size = 12
  ) +
  
  theme(
    panel.grid.minor = element_blank(),
    axis.title = element_text(
      face = "bold"
    )
  )


p_study_area

plot_dir <- "data_preprocessing"
dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

ggsave(
  file.path(plot_dir, "hfr_study_area.png"),
  p_study_area,
  width = 8,
  height = 6,
  dpi = 300
)

# ============================================================
# 5. CLEAN FULL DATASET
# ============================================================

# Fix timestamps that contain only the date
data <- data %>%
  mutate(
    time = if_else(
      str_detect(time, "^\\d{4}-\\d{2}-\\d{2}$"),
      paste0(time, " 00:00:00"),
      as.character(time)
    )
  )

# Parse time
data <- data %>%
  mutate(
    time = ymd_hms(time, quiet = TRUE, tz = "UTC"),
    date = as.Date(time),
    hour = hour(time)
  )

# Check timestamps
sum(is.na(data$time))


# Remove locations with 100% missing u or v over the full raw dataset
data <- data %>%
  group_by(lat, lon) %>%
  filter(
    mean(is.na(u)) < 1,
    mean(is.na(v)) < 1
  ) %>%
  ungroup()

# Remove completely empty columns
data <- data %>%
  select(where(~ !all(is.na(.))))

# Remove rows where u and v measurements are missing
data <- data %>%
  filter(
    !(
      is.na(u) &
        is.na(v)
    )
  )

# ============================================================
# 6. DEFINE SEASONAL PERIODS
# ============================================================

winter_start <- ymd_hms("2025-01-25 01:00:00", tz = "UTC")
winter_end   <- ymd_hms("2025-03-31 23:00:00", tz = "UTC")

summer_start <- ymd_hms("2025-05-25 01:00:00", tz = "UTC")
summer_end   <- ymd_hms("2025-07-29 23:00:00", tz = "UTC")

# ============================================================
# 7. EXTRACT WINTER AND SUMMER FROM FULL DATA
# ============================================================

winter_raw <- data %>%
  filter(
    time >= winter_start,
    time <= winter_end
  )

summer_raw <- data %>%
  filter(
    time >= summer_start,
    time <= summer_end
  )

n_distinct(winter_raw$time)
n_distinct(summer_raw$time)

# ============================================================
# 8. FUNCTION TO CREATE NA100
# ============================================================

create_NA100 <- function(season_data, start_time, end_time) {
  
  # Spatial grid based only on locations available in this season
  latlon_grid <- season_data %>%
    distinct(lat, lon)
  
  # Complete hourly sequence for the selected seasonal interval
  full_time_seq <- tibble(
    time = seq(
      from = start_time,
      to = end_time,
      by = "hour"
    )
  ) %>%
    mutate(
      date = as.Date(time),
      hour = hour(time)
    )
  
  # Complete location x time grid
  full_grid <- crossing(
    latlon_grid,
    full_time_seq
  )
  
  # Add observed data
  out <- full_grid %>%
    left_join(
      season_data,
      by = c("lat", "lon", "time", "date", "hour")
    ) %>%
    mutate(
      imputation = if_else(
        is.na(u) | is.na(v),
        1L,
        0L
      )
    )
  
  # Remove locations with no u or no v observations
  out <- out %>%
    group_by(lat, lon) %>%
    filter(
      mean(is.na(u)) < 1,
      mean(is.na(v)) < 1
    ) %>%
    ungroup()
  
  out
}

# ============================================================
# 9. NA100
# ============================================================

winter_NA100 <- create_NA100(
  winter_raw,
  winter_start,
  winter_end
)

summer_NA100 <- create_NA100(
  summer_raw,
  summer_start,
  summer_end
)

write_csv(
  winter_NA100,
  "hf_radar_winter_NA100.csv"
)
# winter_NA100 <- read_csv("hf_radar_winter_NA100.csv", col_types=cols(time=col_datetime(), date=col_date(), hour=col_integer(), imputation=col_integer()), show_col_types=FALSE)

write_csv(
  summer_NA100,
  "hf_radar_summer_NA100.csv"
)
# summer_NA100 <- read_csv("hf_radar_summer_NA100.csv", col_types=cols(time=col_datetime(), date=col_date(), hour=col_integer(), imputation=col_integer()), show_col_types=FALSE)

n_winter_times <- length(seq(winter_start, winter_end, by="hour"))
n_summer_times <- length(seq(summer_start, summer_end, by="hour"))
stopifnot(n_distinct(winter_NA100$time) == n_winter_times, n_distinct(summer_NA100$time) == n_summer_times)

# ============================================================
# 10. NA50
# ============================================================

winter_NA50 <- winter_NA100 %>%
  group_by(lat, lon) %>%
  filter(
    mean(is.na(u)) < 0.5,
    mean(is.na(v)) < 0.5
  ) %>%
  ungroup()

summer_NA50 <- summer_NA100 %>%
  group_by(lat, lon) %>%
  filter(
    mean(is.na(u)) < 0.5,
    mean(is.na(v)) < 0.5
  ) %>%
  ungroup()

sum(is.na(winter_NA50$u))
sum(is.na(winter_NA50$v))
sum(is.na(summer_NA50$u))
sum(is.na(summer_NA50$v))

# ============================================================
# 11. COMMON LOCATIONS BEFORE IMPUTATION
# ============================================================
common_locations <- inner_join(distinct(winter_NA50, lat, lon), distinct(summer_NA50, lat, lon), by=c("lat", "lon")) %>% arrange(lat, lon)
n_common_locations <- nrow(common_locations)
stopifnot(n_common_locations > 0L, !anyDuplicated(common_locations))
write_csv(common_locations, "common_locations_winter_summer.csv")
# common_locations <- read_csv("common_locations_winter_summer.csv", show_col_types=FALSE)
winter_NA50_common <- semi_join(winter_NA50, common_locations, by=c("lat", "lon")) %>% arrange(lat, lon, time)
summer_NA50_common <- semi_join(summer_NA50, common_locations, by=c("lat", "lon")) %>% arrange(lat, lon, time)
stopifnot(nrow(winter_NA50_common) == n_common_locations * n_distinct(winter_NA100$time), nrow(summer_NA50_common) == n_common_locations * n_distinct(summer_NA100$time))
write_csv(winter_NA50_common, "hf_radar_winter_NA50.csv")
# winter_NA50_common <- read_csv("hf_radar_winter_NA50.csv", col_types=cols(time=col_datetime(), date=col_date(), hour=col_integer(), imputation=col_integer()), show_col_types=FALSE)
write_csv(summer_NA50_common, "hf_radar_summer_NA50.csv")
# summer_NA50_common <- read_csv("hf_radar_summer_NA50.csv", col_types=cols(time=col_datetime(), date=col_date(), hour=col_integer(), imputation=col_integer()), show_col_types=FALSE)

# ============================================================
# 12. FORECASTING IMPUTATION HELPERS (common_setup.R)
# ============================================================
# Only adaptation: pass df explicitly to find_nearest_coords.
find_nearest_coords <- function(lat, lon, df, n_per_axis=2L) {
  lat_vals <- sort(unique(df$lat))
  lon_vals <- sort(unique(df$lon))

  next_n <- function(vals, x, n) head(vals[vals > x], n)
  prev_n <- function(vals, x, n) head(rev(vals[vals < x]), n)

  north_lat <- next_n(lat_vals, lat, n_per_axis)
  south_lat <- prev_n(lat_vals, lat, n_per_axis)
  east_lon  <- next_n(lon_vals, lon, n_per_axis)
  west_lon  <- prev_n(lon_vals, lon, n_per_axis)

  dplyr::bind_rows(
    expand.grid(lat=north_lat, lon=lon),
    expand.grid(lat=south_lat, lon=lon),
    expand.grid(lat=lat, lon=east_lon),
    expand.grid(lat=lat, lon=west_lon),
    expand.grid(lat=north_lat, lon=east_lon),
    expand.grid(lat=north_lat, lon=west_lon),
    expand.grid(lat=south_lat, lon=east_lon),
    expand.grid(lat=south_lat, lon=west_lon)
  ) %>%
    dplyr::distinct()
}

# ------------------------------------------------------------
# Impute missing u and v using spatial neighbor means with uniform noise,
# followed by temporal mean fallback, using training-window data only.
# ------------------------------------------------------------
impute_window <- function(dat_train, neighbors, df, noise_frac=0.1) {
  
  out <- dat_train
  
  # Restore original missing values if input was previously imputed
  # observed <- !is.na(out$imputation) & out$imputation == 0
  # out$u[!observed] <- NA_real_
  # out$v[!observed] <- NA_real_
  
  # Extract neighboring observations from the current training window
  neigh_data <- df %>%
    dplyr::semi_join(neighbors, by=c("lat", "lon")) %>%
    dplyr::filter(time %in% dat_train$time) %>%
    dplyr::mutate(
      u=ifelse(!is.na(imputation) & imputation==0, u, NA_real_),
      v=ifelse(!is.na(imputation) & imputation==0, v, NA_real_)
    )
  
  # Spatial means at each training timestamp
  neigh_means <- neigh_data %>%
    dplyr::group_by(time) %>%
    dplyr::summarise(
      u_mean=mean(u, na.rm=TRUE),
      v_mean=mean(v, na.rm=TRUE),
      .groups="drop"
    ) %>%
    dplyr::mutate(
      u_mean=ifelse(is.nan(u_mean), NA_real_, u_mean),
      v_mean=ifelse(is.nan(v_mean), NA_real_, v_mean)
    )
  
  out <- dplyr::left_join(out, neigh_means, by="time")
  
  # Target standard deviations estimated from current training window
  u_sd <- sd(out$u, na.rm=TRUE)
  v_sd <- sd(out$v, na.rm=TRUE)
  
  # Spatial imputation with uniform noise
  miss_u <- which(is.na(out$u) & !is.na(out$u_mean))
  miss_v <- which(is.na(out$v) & !is.na(out$v_mean))
  
  if (length(miss_u) > 0L && is.finite(u_sd)) {
    out$u[miss_u] <- out$u_mean[miss_u] +
      runif(length(miss_u), min=-noise_frac*u_sd, max=noise_frac*u_sd)
  }
  
  if (length(miss_v) > 0L && is.finite(v_sd)) {
    out$v[miss_v] <- out$v_mean[miss_v] +
      runif(length(miss_v), min=-noise_frac*v_sd, max=noise_frac*v_sd)
  }
  
  out <- dplyr::select(out, -u_mean, -v_mean)
  
  # Temporal fallback using current training-window statistics
  u_mean <- mean(out$u, na.rm=TRUE)
  v_mean <- mean(out$v, na.rm=TRUE)
  
  u_sd <- sd(out$u, na.rm=TRUE)
  v_sd <- sd(out$v, na.rm=TRUE)
  
  miss_u <- which(is.na(out$u))
  miss_v <- which(is.na(out$v))
  
  if (length(miss_u) > 0L && is.finite(u_mean) && is.finite(u_sd)) {
    out$u[miss_u] <- u_mean +
      runif(length(miss_u), min=-noise_frac*u_sd, max=noise_frac*u_sd)
  }
  
  if (length(miss_v) > 0L && is.finite(v_mean) && is.finite(v_sd)) {
    out$v[miss_v] <- v_mean +
      runif(length(miss_v), min=-noise_frac*v_sd, max=noise_frac*v_sd)
  }
  
  out
}


# ============================================================
# 13. FULL-SEASON DESCRIPTIVE IMPUTATION
# ============================================================
# The entire season is treated as one window (w=1), for EDA only.
# Never use these completed series as rolling forecasting inputs.
impute_season <- function(df, season) {
  locs <- distinct(df, lat, lon) %>% arrange(lat, lon)
  n_locations <- nrow(locs)
  expected_times <- seq(min(df$time), max(df$time), by="hour")
  n_times <- length(expected_times)
  stopifnot(n_locations > 0L, n_times > 0L, nrow(df) == n_locations * n_times, !anyDuplicated(df[c("lat", "lon", "time")]), !anyNA(df$time))
  parts <- vector("list", nrow(locs))
  for (i in seq_len(nrow(locs))) {
    dat <- df %>% filter(lat == locs$lat[i], lon == locs$lon[i]) %>% arrange(time)
    stopifnot(nrow(dat) == n_times, all(dat$time == expected_times), all(dat$imputation == as.integer(is.na(dat$u) | is.na(dat$v))))
    neighbors <- find_nearest_coords(locs$lat[i], locs$lon[i], df=df)
    set.seed(as.integer(1 + ((as.double(i) * 100000 + 1) %% 2147483646)))
    out <- impute_window(dat_train=dat, neighbors=neighbors, df=df, noise_frac=0.1)
    stopifnot(all(is.finite(out$u)), all(is.finite(out$v)), identical(out$time, dat$time), identical(out$imputation, dat$imputation), all(out$u[!is.na(dat$u)] == dat$u[!is.na(dat$u)]), all(out$v[!is.na(dat$v)] == dat$v[!is.na(dat$v)]))
    parts[[i]] <- out
    if (i %% 100L == 0L || i == nrow(locs)) cat(season, "imputation:", i, "/", nrow(locs), "\n")
  }
  bind_rows(parts)
}
winter_Imp50 <- impute_season(winter_NA50_common, "Winter")
summer_Imp50 <- impute_season(summer_NA50_common, "Summer")
write_csv(winter_Imp50, "hf_radar_winter_Imp50.csv")
# winter_Imp50 <- read_csv("hf_radar_winter_Imp50.csv", col_types=cols(time=col_datetime(), date=col_date(), hour=col_integer(), imputation=col_integer()), show_col_types=FALSE)
write_csv(summer_Imp50, "hf_radar_summer_Imp50.csv")
# summer_Imp50 <- read_csv("hf_radar_summer_Imp50.csv", col_types=cols(time=col_datetime(), date=col_date(), hour=col_integer(), imputation=col_integer()), show_col_types=FALSE)

# ============================================================
# 14. FULL-SEASON TIDAL ADJUSTMENT (METHOD 1)
# ============================================================
hc <- c("M2", "K1", "S2", "N2", "O1", "M4")
adjust_season <- function(df, season) {
  locs <- distinct(df, lat, lon) %>% arrange(lat, lon)
  parts <- vector("list", nrow(locs))
  for (i in seq_len(nrow(locs))) {
    dat <- df %>% filter(lat == locs$lat[i], lon == locs$lon[i]) %>% arrange(time)
    fit_u <- TideHarmonics::ftide(dat$u, dat$time, hcn=hc, nodal=FALSE)
    fit_v <- TideHarmonics::ftide(dat$v, dat$time, hcn=hc, nodal=FALSE)
    tide_u <- as.numeric(predict(fit_u, from=min(dat$time), to=max(dat$time), by=1, msl=FALSE))
    tide_v <- as.numeric(predict(fit_v, from=min(dat$time), to=max(dat$time), by=1, msl=FALSE))
    stopifnot(length(tide_u) == nrow(dat), length(tide_v) == nrow(dat), all(is.finite(tide_u)), all(is.finite(tide_v)))
    out <- dat
    out$u <- dat$u - tide_u
    out$v <- dat$v - tide_v
    stopifnot(all(is.finite(out$u)), all(is.finite(out$v)))
    # Keep the same schema as Imp50; u and v now denote adjusted velocities.
    parts[[i]] <- out
    if (i %% 100L == 0L || i == nrow(locs)) cat(season, "tidal adjustment:", i, "/", nrow(locs), "\n")
  }
  bind_rows(parts)
}
winter_ImpTidalAdj50 <- adjust_season(winter_Imp50, "Winter")
summer_ImpTidalAdj50 <- adjust_season(summer_Imp50, "Summer")
write_csv(winter_ImpTidalAdj50, "hf_radar_winter_ImpTidalAdj50.csv")
# winter_ImpTidalAdj50 <- read_csv("hf_radar_winter_ImpTidalAdj50.csv", col_types=cols(time=col_datetime(), date=col_date(), hour=col_integer(), imputation=col_integer()), show_col_types=FALSE)
write_csv(summer_ImpTidalAdj50, "hf_radar_summer_ImpTidalAdj50.csv")
# summer_ImpTidalAdj50 <- read_csv("hf_radar_summer_ImpTidalAdj50.csv", col_types=cols(time=col_datetime(), date=col_date(), hour=col_integer(), imputation=col_integer()), show_col_types=FALSE)

# ============================================================
# 15. VERIFY DESCRIPTIVE DATASETS
# ============================================================
verify_completed <- function(dat, reference) {
  stopifnot(nrow(dat) == nrow(reference), all(is.finite(dat$u)), all(is.finite(dat$v)), !anyDuplicated(dat[c("lat", "lon", "time")]))
  stopifnot(all(dat$lat == reference$lat), all(dat$lon == reference$lon), all(dat$time == reference$time), all(dat$imputation == reference$imputation))
}
verify_completed(winter_Imp50, winter_NA50_common)
verify_completed(summer_Imp50, summer_NA50_common)
verify_completed(winter_ImpTidalAdj50, winter_NA50_common)
verify_completed(summer_ImpTidalAdj50, summer_NA50_common)
cat("Completed descriptive datasets verified.\n")
