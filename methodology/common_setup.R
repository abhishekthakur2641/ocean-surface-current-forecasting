# ============================================================
# COMMON SETUP FOR HF-RADAR ROLLING-WINDOW FORECASTING
# Shared by Methods 0-4 (GM, UV/MV - ARX/ARX-neighbor)
# ============================================================

# -------------------------- Libraries -------------------------
library(dplyr)
library(TideHarmonics)
library(glmnet)
library(readr)
library(stats)
library(fDMA)

# --------------------------- Settings -------------------------
# Use "hf_radar_summer_NA50.csv" for summer study period forecasting
DATA_FILE <- "hf_radar_winter_NA50.csv"

train_window <- 1080L
step_hours  <- 1L
H <- 12L

# Prediction interval settings
B <- 100L # Set B=0 for Point forecasts only; prediction intervals set to NA
pi_levels <- c(0.90, 0.95, 0.99)

# Harmonic constituents used for tidal adjustment
hc <- c("M2", "K1", "S2", "N2", "O1", "M4")

# Lag orders
p <- 48L   # own-location lags
r <- 48L   # neighbor lags

# Residual diagnostics
res_diag_lag <- 48L
res_ccf_lag  <- 48L
arch_lag <- 48L

SEED <- 2026L
set.seed(SEED)

# ============================================================
# HELPER FUNCTIONS
# ============================================================

# Lag a numeric series by k observations
lagm <- function(x, k) {
  c(rep(NA_real_, k), head(as.numeric(x), -k))
}

# ------------------------------------------------------------
# Identify available locations within a two-grid-step spatial
# neighborhood around the target point (up to 24 neighbors)
# ------------------------------------------------------------
find_nearest_coords <- function(lat, lon, n_per_axis=2L) {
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

# Maximum selected own and neighbor lags for a single-response LASSO.
get_max_lags <- function(fit, lambda) {
  coefs <- as.matrix(coef(fit, s=lambda))
  selected <- rownames(coefs)[coefs[, 1] != 0]
  
  get_max <- function(pattern) {
    vars <- grep(pattern, selected, value=TRUE)
    if (length(vars) == 0L) return(NA_integer_)
    max(as.integer(sub(".*_lag", "", vars)))
  }
  
  max_own_lag <- get_max("^own_[uv]_lag[0-9]+$")
  max_neigh_lag <- get_max("^neigh[0-9]+_[uv]_lag[0-9]+$")
  
  c(
    max_own_lag=max_own_lag,
    max_neigh_lag=max_neigh_lag
  )
}

# Maximum selected own and neighbor lags for each response in multivariate LASSO.
get_max_lags_mv <- function(fit, lambda) {
  coefs <- coef(fit, s=lambda)
  
  get_lags <- function(coef_mat) {
    selected <- rownames(coef_mat)[as.matrix(coef_mat)[, 1] != 0]
    
    get_max <- function(pattern) {
      vars <- grep(pattern, selected, value=TRUE)
      if (length(vars) == 0L) return(NA_integer_)
      max(as.integer(sub(".*_lag", "", vars)))
    }
    
    max_own_lag <- get_max("^own_[uv]_lag[0-9]+$")
    max_neigh_lag <- get_max("^neigh[0-9]+_[uv]_lag[0-9]+$")
    
    c(
      max_own_lag=max_own_lag,
      max_neigh_lag=max_neigh_lag
    )
  }
  
  lapply(coefs, get_lags)
}

# Maximum of available lags; return NA if all are missing.
max_lag <- function(...) {
  x <- c(...)
  if (all(is.na(x))) return(NA_integer_)
  max(x, na.rm=TRUE)
}

# ------------------------------------------------------------
# Ljung-Box / McLeod-Li-type test
# test = "LB": residuals
# test = "ML": squared residuals
# ------------------------------------------------------------
res_box_test <- function(res, test=c("LB", "ML"), lag=res_diag_lag) {
  test <- match.arg(test)
  res <- res[is.finite(res)]

  if (length(res) < 2L) return(NA_real_)

  x <- if (test == "LB") res else res^2

  stats::Box.test(
    x,
    lag=min(lag, length(x)-1L),
    type="Ljung-Box"
  )$p.value
}

# ------------------------------------------------------------
# Engle's ARCH-LM test
# H0: no ARCH effect up to the specified lag
# Returns the p-value
# ------------------------------------------------------------
arch_test <- function(res, lag=arch_lag) {
  
  res <- res[is.finite(res)]
  
  if (length(res) <= lag + 1L) {
    return(NA_real_)
  }
  
  fDMA::archtest(
    ts=as.numeric(res),
    lag=lag
  )$p.value
}

# ------------------------------------------------------------
# Construct empirical prediction intervals from bootstrap paths
# for multiple confidence levels
# ------------------------------------------------------------
bootstrap_intervals <- function(boot_u, boot_v,
                                levels = pi_levels) {
  
  # Validate bootstrap matrices
  if (!is.matrix(boot_u) || !is.matrix(boot_v)) {
    stop("boot_u and boot_v must be matrices.")
  }
  
  if (!identical(dim(boot_u), dim(boot_v))) {
    stop("boot_u and boot_v must have identical dimensions.")
  }
  
  # Validate requested interval levels
  if (length(levels) == 0L ||
      any(!is.finite(levels)) ||
      any(levels <= 0 | levels >= 1)) {
    stop("All prediction interval levels must be between 0 and 1.")
  }
  
  out <- list()
  
  for (lev in levels) {
    
    alpha <- (1 - lev) / 2
    
    tag <- sprintf("%02d", round(100 * lev))
    
    out[[paste0("lower_u_", tag)]] <-
      apply(
        boot_u, 2, stats::quantile,
        probs = alpha,
        na.rm = TRUE,
        names = FALSE
      )
    
    out[[paste0("upper_u_", tag)]] <-
      apply(
        boot_u, 2, stats::quantile,
        probs = 1 - alpha,
        na.rm = TRUE,
        names = FALSE
      )
    
    out[[paste0("lower_v_", tag)]] <-
      apply(
        boot_v, 2, stats::quantile,
        probs = alpha,
        na.rm = TRUE,
        names = FALSE
      )
    
    out[[paste0("upper_v_", tag)]] <-
      apply(
        boot_v, 2, stats::quantile,
        probs = 1 - alpha,
        na.rm = TRUE,
        names = FALSE
      )
  }
  
  out
}

# ============================================================
# READ AND PREPARE DATA
# ============================================================

# Run from the HPC directory containing DATA_FILE,
# or replace DATA_FILE above with the full HPC path.
df <- readr::read_csv(
  DATA_FILE,
  col_select=c(lat, lon, time, u, v, imputation),
  show_col_types=FALSE
)

# Assign one unique loc_id to every unique spatial coordinate
all_loc <- df %>%
  dplyr::distinct(lat, lon) %>%
  dplyr::arrange(lat, lon) %>%
  dplyr::mutate(loc_id=paste0("loc", dplyr::row_number())) %>%
  dplyr::select(loc_id, lat, lon)

# Add loc_id to every row of the main data
df <- df %>%
  dplyr::left_join(all_loc, by=c("lat", "lon")) %>%
  dplyr::relocate(loc_id, .before=dplyr::everything())

# Retrieve one complete time series by row number in all_loc
get_series <- function(i) {
  df %>%
    dplyr::filter(loc_id == all_loc$loc_id[i]) %>%
    dplyr::arrange(time) %>%
    dplyr::select(time, u, v, imputation)
}

cat("Common setup loaded successfully.\n")
cat("Number of spatial locations:", nrow(all_loc), "\n")
