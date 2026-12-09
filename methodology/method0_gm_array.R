# ============================================================
# METHOD 0: GAUSS-MARKOV WITHOUT IMPUTATION -- COMPARABLE WITH AUTOREGRESSIVE MODELS + GAUSS-MARKOV PI
# R ONLY DRIVER: NO MODIFICATIONS TO EXISTING MATLAB FILES
# ============================================================
# Requires the UNMODIFIED files in the current working directory:
#   method0_gm.m, GMforecast.m, CovWithNaN.m,
#   harmn_v4.m, harmnsyn_v3.m, MYdetrend.m
# Requires common_setup.R and MATLAB executable on PATH.
#
# HOW IT WORKS:
#   * R handles location/window loops; no imputation is performed.
#   * Each SLURM task processes its assigned location(s) sequentially.
#   * One MATLAB call per location: each rolling training window is a
#     synthetic grid location in a temporary MATLAB input dataset.
#   * A temporary copy of method0_gm.m exposes conditional forecast
#     variances already computed by the unchanged GMforecast.m.
#     The original MATLAB source files are never modified.
#   * Each synthetic series has exactly 1080 raw training hours (missing values retained) plus
#     12 DUMMY future hours, so MATLAB generates precisely ONE forecast
#     per synthetic location. Dummy future values are NOT used to fit GM.
#   * R calculates model-based Gaussian 90/95/99% prediction intervals,
#     and maps forecasts back to the actual forecast origins/test data and
#     writes the autoregressive-model-style hourly CSV.
# ============================================================

source("common_setup.R")
library(R.matlab)

# ------------------------------------------------------------------
# Array/worker configuration -- same location assignment as the autoregressive models
# ------------------------------------------------------------------
task_id <- suppressWarnings(as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", "NA")))
n_tasks <- suppressWarnings(as.integer(Sys.getenv("GM_N_TASKS", "2320")))
if (is.na(task_id) || is.na(n_tasks) || n_tasks < 1L ||
    task_id < 1L || task_id > n_tasks) {
  stop("Set SLURM_ARRAY_TASK_ID in 1:GM_N_TASKS (default 1:2320).")
}

# No R window-level parallel workers or MATLAB sub-batches.
# GM_MAX_WINDOWS=0 means process every available rolling window.
max_windows <- suppressWarnings(as.integer(Sys.getenv("GM_MAX_WINDOWS", "0")))
if (is.na(max_windows) || max_windows < 0L) stop("Invalid GM_MAX_WINDOWS")

# IMPORTANT: Original method0_gm.m has hard-coded Nauto=Ntide=1079,
# nfore=12, and first origin at hour 1080. Matching it exactly requires
# the 1080-hour autoregressive-model training window (not a different window length).
if (train_window != 1080L || H != 12L) {
  stop("Unmodified method0_gm.m requires train_window=1080 and H=12; ",
       "got ", train_window, " and ", H)
}

Sys.setenv(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
           MKL_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")

location_indices <- seq_len(nrow(all_loc))
my_locations <- location_indices[
  ((location_indices - 1L) %% n_tasks) + 1L == task_id
]
if (task_id == 1L) readr::write_csv(all_loc, "all_locations.csv")

# Use the original MATLAB helper path, but execute an instrumented driver
# from its own temporary directory for each assigned location.
original_matlab_dir <- normalizePath(getwd(), winslash="/", mustWork=TRUE)
required_mfiles <- c("method0_gm.m", "GMforecast.m", "CovWithNaN.m",
                     "harmn_v4.m", "harmnsyn_v3.m", "MYdetrend.m")
missing_mfiles <- required_mfiles[
  !file.exists(file.path(original_matlab_dir, required_mfiles))]
if (length(missing_mfiles)) {
  stop("Missing original MATLAB files: ", paste(missing_mfiles, collapse=", "))
}


# ------------------------------------------------------------------
# EXPOSE GMforecast's existing conditional variance WITHOUT editing
# the user's MATLAB source files. Only a per-batch temporary copy of
# method0_gm.m is instrumented; GMforecast.m and all helpers remain
# exactly as supplied. Numerical estimation and forecast equations
# are unchanged.
# ------------------------------------------------------------------
write_gm_driver_with_variance <- function(source_path, destination_path) {
  code <- paste(readLines(source_path, warn=FALSE), collapse="\n")
  replace_exact <- function(old, new) {
    occurrences <- lengths(regmatches(code, gregexpr(old, code, fixed=TRUE)))
    if (occurrences != 1L) {
      stop("Cannot instrument existing MATLAB driver: expected one match for: ", old,
           "; found ", occurrences)
    }
    code <<- sub(old, new, code, fixed=TRUE)
  }
  replace_exact("errvGM  = cell(1,nLoc);",
                paste0("errvGM  = cell(1,nLoc);\n",
                       "predvaruGM = cell(1,nLoc);\n",
                       "predvarvGM = cell(1,nLoc);"))
  replace_exact("    errvGM{ipp}  = nan(nWindows, nfore+1);",
                paste0("    errvGM{ipp}  = nan(nWindows, nfore+1);\n",
                       "    predvaruGM{ipp} = nan(nWindows, nfore+1);\n",
                       "    predvarvGM{ipp} = nan(nWindows, nfore+1);"))
  replace_exact("[ufr,uerr] = GM_fcst(", "[ufr,uerr,uvar] = GM_fcst(")
  replace_exact("[vfr,verr] = GM_fcst(", "[vfr,verr,vvar] = GM_fcst(")
  replace_exact("                erruGM{ipp}(row,:)  = uerr(:)';",
                paste0("                erruGM{ipp}(row,:)  = uerr(:)';\n",
                       "                predvaruGM{ipp}(row,:) = uvar(:)';"))
  replace_exact("                errvGM{ipp}(row,:)  = verr(:)';",
                paste0("                errvGM{ipp}(row,:)  = verr(:)';\n",
                       "                predvarvGM{ipp}(row,:) = vvar(:)';"))
  replace_exact("    'erruGM','errvGM', ...",
                "    'erruGM','errvGM', 'predvaruGM','predvarvGM', ...")
  replace_exact("function [ugm,uerr] = GM_fcst(",
                "function [ugm,uerr,upredvar] = GM_fcst(")
  replace_exact("    [x,~,~] = GMforecast( ...",
                "    [x,P,~] = GMforecast( ...")
  replace_exact("    ugm = x + utprd;",
                paste0("    ugm = x + utprd;\n",
                       "    upredvar = P(end-Nfore:end);"))
  writeLines(code, destination_path, useBytes=TRUE)
  invisible(destination_path)
}

# ============================================================
# Run GM in MATLAB using a temporary copy exposing forecast variance
# ============================================================
run_original_gm_batch <- function(prepared, matlab_dir) {
  m <- length(prepared)
  if (m == 0L) return(list(u=matrix(numeric(), 0, H),
                           v=matrix(numeric(), 0, H)))
  
  # Synthetic dimensions: time x 1 latitude x m longitudes.
  # MATLAB's unchanged driver extracts u(:,1,k) and v(:,1,k).
  n_time <- train_window + H
  u_arr <- array(0, dim=c(n_time, 1L, m))
  v_arr <- array(0, dim=c(n_time, 1L, m))
  for (j in seq_len(m)) {
    stopifnot(length(prepared[[j]]$u_train) == train_window,
              length(prepared[[j]]$v_train) == train_window)
    u_arr[seq_len(train_window), 1L, j] <- prepared[[j]]$u_train
    v_arr[seq_len(train_window), 1L, j] <- prepared[[j]]$v_train
  }
  
  # IMPORTANT: Forecast samples contain placeholders, NEVER actual tests.
  # Existing GM_fcst uses utst/vtst only to calculate post-forecast errors;
  # foreuGM/forevGM predictions come exclusively from historical samples.
  # Relative hourly spacing is what the existing MATLAB GM model uses.
  matlab_datenum <- as.numeric(as.POSIXct("2025-01-01 00:00:00", tz="UTC")) /
    86400 + 719529 + (seq_len(n_time)-1L) / 24
  
  # Prefer node-local scratch if configured, otherwise standard tempdir().
  scratch <- Sys.getenv("SLURM_TMPDIR", "")
  if (!nzchar(scratch) || !dir.exists(scratch)) scratch <- tempdir()
  work <- tempfile("method0_gm_", tmpdir=scratch)
  if (!dir.create(work, recursive=TRUE, showWarnings=FALSE)) {
    stop("Cannot create MATLAB batch directory: ", work)
  }
  keep_temp <- identical(Sys.getenv("GM_KEEP_TEMP", "0"), "1")
  if (!keep_temp) on.exit(unlink(work, recursive=TRUE, force=TRUE), add=TRUE)
  
  # The original MATLAB driver requires these EXACT filenames.
  R.matlab::writeMat(
    con=file.path(work, "GM_temporary_training_data.mat"),
    u=u_arr, v=v_arr, time=as.numeric(matlab_datenum),
    lat=0, lon=as.numeric(seq_len(m))
  )
  readr::write_csv(
    data.frame(loc_id=sprintf("synthetic_%05d", seq_len(m)),
               lat=rep(0, m), lon=seq_len(m)),
    file.path(work, "GM_temporary_locations.csv")
  )
  
  # Instrument ONLY a temporary copy; never overwrite original .m files.
  write_gm_driver_with_variance(
    file.path(matlab_dir, "method0_gm.m"),
    file.path(work, "method0_gm.m")
  )
  
  # MATLAB cd() is inside MATLAB, not R: safe for simultaneous futures.
  matlab_literal <- function(x) paste0("'", gsub("'", "''", x, fixed=TRUE), "'")
  command <- sprintf("addpath(%s); cd(%s); method0_gm(1)",
                     matlab_literal(matlab_dir),
                     matlab_literal(normalizePath(work, winslash="/")))
  matlab_start <- proc.time()[["elapsed"]]
  output <- suppressWarnings(system2(
    "matlab", args=c("-singleCompThread", "-batch", shQuote(command)),
    stdout=TRUE, stderr=TRUE
  ))
  cat(sprintf("MATLAB call completed: %d synthetic windows, %.2f seconds\n",
              m, proc.time()[["elapsed"]] - matlab_start))
  flush.console()
  status <- attr(output, "status")
  if (is.null(status)) status <- 0L
  output_path <- file.path(work, "GM_temporary_forecasts.mat")
  if (status != 0L || !file.exists(output_path)) {
    stop("Unmodified MATLAB GM run failed (exit ", status, ").\n",
         paste(tail(output, 45L), collapse="\n"),
         "\nTemporary working directory: ", work)
  }
  
  gm <- R.matlab::readMat(output_path)
  used <- as.integer(gm$gm.location.index)
  if (length(used) != m || !identical(sort(used), seq_len(m))) {
    stop("MATLAB dropped/reordered a synthetic window unexpectedly. ",
         "Expected ", m, " retained; got ", paste(used, collapse=","))
  }
  
  # The original MATLAB foreuGM/forevGM cells hold 1 x 13 matrices:
  # column 1 = horizon 0; columns 2:13 = horizon 1:12.
  forecast_cells <- function(cells, label) {
    if (length(cells) != m) {
      stop(label, ": expected ", m, " MATLAB cells, got ", length(cells))
    }
    ans <- matrix(NA_real_, nrow=m, ncol=H)
    for (j in seq_len(m)) {
      value <- cells[[j]]
      while (is.list(value) && length(value) == 1L) value <- value[[1L]]
      vals <- as.numeric(value)
      if (length(vals) != H+1L) {
        stop(label, " synthetic window ", j,
             ": expected 13 horizons, got ", length(vals))
      }
      ans[used[j], ] <- vals[2:(H+1L)]
    }
    ans
  }
  
  list(u=forecast_cells(gm$foreuGM, "u"),
       v=forecast_cells(gm$forevGM, "v"),
       var_u=forecast_cells(gm$predvaruGM, "variance u"),
       var_v=forecast_cells(gm$predvarvGM, "variance v"))
}

# ============================================================
# Output schema matches the autoregressive-model hourly files column-for-column.
# GM provides plug-in conditional Gaussian forecast variances.
# These are model-based intervals, NOT exact finite-sample coverage,
# because the covariance, trend, and tide are estimated from data.
# ============================================================
make_hourly <- function(p, pred_u, pred_v, variance_u, variance_v) {
  # Guard against failed GM calculations and substantial negative variances.
  # Tiny negative roundoff values can safely be clamped to zero.
  clean_sd <- function(v) {
    v <- as.numeric(v)
    tol <- 1e-9 * pmax(1, abs(v))
    v[!is.finite(v) | v < -tol] <- NA_real_
    sqrt(pmax(v, 0))
  }
  sd_u <- clean_sd(variance_u)
  sd_v <- clean_sd(variance_v)
  intervals <- function(pred, sd, level) {
    z <- qnorm((1 + level) / 2)
    list(lower=pred - z*sd, upper=pred + z*sd)
  }
  u90 <- intervals(pred_u, sd_u, 0.90)
  u95 <- intervals(pred_u, sd_u, 0.95)
  u99 <- intervals(pred_u, sd_u, 0.99)
  v90 <- intervals(pred_v, sd_v, 0.90)
  v95 <- intervals(pred_v, sd_v, 0.95)
  v99 <- intervals(pred_v, sd_v, 0.99)
  hh <- which(p$test_observed_raw & is.finite(pred_u) & is.finite(pred_v))
  if (!length(hh)) return(NULL)
  n <- length(hh)
  data.frame(
    method=rep("Gauss-Markov without imputation", n),
    loc_id=rep(p$loc_id, n),
    lat=rep(p$lat, n), lon=rep(p$lon, n),
    window_id=rep(p$window_id, n), origin=rep(p$origin_time, n),
    horizon=hh,
    actual_u=p$actual_u[hh], pred_u=pred_u[hh],
    lower_u_90=u90$lower[hh], upper_u_90=u90$upper[hh],
    lower_u_95=u95$lower[hh], upper_u_95=u95$upper[hh],
    lower_u_99=u99$lower[hh], upper_u_99=u99$upper[hh],
    actual_v=p$actual_v[hh], pred_v=pred_v[hh],
    lower_v_90=v90$lower[hh], upper_v_90=v90$upper[hh],
    lower_v_95=v95$lower[hh], upper_v_95=v95$upper[hh],
    lower_v_99=v99$lower[hh], upper_v_99=v99$upper[hh]
  )
}

hourly_columns <- c(
  "method", "loc_id", "lat", "lon", "window_id", "origin", "horizon",
  "actual_u", "pred_u", "lower_u_90", "upper_u_90", "lower_u_95", "upper_u_95",
  "lower_u_99", "upper_u_99", "actual_v", "pred_v", "lower_v_90", "upper_v_90",
  "lower_v_95", "upper_v_95", "lower_v_99", "upper_v_99"
)

# ============================================================
# Location-level SLURM parallelism ONLY; windows computed sequentially.
# Exactly ONE MATLAB process is launched per location with eligible windows.
# ============================================================
hourly_results <- list()
cat("GM task", task_id, "| assigned locations", paste(my_locations, collapse=","),
    "| MATLAB calls: one per location\n")

for (i in my_locations) {
  loc_start <- proc.time()[["elapsed"]]
  dat_full <- get_series(i)
  current_loc <- all_loc$loc_id[i]
  current_lat <- all_loc$lat[i]
  current_lon <- all_loc$lon[i]
  N <- nrow(dat_full)
  if (N < train_window + H) {
    warning("Insufficient observations for ", current_loc)
    next
  }
  
  forecast_origins <- seq(from=train_window, to=N-H, by=step_hours)
  if (max_windows > 0L) forecast_origins <- head(forecast_origins, max_windows)
  
  # Prepare ALL eligible rolling windows in R, in chronological order.
  # Restore originally missing observations; MATLAB handles NaN values.
  prepared <- list()
  for (w in seq_along(forecast_origins)) {
    origin <- forecast_origins[w]
    window_start <- origin - train_window + 1L
    test_end <- origin + H
    dat <- dat_full[window_start:test_end, , drop=FALSE]
    train_idx <- seq_len(train_window)
    test_idx <- (train_window+1L):(train_window+H)
    
    actual_u <- dat$u[test_idx]
    actual_v <- dat$v[test_idx]
    test_observed_raw <- !is.na(dat$imputation[test_idx]) & dat$imputation[test_idx] == 0
    if (!any(test_observed_raw)) next
    
    dat_train <- dat[train_idx, , drop=FALSE]
    observed <- !is.na(dat_train$imputation) & dat_train$imputation == 0
    dat_train$u[!observed | !is.finite(dat_train$u)] <- NaN
    dat_train$v[!observed | !is.finite(dat_train$v)] <- NaN
    # Match the existing MATLAB requirement for both components.
    if (mean(!is.nan(dat_train$u)) < 0.50 || mean(!is.nan(dat_train$v)) < 0.50) next

    prepared[[length(prepared)+1L]] <- list(
      u_train=as.numeric(dat_train$u),
      v_train=as.numeric(dat_train$v),
      loc_id=current_loc, lat=current_lat, lon=current_lon,
      window_id=w, origin_time=dat_full$time[origin],
      actual_u=actual_u, actual_v=actual_v,
      test_observed_raw=test_observed_raw
    )
  }
  
  cat("GM location", current_loc, "| prepared", length(prepared),
      "of", length(forecast_origins), "windows | prep seconds",
      round(proc.time()[["elapsed"]] - loc_start, 2), "\n")
  flush.console()
  
  if (length(prepared)) {
    # Exactly ONE MATLAB startup for all prepared windows of this location.
    gm <- run_original_gm_batch(prepared, original_matlab_dir)
    for (j in seq_along(prepared)) {
      rows <- make_hourly(prepared[[j]], gm$u[j, ], gm$v[j, ],
                          gm$var_u[j, ], gm$var_v[j, ])
      if (!is.null(rows)) hourly_results[[length(hourly_results)+1L]] <- rows
    }
  }
  cat("GM location", current_loc, "complete | elapsed seconds",
      round(proc.time()[["elapsed"]] - loc_start, 2), "\n")
  flush.console()
}  # outer location loop

# ============================================================
# Save the same hourly output schema as the autoregressive models (plus GM method name)
# ============================================================
hourly_df <- dplyr::bind_rows(hourly_results)
if (!nrow(hourly_df)) {
  hourly_df <- as.data.frame(
    setNames(replicate(length(hourly_columns), logical(0), simplify=FALSE),
             hourly_columns)
  )
} else {
  hourly_df <- hourly_df[, hourly_columns, drop=FALSE]
  hourly_df <- dplyr::arrange(hourly_df, loc_id, window_id, horizon)
}

out_dir <- Sys.getenv("GM_OUTPUT_DIR", ".")
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)
out_file <- file.path(out_dir,
                      sprintf("hourly_forecast_gm_without_impute_12hours_part%02d.csv", task_id))
readr::write_csv(hourly_df, out_file)
cat("Method 0 without imputation complete | task", task_id, "| rows", nrow(hourly_df),
    "| saved", out_file, "\n")
