# ============================================================
# METHOD 1: SPARSE UV ARX
# HF-RADAR ROLLING-WINDOW FORECASTING
# ============================================================

source("common_setup.R")

# ============================================================
# SLURM ARRAY SETUP
# ============================================================
library(future)
library(future.apply)

n_workers <- as.integer(
  Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1")
)

if (is.na(n_workers) || n_workers < 1L) {
  n_workers <- 1L
}

# Prevent excessive internal threading
Sys.setenv(
  OMP_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1"
)

if (n_workers == 1L) {
  future::plan(future::sequential)
} else {
  future::plan(
    future::multisession,
    workers = n_workers
  )
}

cat("Rolling-window workers:", n_workers, "\n")

task_id <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))
n_tasks <- 2320L

if (is.na(task_id)) {
  stop("SLURM_ARRAY_TASK_ID is not defined.")
}
set.seed(SEED + task_id)
location_indices <- seq_len(nrow(all_loc))

my_locations <- location_indices[
  ((location_indices - 1L) %% n_tasks) + 1L == task_id
]

cat(
  "Array task:", task_id,
  "| Number of locations:", length(my_locations),
  "| First indices:", head(my_locations), "\n"
)

# Save location lookup table
if (task_id == 1L) {
  readr::write_csv(
    all_loc,
    "all_locations.csv"
  )
}

# ============================================================
# EXPANDING-WINDOW FORWARD-CHAINING CV FOR LASSO
# ============================================================
# u, v, and time must be in chronological order. Each fold estimates
# tidal harmonics and fits LASSO using only earlier training observations,
# then validates on the immediately following observations.
# Separate lambda grids for u and v are obtained from the initial
# training block only, avoiding future information in grid selection.
forward_cv_uv_arx <- function(u, v, time, p, hc, nfolds=10L, initial_frac=0.5, alpha=1) {
  
  u <- as.numeric(u)
  v <- as.numeric(v)
  n_raw <- length(u)
  
  stopifnot(length(v)==n_raw, length(time)==n_raw, p>=1L, n_raw>p,
            nfolds>=1L, initial_frac>0, initial_frac<1,
            all(is.finite(u)), all(is.finite(v)),
            !anyNA(time), !is.unsorted(time), !anyDuplicated(time))
  
  n <- n_raw - p
  initial <- floor(n * initial_frac)
  
  if (initial < 3L || n - initial < nfolds) {
    stop("Insufficient observations for forward-chaining CV.")
  }
  
  bounds <- floor(seq(initial, n, length.out=nfolds+1L))
  
  # ----------------------------------------------------------
  # Training-only tidal adjustment
  # ----------------------------------------------------------
  adjust_with_training_tides <- function(train_end_raw, through_raw) {
    
    train_idx <- seq_len(train_end_raw)
    all_idx <- seq_len(through_raw)
    
    fit_tide_u <- TideHarmonics::ftide(u[train_idx], time[train_idx], hcn=hc, nodal=FALSE)
    fit_tide_v <- TideHarmonics::ftide(v[train_idx], time[train_idx], hcn=hc, nodal=FALSE)
    
    tide_u <- as.numeric(predict(fit_tide_u, from=time[1], to=time[through_raw], by=1, msl=FALSE))
    tide_v <- as.numeric(predict(fit_tide_v, from=time[1], to=time[through_raw], by=1, msl=FALSE))
    
    if (length(tide_u)!=through_raw || length(tide_v)!=through_raw) {
      stop("Tidal prediction length does not match timestamps.")
    }
    
    list(u=u[all_idx]-tide_u, v=v[all_idx]-tide_v)
  }
  
  # ----------------------------------------------------------
  # Construct lagged regression matrices
  # ----------------------------------------------------------
  make_design <- function(u_adj, v_adj) {
    
    n_adj <- length(u_adj)
    valid <- seq.int(p+1L, n_adj)
    
    u_lags <- sapply(seq_len(p), function(k) lagm(u_adj, k))
    v_lags <- sapply(seq_len(p), function(k) lagm(v_adj, k))
    
    u_lags <- matrix(u_lags, nrow=n_adj)
    v_lags <- matrix(v_lags, nrow=n_adj)
    
    list(
      Xu=cbind(u_lags[valid,,drop=FALSE], v_lags[valid,,drop=FALSE]),
      Xv=cbind(v_lags[valid,,drop=FALSE], u_lags[valid,,drop=FALSE]),
      yu=u_adj[valid],
      yv=v_adj[valid]
    )
  }
  
  # ----------------------------------------------------------
  # Lambda grids from initial training only
  # ----------------------------------------------------------
  initial_raw <- p + initial
  initial_adj <- adjust_with_training_tides(initial_raw, initial_raw)
  initial_data <- make_design(initial_adj$u, initial_adj$v)
  
  lambda_u <- glmnet::glmnet(initial_data$Xu, initial_data$yu, family="gaussian", alpha=alpha)$lambda
  lambda_v <- glmnet::glmnet(initial_data$Xv, initial_data$yv, family="gaussian", alpha=alpha)$lambda
  
  mse_u <- matrix(NA_real_, nrow=nfolds, ncol=length(lambda_u))
  mse_v <- matrix(NA_real_, nrow=nfolds, ncol=length(lambda_v))
  fold_n <- integer(nfolds)
  
  # ----------------------------------------------------------
  # Expanding-window forward-chaining CV
  # ----------------------------------------------------------
  for (k in seq_len(nfolds)) {
    
    train_end <- bounds[k]
    val_idx <- seq.int(bounds[k]+1L, bounds[k+1L])
    fold_n[k] <- length(val_idx)
    
    train_end_raw <- p + train_end
    val_end_raw <- p + max(val_idx)
    
    # Refit tidal harmonics using this fold's training observations
    adj <- adjust_with_training_tides(train_end_raw, val_end_raw)
    d <- make_design(adj$u, adj$v)
    
    train_idx <- seq_len(train_end)
    
    fit_u <- glmnet::glmnet(d$Xu[train_idx,,drop=FALSE], d$yu[train_idx],
                            family="gaussian", alpha=alpha, lambda=lambda_u)
    
    fit_v <- glmnet::glmnet(d$Xv[train_idx,,drop=FALSE], d$yv[train_idx],
                            family="gaussian", alpha=alpha, lambda=lambda_v)
    
    pred_u <- predict(fit_u, newx=d$Xu[val_idx,,drop=FALSE], s=lambda_u)
    pred_v <- predict(fit_v, newx=d$Xv[val_idx,,drop=FALSE], s=lambda_v)
    
    mse_u[k,] <- colMeans(sweep(pred_u, 1L, d$yu[val_idx], FUN="-")^2)
    mse_v[k,] <- colMeans(sweep(pred_v, 1L, d$yv[val_idx], FUN="-")^2)
  }
  
  # ----------------------------------------------------------
  # Weighted CV MSE and optimal lambda
  # ----------------------------------------------------------
  cvm_u <- as.numeric(crossprod(fold_n, mse_u) / sum(fold_n))
  cvm_v <- as.numeric(crossprod(fold_n, mse_v) / sum(fold_n))
  
  best_u <- which.min(cvm_u)
  best_v <- which.min(cvm_v)
  
  if (best_u %in% c(1L, length(lambda_u))) warning("Selected lambda_u lies at the grid boundary.")
  if (best_v %in% c(1L, length(lambda_v))) warning("Selected lambda_v lies at the grid boundary.")
  
  # ----------------------------------------------------------
  # Return results
  # ----------------------------------------------------------
  list(
    u=list(lambda.min=lambda_u[best_u], lambda=lambda_u, cvm=cvm_u, fold_mse=mse_u),
    v=list(lambda.min=lambda_v[best_v], lambda=lambda_v, cvm=cvm_v, fold_mse=mse_v),
    fold_sizes=fold_n,
    bounds=bounds
  )
}

# ============================================================
# BOOTSTRAP PREDICTION INTERVALS: SPARSE UV ARX
# ============================================================

bootstrap_pi_uv <- function(
    fit_u, fit_v,
    lambda_u, lambda_v,
    x_train_u, x_train_v,
    y_train_u, y_train_v,
    u_train, v_train,
    p, H, B,
    levels = pi_levels) {
  
  # ----------------------------------------------------------
  # Training fitted values and paired residuals
  # ----------------------------------------------------------
  
  fitted_u <- as.numeric(
    predict(
      fit_u,
      newx = x_train_u,
      s = lambda_u
    )
  )
  
  fitted_v <- as.numeric(
    predict(
      fit_v,
      newx = x_train_v,
      s = lambda_v
    )
  )
  
  res <- cbind(
    u = y_train_u - fitted_u,
    v = y_train_v - fitted_v
  )
  
  keep <- is.finite(res[, "u"]) &
    is.finite(res[, "v"]) &
    is.finite(fitted_u) &
    is.finite(fitted_v)
  
  res <- res[keep, , drop = FALSE]
  
  fitted_u_boot <- fitted_u[keep]
  fitted_v_boot <- fitted_v[keep]
  
  x_train_u_boot <- x_train_u[keep, , drop = FALSE]
  x_train_v_boot <- x_train_v[keep, , drop = FALSE]
  
  if (nrow(res) < 2L) {
    warning("Insufficient finite residual pairs for bootstrap PI.")
    return(NULL)
  }
  
  res <- sweep(
    res,
    2,
    colMeans(res),
    "-"
  )
  
  # ----------------------------------------------------------
  # Bootstrap forecast-path containers
  # B rows x H forecast horizons
  # ----------------------------------------------------------
  
  boot_u <- matrix(
    NA_real_,
    nrow = B,
    ncol = H
  )
  
  boot_v <- matrix(
    NA_real_,
    nrow = B,
    ncol = H
  )
  
  # Store bootstrap coefficients, including the unpenalized intercept
  coef_names_u <- c("(Intercept)", colnames(x_train_u))
  coef_names_v <- c("(Intercept)", colnames(x_train_v))
  boot_coef_u <- matrix(NA_real_, B, length(coef_names_u),
                        dimnames = list(NULL, coef_names_u))
  boot_coef_v <- matrix(NA_real_, B, length(coef_names_v),
                        dimnames = list(NULL, coef_names_v))
  
  # ----------------------------------------------------------
  # Residual bootstrap
  # ----------------------------------------------------------
  
  for (b in seq_len(B)) {
    
    # Resample paired training residuals
    id_train <- sample(
      seq_len(nrow(res)),
      size = nrow(res),
      replace = TRUE
    )
    
    y_boot_u <- fitted_u_boot + res[id_train, "u"]
    y_boot_v <- fitted_v_boot + res[id_train, "v"]
    
    # Refit models using the originally selected lambdas
    fit_b_u <- glmnet::glmnet(
      x_train_u_boot,
      y_boot_u,
      alpha = 1,
      lambda = lambda_u
    )
    
    fit_b_v <- glmnet::glmnet(
      x_train_v_boot,
      y_boot_v,
      alpha = 1,
      lambda = lambda_v
    )
    
    # Include intercept and lag coefficients in the same ordering
    boot_coef_u[b, ] <- as.numeric(coef(fit_b_u, s = lambda_u)[, 1])
    boot_coef_v[b, ] <- as.numeric(coef(fit_b_v, s = lambda_v)[, 1])
    
    # Start each bootstrap path from the actual training history
    u_hist_b <- u_train
    v_hist_b <- v_train
    
    for (hh in seq_len(H)) {
      
      u_lags <- rev(tail(u_hist_b, p))
      v_lags <- rev(tail(v_hist_b, p))
      
      xnew_u_b <- matrix(
        c(u_lags, v_lags),
        nrow = 1
      )
      
      xnew_v_b <- matrix(
        c(v_lags, u_lags),
        nrow = 1
      )
      
      mean_u_b <- as.numeric(
        predict(
          fit_b_u,
          newx = xnew_u_b,
          s = lambda_u
        )
      )
      
      mean_v_b <- as.numeric(
        predict(
          fit_b_v,
          newx = xnew_v_b,
          s = lambda_v
        )
      )
      
      # Jointly sample the future u-v innovation
      id_future <- sample(
        seq_len(nrow(res)),
        size = 1L
      )
      
      sim_u <- mean_u_b + res[id_future, "u"]
      sim_v <- mean_v_b + res[id_future, "v"]
      
      boot_u[b, hh] <- sim_u
      boot_v[b, hh] <- sim_v
      
      # Recursive bootstrap path
      u_hist_b <- c(u_hist_b, sim_u)
      v_hist_b <- c(v_hist_b, sim_v)
    }
  }
  
  coef_stats <- list(
    u = list(
      se = apply(boot_coef_u, 2, stats::sd),
      selection_frequency = c(NA_real_, colMeans(boot_coef_u[, -1, drop = FALSE] != 0))
    ),
    v = list(
      se = apply(boot_coef_v, 2, stats::sd),
      selection_frequency = c(NA_real_, colMeans(boot_coef_v[, -1, drop = FALSE] != 0))
    )
  )
  
  list(
    intervals = bootstrap_intervals(
      boot_u = boot_u,
      boot_v = boot_v,
      levels = levels
    ),
    coef_stats = coef_stats
  )
}

# -------------------- Result containers --------------------
coef_results <- list()
variance_results <- list()
max_lag_results <- list()
hourly_results <- list()
res_diag_result <- list()

# ============================================================
# LOOP OVER ALL LOCATIONS
# ============================================================

for (i in my_locations) {
  #for (i in seq_len(nrow(all_loc))) {
  dat_full <- get_series(i)
  
  current_loc <- all_loc$loc_id[i]
  current_lat <- all_loc$lat[i]
  current_lon <- all_loc$lon[i]
  
  N <- nrow(dat_full)
  
  # Skip locations without enough observations
  if (N < train_window + H) {
    warning("Insufficient observations for ", current_loc)
    next
  }
  
  forecast_origins <- seq(
    from=train_window,
    to=N-H,
    by=step_hours
  )
  
  # -------------------- Identify spatial neighbors --------------------
  neighbors <- find_nearest_coords(current_lat, current_lon)
  
  # ==========================================================
  # PARALLEL ROLLING WINDOWS
  # ==========================================================
  
  window_ids <- seq_along(forecast_origins)
  
  # Number of rolling windows handled sequentially per chunk
  window_chunk_size <- 16L
  
  window_chunks <- split(
    window_ids,
    ceiling(seq_along(window_ids) / window_chunk_size)
  )
  
  parallel_results <- future.apply::future_lapply(
    window_chunks,
    function(my_windows) {
      
      # Independent result containers for each worker chunk
      coef_results <- list()
      variance_results <- list()
      max_lag_results <- list()
      hourly_results <- list()
      res_diag_result <- list()
      
      # Retain the original rolling-window for loop
      for (w in my_windows) {
        
        start_time <- Sys.time()
        
        origin <- forecast_origins[w]
        
        window_start <- origin - train_window + 1L
        test_end <- origin + H
        
        # Current rolling window:
        # first train_window observations = training
        # final H observations = test
        dat <- dat_full[window_start:test_end, , drop=FALSE]
        
        origin_time <- dat_full$time[origin]
        
        # -------------------- Train/test split --------------------
        n_total <- nrow(dat)
        n_train_raw <- n_total - H
        
        train_idx <- seq_len(n_train_raw)
        test_idx <- (n_train_raw + 1L):n_total
        
        actual_u <- dat$u[test_idx]
        actual_v <- dat$v[test_idx]
        
        # Only originally observed test values are evaluated
        test_observed_raw <- dat$imputation[test_idx] == 0
        
        if (!any(test_observed_raw)) {
          warning(
            "No originally observed test values for ",
            current_loc, " window ", w
          )
          next
        }
        
        # -------------------- Spatial imputation --------------------
        dat_train <- dat[train_idx, , drop=FALSE]
        
        # Same deterministic seed as Method 0
        # One seed for each location and rolling window
        set.seed(
          as.integer(
            1 + ((as.double(i) * 100000 + w) %% 2147483646)
          )
        )
        
        dat_train <- impute_window(
          dat_train=dat_train,
          neighbors=neighbors,
          df=df,
          noise_frac=0.1
        )
        
        if (anyNA(dat_train$u) || anyNA(dat_train$v)) {
          warning("Incomplete imputation: ", current_loc, " window ", w)
          next
        }
        
        dat$u[train_idx] <- dat_train$u
        dat$v[train_idx] <- dat_train$v
        
        # ========================================================
        # TIDAL ADJUSTMENT: TRAINING DATA ONLY
        # ========================================================
        
        fit_harmonics_u <- TideHarmonics::ftide(
          dat$u[train_idx],
          dat$time[train_idx],
          hcn=hc,
          nodal=FALSE
        )
        
        fit_harmonics_v <- TideHarmonics::ftide(
          dat$v[train_idx],
          dat$time[train_idx],
          hcn=hc,
          nodal=FALSE
        )
        
        # Training-period tidal components
        u_tide_train <- predict(
          fit_harmonics_u,
          from=min(dat$time[train_idx]),
          to=max(dat$time[train_idx]),
          by=1,
          msl=FALSE
        )
        
        v_tide_train <- predict(
          fit_harmonics_v,
          from=min(dat$time[train_idx]),
          to=max(dat$time[train_idx]),
          by=1,
          msl=FALSE
        )
        
        # Forecast-period tidal components predicted from training fit
        u_tide_test <- predict(
          fit_harmonics_u,
          from=min(dat$time[test_idx]),
          to=max(dat$time[test_idx]),
          by=1,
          msl=FALSE
        )
        
        v_tide_test <- predict(
          fit_harmonics_v,
          from=min(dat$time[test_idx]),
          to=max(dat$time[test_idx]),
          by=1,
          msl=FALSE
        )
        
        # Tidally adjusted training series
        u_train <- dat$u[train_idx] - u_tide_train
        v_train <- dat$v[train_idx] - v_tide_train
        
        # acf(u_train, lag.max = 150)
        # acf(v_train, lag.max = 150)
        # 
        # stats::ccf(u_train,v_train, lag.max = 150)
        # 
        # pacf(u_train, lag.max = 150)
        # pacf(v_train, lag.max = 150)
        # --------------------------------------------------------
        # Store tidal variance ratios
        # Calculated here once, with Method 1
        # --------------------------------------------------------
        variance_results[[length(variance_results)+1L]] <- data.frame(
          loc_id=current_loc,
          lat=current_lat,
          lon=current_lon,
          window_id=w,
          origin=origin_time,
          var_ratio_u=(stats::var(dat$u[train_idx], na.rm=TRUE) -
                         stats::var(u_train, na.rm=TRUE)) /
            stats::var(dat$u[train_idx], na.rm=TRUE),
          var_ratio_v=(stats::var(dat$v[train_idx], na.rm=TRUE) -
                         stats::var(v_train, na.rm=TRUE)) /
            stats::var(dat$v[train_idx], na.rm=TRUE)
        )
        
        # ========================================================
        # OWN-LOCATION LAGS
        # ========================================================
        
        own_u_train <- sapply(
          seq_len(p),
          function(k) lagm(u_train, k)
        )
        
        own_v_train <- sapply(
          seq_len(p),
          function(k) lagm(v_train, k)
        )
        
        colnames(own_u_train) <-
          paste0("own_u_lag", seq_len(p))
        
        colnames(own_v_train) <-
          paste0("own_v_lag", seq_len(p))
        
        valid_train <- (p + 1L):length(u_train)
        
        # ========================================================
        # MODEL 1: SPARSE UV ARX
        # ========================================================
        
        # Separate predictor matrices for u and v
        x_train_u <- cbind(
          own_u_train,
          own_v_train
        )[valid_train, , drop=FALSE]
        
        x_train_v <- cbind(
          own_v_train,
          own_u_train
        )[valid_train, , drop=FALSE]
        
        y_train_u <- u_train[valid_train]
        y_train_v <- v_train[valid_train]
        
        # -------------------- Select lambda -----------------------
        cv <- forward_cv_uv_arx(u=dat$u[train_idx], v=dat$v[train_idx],
                                time=dat$time[train_idx], p=p, hc=hc,
                                nfolds=10L, initial_frac=0.5, alpha=1)
        
        lambda_u <- cv$u$lambda.min
        lambda_v <- cv$v$lambda.min
        
        # -------------------- Final LASSO models ------------------
        fit_u <- glmnet::glmnet(
          x_train_u,
          y_train_u,
          alpha=1,
          lambda=lambda_u
        )
        
        fit_v <- glmnet::glmnet(
          x_train_v,
          y_train_v,
          alpha=1,
          lambda=lambda_v
        )
        
        # Extract maximum selected lags
        lags_u <- get_max_lags(fit_u, lambda_u)
        lags_v <- get_max_lags(fit_v, lambda_v)
        
        max_own_lag <- max_lag(lags_u["max_own_lag"], lags_v["max_own_lag"])
        max_neigh_lag <- max_lag(lags_u["max_neigh_lag"], lags_v["max_neigh_lag"])
        max_overall_lag <- max_lag(max_own_lag, max_neigh_lag)
        
        max_lag_results[[length(max_lag_results) + 1L]] <- data.frame(
          method = "Sparse UV ARX",
          loc_id=current_loc,
          lat=current_lat,
          lon=current_lon,
          window_id=w,
          origin=origin_time,
          
          max_own_lag_u=unname(lags_u["max_own_lag"]),
          max_neigh_lag_u=unname(lags_u["max_neigh_lag"]),
          max_own_lag_v=unname(lags_v["max_own_lag"]),
          max_neigh_lag_v=unname(lags_v["max_neigh_lag"]),
          
          max_own_lag=max_own_lag,
          max_neigh_lag=max_neigh_lag,
          max_overall_lag=max_overall_lag
        )
        
        # ========================================================
        # FIXED-ORIGIN RECURSIVE H-STEP FORECAST
        # ========================================================
        
        # Start from training histories only
        u_hist <- u_train
        v_hist <- v_train
        
        pred_u_adj <- numeric(H)
        pred_v_adj <- numeric(H)
        
        for (hh in seq_len(H)) {
          
          # lag1 = most recent available observed/forecast value
          u_lags <- rev(tail(u_hist, p))
          v_lags <- rev(tail(v_hist, p))
          
          xnew_u <- matrix(
            c(u_lags, v_lags),
            nrow=1
          )
          
          xnew_v <- matrix(
            c(v_lags, u_lags),
            nrow=1
          )
          
          pred_u_adj[hh] <- as.numeric(
            predict(
              fit_u,
              newx=xnew_u,
              s=lambda_u
            )
          )
          
          pred_v_adj[hh] <- as.numeric(
            predict(
              fit_v,
              newx=xnew_v,
              s=lambda_v
            )
          )
          
          # Feed forecasts back; do NOT use observed test values
          u_hist <- c(u_hist, pred_u_adj[hh])
          v_hist <- c(v_hist, pred_v_adj[hh])
        }
        
        # Add forecast tidal component back
        pred_u <- pred_u_adj + u_tide_test
        pred_v <- pred_v_adj + v_tide_test
        
        # ========================================================
        # BOOTSTRAP PREDICTION INTERVALS
        # ========================================================
        
        coef_stats <- NULL
        
        if (B == 0L) {
          
          pi_boot <- list(
            lower_u_90 = rep(NA_real_, H),
            upper_u_90 = rep(NA_real_, H),
            lower_u_95 = rep(NA_real_, H),
            upper_u_95 = rep(NA_real_, H),
            lower_u_99 = rep(NA_real_, H),
            upper_u_99 = rep(NA_real_, H),
            
            lower_v_90 = rep(NA_real_, H),
            upper_v_90 = rep(NA_real_, H),
            lower_v_95 = rep(NA_real_, H),
            upper_v_95 = rep(NA_real_, H),
            lower_v_99 = rep(NA_real_, H),
            upper_v_99 = rep(NA_real_, H)
          )
          
        } else {
          boot_result <- tryCatch(
            bootstrap_pi_uv(
              fit_u = fit_u,
              fit_v = fit_v,
              lambda_u = lambda_u,
              lambda_v = lambda_v,
              x_train_u = x_train_u,
              x_train_v = x_train_v,
              y_train_u = y_train_u,
              y_train_v = y_train_v,
              u_train = u_train,
              v_train = v_train,
              p = p,
              H = H,
              B = B,
              levels = pi_levels
            ),
            error = function(e) {
              warning(
                "Bootstrap PI failed for ",
                current_loc,
                " window ", w,
                ": ", conditionMessage(e)
              )
              NULL
            }
          )
          
          if (!is.null(boot_result)) {
            pi_boot <- boot_result$intervals
            coef_stats <- boot_result$coef_stats
            
            pi_boot$lower_u_90 <- pi_boot$lower_u_90 + u_tide_test
            pi_boot$upper_u_90 <- pi_boot$upper_u_90 + u_tide_test
            
            pi_boot$lower_u_95 <- pi_boot$lower_u_95 + u_tide_test
            pi_boot$upper_u_95 <- pi_boot$upper_u_95 + u_tide_test
            
            pi_boot$lower_u_99 <- pi_boot$lower_u_99 + u_tide_test
            pi_boot$upper_u_99 <- pi_boot$upper_u_99 + u_tide_test
            
            pi_boot$lower_v_90 <- pi_boot$lower_v_90 + v_tide_test
            pi_boot$upper_v_90 <- pi_boot$upper_v_90 + v_tide_test
            
            pi_boot$lower_v_95 <- pi_boot$lower_v_95 + v_tide_test
            pi_boot$upper_v_95 <- pi_boot$upper_v_95 + v_tide_test
            
            pi_boot$lower_v_99 <- pi_boot$lower_v_99 + v_tide_test
            pi_boot$upper_v_99 <- pi_boot$upper_v_99 + v_tide_test
          }
          
          if (is.null(boot_result)) {
            
            pi_boot <- list(
              lower_u_90 = rep(NA_real_, H),
              upper_u_90 = rep(NA_real_, H),
              lower_u_95 = rep(NA_real_, H),
              upper_u_95 = rep(NA_real_, H),
              lower_u_99 = rep(NA_real_, H),
              upper_u_99 = rep(NA_real_, H),
              
              lower_v_90 = rep(NA_real_, H),
              upper_v_90 = rep(NA_real_, H),
              lower_v_95 = rep(NA_real_, H),
              upper_v_95 = rep(NA_real_, H),
              lower_v_99 = rep(NA_real_, H),
              upper_v_99 = rep(NA_real_, H)
            )
          }
        }
        
        # ========================================================
        # ALL COEFFICIENTS AND BOOTSTRAP SEs
        # ========================================================
        for (response in c("u", "v")) {
          if (response == "u") {
            fit_response <- fit_u
            lambda_response <- lambda_u
            n_train_response <- nrow(x_train_u)
          } else {
            fit_response <- fit_v
            lambda_response <- lambda_v
            n_train_response <- nrow(x_train_v)
          }
          
          coef_final <- coef(fit_response, s = lambda_response)
          predictors <- rownames(coef_final)
          estimates <- as.numeric(coef_final[, 1])
          se <- rep(NA_real_, length(estimates))
          selection_freq <- rep(NA_real_, length(estimates))
          
          if (!is.null(coef_stats)) {
            se <- unname(coef_stats[[response]]$se)
            selection_freq <- unname(coef_stats[[response]]$selection_frequency)
          }
          
          coef_results[[length(coef_results) + 1L]] <- data.frame(
            method = "Sparse UV ARX",
            loc_id = current_loc,
            lat = current_lat,
            lon = current_lon,
            window_id = w,
            origin = origin_time,
            response = response,
            predictor = predictors,
            estimate = estimates,
            bootstrap_se = se,
            bootstrap_selection_frequency = selection_freq,
            lambda = lambda_response,
            n_train = n_train_response,
            B = B
          )
        }
        
        # ========================================================
        # STORE HOURLY FORECASTS
        # ========================================================
        
        for (hh in seq_len(H)) {
          
          if (test_observed_raw[hh]) {
            
            hourly_results[[length(hourly_results) + 1L]] <-
              data.frame(
                method = "Sparse UV ARX",
                loc_id = current_loc,
                lat = current_lat,
                lon = current_lon,
                window_id = w,
                origin = origin_time,
                horizon = hh,
                
                actual_u = actual_u[hh],
                pred_u = pred_u[hh],
                
                lower_u_90 = pi_boot$lower_u_90[hh],
                upper_u_90 = pi_boot$upper_u_90[hh],
                
                lower_u_95 = pi_boot$lower_u_95[hh],
                upper_u_95 = pi_boot$upper_u_95[hh],
                
                lower_u_99 = pi_boot$lower_u_99[hh],
                upper_u_99 = pi_boot$upper_u_99[hh],
                
                actual_v = actual_v[hh],
                pred_v = pred_v[hh],
                
                lower_v_90 = pi_boot$lower_v_90[hh],
                upper_v_90 = pi_boot$upper_v_90[hh],
                
                lower_v_95 = pi_boot$lower_v_95[hh],
                upper_v_95 = pi_boot$upper_v_95[hh],
                
                lower_v_99 = pi_boot$lower_v_99[hh],
                upper_v_99 = pi_boot$upper_v_99[hh]
              )
          }
        }
        
        # ========================================================
        # RESIDUAL DIAGNOSTICS
        # ========================================================
        
        # Training fitted values
        fitted_u <- as.numeric(
          predict(
            fit_u,
            newx=x_train_u,
            s=lambda_u
          )
        )
        
        fitted_v <- as.numeric(
          predict(
            fit_v,
            newx=x_train_v,
            s=lambda_v
          )
        )
        
        # Training residuals
        res_u <- y_train_u - fitted_u
        res_v <- y_train_v - fitted_v
        
        # Contemporaneous residual u-v correlation
        res_cor_uv <- stats::cor(
          res_u,
          res_v,
          use="complete.obs"
        )
        
        # Ljung-Box tests
        LB_u <- res_box_test(res_u, "LB")
        LB_v <- res_box_test(res_v, "LB")
        
        # McLeod-Li-type tests
        ML_u <- res_box_test(res_u, "ML")
        ML_v <- res_box_test(res_v, "ML")
        
        # Engle's ARCH-LM tests
        ARCH_u <- arch_test(res_u)
        ARCH_v <- arch_test(res_v)
        
        # Residual cross-correlation
        cc <- stats::ccf(
          res_u,
          res_v,
          lag.max=res_ccf_lag,
          plot=FALSE
        )
        
        idx <- which.max(abs(cc$acf))
        
        # Store diagnostic results
        res_diag_result[[length(res_diag_result)+1L]] <-
          data.frame(
            method="Sparse UV ARX",
            loc_id=current_loc,
            lat=current_lat,
            lon=current_lon,
            window_id=w,
            origin=origin_time,
            n_resid=length(res_u),
            
            LB_u=LB_u,
            LB_v=LB_v,
            
            ML_u=ML_u,
            ML_v=ML_v,
            
            ARCH_u=ARCH_u,
            ARCH_v=ARCH_v,
            
            res_cor_uv=res_cor_uv,
            
            strongest_CCF=
              as.numeric(cc$acf[idx]),
            
            CCF_lag=
              as.integer(round(cc$lag[idx]))
          )
        
        # -------------------- Timing ------------------------------
        elapsed <- as.numeric(
          difftime(
            Sys.time(),
            start_time,
            units="secs"
          )
        )
        
        cat(
          current_loc,
          "- window", w,
          "- Sparse UV ARX elapsed time:",
          round(elapsed, 2),
          "seconds\n"
        )
        
      } # rolling-window loop
      
      # Return the results computed by this chunk
      list(
        coefficients = coef_results,
        variance = variance_results,
        max_lag = max_lag_results,
        hourly = hourly_results,
        diagnostics = res_diag_result
      )
      
    },
    future.seed = TRUE,
    future.scheduling = Inf
  )
  
  # ==========================================================
  # COLLECT RESULTS FROM PARALLEL WORKERS
  # ==========================================================
  
  coef_results <- c(
    coef_results,
    unlist(lapply(parallel_results, `[[`, "coefficients"), recursive = FALSE)
  )
  
  variance_results <- c(
    variance_results,
    unlist(
      lapply(parallel_results, `[[`, "variance"),
      recursive = FALSE
    )
  )
  
  max_lag_results <- c(
    max_lag_results,
    unlist(
      lapply(parallel_results, `[[`, "max_lag"),
      recursive = FALSE
    )
  )
  
  hourly_results <- c(
    hourly_results,
    unlist(
      lapply(parallel_results, `[[`, "hourly"),
      recursive = FALSE
    )
  )
  
  res_diag_result <- c(
    res_diag_result,
    unlist(
      lapply(parallel_results, `[[`, "diagnostics"),
      recursive = FALSE
    )
  )
  
  rm(parallel_results)
  
  
  cat(
    current_loc,
    "(all windows) - Sparse UV ARX done\n"
  )
  
} # location loop


# ============================================================
# SAVE METHOD 1 OUTPUTS
# ============================================================

# -------------------- All coefficients --------------------
coef_df <- dplyr::bind_rows(coef_results) %>%
  dplyr::arrange(loc_id, window_id, response, predictor)

arrow::write_parquet(
  coef_df,
  sink = sprintf("coefficients_uv_arx_part%02d.parquet", task_id),
  compression = "zstd"
)

# -------------------- Tidal variance ratios ------------------
# Saved only by Method 1 because this quantity is not
# model-specific.
variance_df <- dplyr::bind_rows(
  variance_results
)

variance_df <- variance_df %>%
  dplyr::arrange(
    loc_id,
    window_id
  )

readr::write_csv(
  variance_df,
  sprintf(
    "tidal_variance_ratio_all_windows_part%02d.csv",
    task_id
  )
)

# -------------------- Maximum selected lags --------------------
max_lag_df <- dplyr::bind_rows(max_lag_results) %>%
  dplyr::arrange(loc_id, window_id)

readr::write_csv(
  max_lag_df,
  sprintf("max_lags_uv_arx_part%02d.csv", task_id)
)

# -------------------- Hourly forecasts -----------------------
hourly_df <- dplyr::bind_rows(
  hourly_results
) %>%
  dplyr::arrange(
    loc_id,
    window_id,
    horizon
  )

readr::write_csv(
  hourly_df,
  sprintf(
    "hourly_forecast_uv_arx_12hours_part%02d.csv",
    task_id
  )
)


# -------------------- Residual diagnostics -------------------
res_diag_df <- dplyr::bind_rows(
  res_diag_result
) %>%
  dplyr::arrange(
    loc_id,
    window_id
  )

readr::write_csv(
  res_diag_df,
  sprintf(
    "residual_diagnostics_uv_arx_part%02d.csv",
    task_id
  )
)

cat(
  "Method 1: Sparse UV ARX completed successfully.\n"
)