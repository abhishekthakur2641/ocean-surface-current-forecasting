# ============================================================
# METHOD 3: SPARSE MV ARX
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


# ============================================================
# EXPANDING-WINDOW FORWARD-CHAINING CV FOR MULTIVARIATE LASSO
# ============================================================
# u, v, and time must be in chronological order.
# Each fold estimates tidal harmonics using training data only,
# then validates on the immediately following observations.
# The lambda grid is obtained from the initial training block.
forward_cv_mv_arx <- function(
    u, v, time, p, hc,
    nfolds = 10L,
    initial_frac = 0.5,
    alpha = 1
) {
  
  u <- as.numeric(u)
  v <- as.numeric(v)
  n_raw <- length(u)
  
  stopifnot(
    length(v) == n_raw,
    length(time) == n_raw,
    p >= 1L,
    n_raw > p,
    nfolds >= 1L,
    initial_frac > 0,
    initial_frac < 1,
    all(is.finite(u)),
    all(is.finite(v)),
    !anyNA(time),
    !is.unsorted(time),
    !anyDuplicated(time)
  )
  
  n <- n_raw - p
  initial <- floor(n * initial_frac)
  
  if (initial < 3L || n - initial < nfolds) {
    stop("Insufficient observations for forward-chaining CV.")
  }
  
  bounds <- floor(
    seq(initial, n, length.out = nfolds + 1L)
  )
  
  # ----------------------------------------------------------
  # Training-only tidal adjustment
  # ----------------------------------------------------------
  
  adjust_with_training_tides <- function(
    train_end_raw, through_raw
  ) {
    
    train_idx <- seq_len(train_end_raw)
    all_idx <- seq_len(through_raw)
    
    fit_tide_u <- TideHarmonics::ftide(
      u[train_idx],
      time[train_idx],
      hcn = hc,
      nodal = FALSE
    )
    
    fit_tide_v <- TideHarmonics::ftide(
      v[train_idx],
      time[train_idx],
      hcn = hc,
      nodal = FALSE
    )
    
    tide_u <- as.numeric(
      predict(
        fit_tide_u,
        from = time[1],
        to = time[through_raw],
        by = 1,
        msl = FALSE
      )
    )
    
    tide_v <- as.numeric(
      predict(
        fit_tide_v,
        from = time[1],
        to = time[through_raw],
        by = 1,
        msl = FALSE
      )
    )
    
    if (
      length(tide_u) != through_raw ||
      length(tide_v) != through_raw
    ) {
      stop("Tidal prediction length does not match timestamps.")
    }
    
    list(
      u = u[all_idx] - tide_u,
      v = v[all_idx] - tide_v
    )
  }
  
  # ----------------------------------------------------------
  # Construct multivariate lagged regression matrices
  # ----------------------------------------------------------
  
  make_design <- function(u_adj, v_adj) {
    
    n_adj <- length(u_adj)
    valid <- seq.int(p + 1L, n_adj)
    
    u_lags <- sapply(
      seq_len(p),
      function(k) lagm(u_adj, k)
    )
    
    v_lags <- sapply(
      seq_len(p),
      function(k) lagm(v_adj, k)
    )
    
    u_lags <- matrix(u_lags, nrow = n_adj)
    v_lags <- matrix(v_lags, nrow = n_adj)
    
    colnames(u_lags) <- paste0(
      "own_u_lag", seq_len(p)
    )
    
    colnames(v_lags) <- paste0(
      "own_v_lag", seq_len(p)
    )
    
    list(
      X = cbind(
        u_lags[valid, , drop = FALSE],
        v_lags[valid, , drop = FALSE]
      ),
      Y = cbind(
        u = u_adj[valid],
        v = v_adj[valid]
      )
    )
  }
  
  # ----------------------------------------------------------
  # Lambda grid from initial training block only
  # ----------------------------------------------------------
  
  initial_raw <- p + initial
  
  initial_adj <- adjust_with_training_tides(
    initial_raw,
    initial_raw
  )
  
  initial_data <- make_design(
    initial_adj$u,
    initial_adj$v
  )
  
  lambda_mv <- glmnet::glmnet(
    initial_data$X,
    initial_data$Y,
    family = "mgaussian",
    alpha = alpha
  )$lambda
  
  mse_mv <- matrix(
    NA_real_,
    nrow = nfolds,
    ncol = length(lambda_mv)
  )
  
  mse_u <- matrix(
    NA_real_,
    nrow = nfolds,
    ncol = length(lambda_mv)
  )
  
  mse_v <- matrix(
    NA_real_,
    nrow = nfolds,
    ncol = length(lambda_mv)
  )
  
  fold_n <- integer(nfolds)
  
  # ----------------------------------------------------------
  # Expanding-window forward-chaining CV
  # ----------------------------------------------------------
  
  for (k in seq_len(nfolds)) {
    
    train_end <- bounds[k]
    
    val_idx <- seq.int(
      bounds[k] + 1L,
      bounds[k + 1L]
    )
    
    fold_n[k] <- length(val_idx)
    
    train_end_raw <- p + train_end
    val_end_raw <- p + max(val_idx)
    
    # Refit tides using fold-specific training observations
    adj <- adjust_with_training_tides(
      train_end_raw,
      val_end_raw
    )
    
    d <- make_design(adj$u, adj$v)
    
    train_idx <- seq_len(train_end)
    
    # Joint multivariate LASSO
    fit_mv <- glmnet::glmnet(
      d$X[train_idx, , drop = FALSE],
      d$Y[train_idx, , drop = FALSE],
      family = "mgaussian",
      alpha = alpha,
      lambda = lambda_mv
    )
    
    # Dimensions:
    # validation observations x 2 responses x lambda values
    pred_mv <- predict(
      fit_mv,
      newx = d$X[val_idx, , drop = FALSE],
      s = lambda_mv
    )
    
    # Validation MSE for each response and lambda
    for (j in seq_along(lambda_mv)) {
      
      mse_u[k, j] <- mean(
        (
          pred_mv[, "u", j] -
            d$Y[val_idx, "u"]
        )^2
      )
      
      mse_v[k, j] <- mean(
        (
          pred_mv[, "v", j] -
            d$Y[val_idx, "v"]
        )^2
      )
    }
    
    # Joint validation criterion
    mse_mv[k, ] <- (
      mse_u[k, ] + mse_v[k, ]
    ) / 2
  }
  
  # ----------------------------------------------------------
  # Weighted CV MSE and optimal lambda
  # ----------------------------------------------------------
  
  cvm_mv <- as.numeric(
    crossprod(fold_n, mse_mv) / sum(fold_n)
  )
  
  cvm_u <- as.numeric(
    crossprod(fold_n, mse_u) / sum(fold_n)
  )
  
  cvm_v <- as.numeric(
    crossprod(fold_n, mse_v) / sum(fold_n)
  )
  
  best_mv <- which.min(cvm_mv)
  
  if (best_mv %in% c(1L, length(lambda_mv))) {
    warning("Selected lambda_mv lies at the grid boundary.")
  }
  
  # ----------------------------------------------------------
  # Return results
  # ----------------------------------------------------------
  
  list(
    lambda.min = lambda_mv[best_mv],
    lambda = lambda_mv,
    cvm = cvm_mv,
    cvm_u = cvm_u,
    cvm_v = cvm_v,
    fold_mse = mse_mv,
    fold_mse_u = mse_u,
    fold_mse_v = mse_v,
    fold_sizes = fold_n,
    bounds = bounds
  )
}


# ============================================================
# BOOTSTRAP PREDICTION INTERVALS: SPARSE MV ARX
# ============================================================

bootstrap_pi_multi <- function(
    fit_mv,
    lambda_mv,
    X_train,
    Y_train,
    u_train, v_train,
    p, H, B,
    levels = pi_levels) {
  
  # ----------------------------------------------------------
  # Training fitted values and paired residuals
  # ----------------------------------------------------------
  
  fitted_mv <- predict(
    fit_mv,
    newx = X_train,
    s = lambda_mv
  )[,,1]
  
  res <- cbind(
    u = Y_train[, "u"] - fitted_mv[, "u"],
    v = Y_train[, "v"] - fitted_mv[, "v"]
  )
  
  keep <- is.finite(res[, "u"]) &
    is.finite(res[, "v"]) &
    is.finite(fitted_mv[, "u"]) &
    is.finite(fitted_mv[, "v"])
  
  res <- res[keep, , drop = FALSE]
  
  fitted_mv_boot <- fitted_mv[keep, , drop = FALSE]
  X_train_boot <- X_train[keep, , drop = FALSE]
  
  if (nrow(res) < 2L) {
    warning("Insufficient finite residual pairs for bootstrap PI.")
    return(NULL)
  }
  
  # Center paired residuals
  res <- sweep(
    res,
    2,
    colMeans(res),
    "-"
  )
  
  # ----------------------------------------------------------
  # Bootstrap forecast-path containers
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
  
  # Store bootstrap coefficients, including intercept
  coef_names <- c("(Intercept)", colnames(X_train))
  
  boot_coef_u <- matrix(
    NA_real_, B, length(coef_names),
    dimnames = list(NULL, coef_names)
  )
  
  boot_coef_v <- matrix(
    NA_real_, B, length(coef_names),
    dimnames = list(NULL, coef_names)
  )
  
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
    
    Y_boot <- cbind(
      u = fitted_mv_boot[, "u"] + res[id_train, "u"],
      v = fitted_mv_boot[, "v"] + res[id_train, "v"]
    )
    
    # Refit multivariate model at originally selected lambda
    fit_b_mv <- glmnet::glmnet(
      X_train_boot,
      Y_boot,
      family = "mgaussian",
      alpha = 1,
      lambda = lambda_mv
    )
    
    coef_b <- coef(fit_b_mv, s = lambda_mv)
    
    boot_coef_u[b, ] <- as.numeric(coef_b$u[, 1])
    boot_coef_v[b, ] <- as.numeric(coef_b$v[, 1])
    
    # Start each bootstrap path from actual training history
    u_hist_b <- u_train
    v_hist_b <- v_train
    
    for (hh in seq_len(H)) {
      
      u_lags <- rev(tail(u_hist_b, p))
      v_lags <- rev(tail(v_hist_b, p))
      
      xnew_b <- matrix(
        c(u_lags, v_lags),
        nrow = 1
      )
      
      mean_b <- predict(
        fit_b_mv,
        newx = xnew_b,
        s = lambda_mv
      )
      
      mean_u_b <- as.numeric(
        mean_b[1, "u", 1]
      )
      
      mean_v_b <- as.numeric(
        mean_b[1, "v", 1]
      )
      
      # Jointly sample future u-v innovation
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
  
  # Extract empirical prediction intervals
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
max_lag_results <- list()
hourly_results <- list()
res_diag_result <- list()

# ============================================================
# LOOP OVER ALL LOCATIONS
# ============================================================

for (i in my_locations) {
  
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
  window_chunk_size <- 16L
  
  window_chunks <- split(
    window_ids,
    ceiling(seq_along(window_ids) / window_chunk_size)
  )
  
  parallel_results <- future.apply::future_lapply(
    window_chunks,
    function(my_windows) {
      
      coef_results <- list()
      max_lag_results <- list()
      hourly_results <- list()
      res_diag_result <- list()
      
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
        dat_train <- dat[train_idx, , drop = FALSE]
        
        # Same deterministic seed as Method 0
        # One seed for each location and rolling window
        set.seed(
          as.integer(
            1 + ((as.double(i) * 100000 + w) %% 2147483646)
          )
        )
        
        dat_train <- impute_window(
          dat_train = dat_train,
          neighbors = neighbors,
          df = df,
          noise_frac = 0.1
        )
        
        if (anyNA(dat_train$u) || anyNA(dat_train$v)) {
          warning(
            "Incomplete imputation: ",
            current_loc, " window ", w
          )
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
        # MODEL 3: SPARSE MV ARX
        # ========================================================
        
        X_train_mv <- cbind(
          own_u_train,
          own_v_train
        )[valid_train, , drop=FALSE]
        
        Y_train_mv <- cbind(
          u=u_train[valid_train],
          v=v_train[valid_train]
        )
        
        # -------------------- Select lambda -----------------------
        cv_mv <- forward_cv_mv_arx(
          u = dat$u[train_idx],
          v = dat$v[train_idx],
          time = dat$time[train_idx],
          p = p,
          hc = hc,
          nfolds = 10L,
          initial_frac = 0.5,
          alpha = 1
        )
        
        lambda_fit_mv <- cv_mv$lambda.min
        
        # -------------------- Final multivariate LASSO model -----
        fit_mv <- glmnet::glmnet(
          X_train_mv,
          Y_train_mv,
          family="mgaussian",
          alpha=1,
          lambda=lambda_fit_mv
        )
        
        # Extract maximum selected lags for both responses
        lags_mv <- get_max_lags_mv(fit_mv, lambda_fit_mv)
        
        lags_u <- lags_mv$u
        lags_v <- lags_mv$v
        
        max_own_lag <- max_lag(lags_u["max_own_lag"], lags_v["max_own_lag"])
        max_neigh_lag <- max_lag(lags_u["max_neigh_lag"], lags_v["max_neigh_lag"])
        max_overall_lag <- max_lag(max_own_lag, max_neigh_lag)
        
        max_lag_results[[length(max_lag_results) + 1L]] <- data.frame(
          method = "Sparse MV ARX",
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
        
        pred_adj_mv <- matrix(
          NA_real_,
          nrow=H,
          ncol=2,
          dimnames=list(NULL, c("u", "v"))
        )
        
        for (hh in seq_len(H)) {
          
          # lag1 = most recent available observed/forecast value
          u_lags <- rev(tail(u_hist, p))
          v_lags <- rev(tail(v_hist, p))
          
          xnew_mv <- matrix(
            c(u_lags, v_lags),
            nrow=1
          )
          
          pred_h <- predict(
            fit_mv,
            newx=xnew_mv,
            s=lambda_fit_mv
          )
          
          pred_adj_mv[hh, "u"] <-
            as.numeric(pred_h[1, "u", 1])
          
          pred_adj_mv[hh, "v"] <-
            as.numeric(pred_h[1, "v", 1])
          
          # Feed forecasts back; do NOT use observed test values
          u_hist <- c(
            u_hist,
            pred_adj_mv[hh, "u"]
          )
          
          v_hist <- c(
            v_hist,
            pred_adj_mv[hh, "v"]
          )
        }
        
        # Add forecast tidal component back
        pred_mv <- pred_adj_mv
        
        pred_mv[, "u"] <-
          pred_adj_mv[, "u"] + u_tide_test
        
        pred_mv[, "v"] <-
          pred_adj_mv[, "v"] + v_tide_test
        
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
            bootstrap_pi_multi(
              fit_mv = fit_mv,
              lambda_mv = lambda_fit_mv,
              X_train = X_train_mv,
              Y_train = Y_train_mv,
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
        
        coef_final <- coef(fit_mv, s = lambda_fit_mv)
        
        for (response in c("u", "v")) {
          
          estimates <- as.numeric(coef_final[[response]][, 1])
          predictors <- rownames(coef_final[[response]])
          
          se <- rep(NA_real_, length(estimates))
          selection_freq <- rep(NA_real_, length(estimates))
          
          if (!is.null(coef_stats)) {
            se <- unname(coef_stats[[response]]$se)
            selection_freq <- unname(
              coef_stats[[response]]$selection_frequency
            )
          }
          
          coef_results[[length(coef_results) + 1L]] <- data.frame(
            method = "Sparse MV ARX",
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
            lambda = lambda_fit_mv,
            n_train = nrow(X_train_mv),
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
                method = "Sparse MV ARX",
                loc_id = current_loc,
                lat = current_lat,
                lon = current_lon,
                window_id = w,
                origin = origin_time,
                horizon = hh,
                
                actual_u = actual_u[hh],
                pred_u = pred_mv[hh, "u"],
                
                lower_u_90 = pi_boot$lower_u_90[hh],
                upper_u_90 = pi_boot$upper_u_90[hh],
                
                lower_u_95 = pi_boot$lower_u_95[hh],
                upper_u_95 = pi_boot$upper_u_95[hh],
                
                lower_u_99 = pi_boot$lower_u_99[hh],
                upper_u_99 = pi_boot$upper_u_99[hh],
                
                actual_v = actual_v[hh],
                pred_v = pred_mv[hh, "v"],
                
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
        
        # Joint training fitted values
        fitted_mv <- predict(
          fit_mv,
          newx=X_train_mv,
          s=lambda_fit_mv
        )[,,1]
        
        # Training residuals
        res_u_mv <-
          Y_train_mv[, "u"] - fitted_mv[, "u"]
        
        res_v_mv <-
          Y_train_mv[, "v"] - fitted_mv[, "v"]
        
        # Contemporaneous residual u-v correlation
        res_cor_uv_mv <- stats::cor(
          res_u_mv,
          res_v_mv,
          use="complete.obs"
        )
        
        # Ljung-Box tests
        LB_u_mv <- res_box_test(
          res_u_mv,
          "LB"
        )
        
        LB_v_mv <- res_box_test(
          res_v_mv,
          "LB"
        )
        
        # McLeod-Li-type tests
        ML_u_mv <- res_box_test(
          res_u_mv,
          "ML"
        )
        
        ML_v_mv <- res_box_test(
          res_v_mv,
          "ML"
        )
        
        # Engle's ARCH-LM tests
        ARCH_u_mv <- arch_test(res_u_mv)
        ARCH_v_mv <- arch_test(res_v_mv)
        
        # Residual cross-correlation
        cc_mv <- stats::ccf(
          res_u_mv,
          res_v_mv,
          lag.max=res_ccf_lag,
          plot=FALSE
        )
        
        idx_mv <- which.max(
          abs(cc_mv$acf)
        )
        
        # Store diagnostic results
        res_diag_result[[length(res_diag_result)+1L]] <-
          data.frame(
            method="Sparse MV ARX",
            loc_id=current_loc,
            lat=current_lat,
            lon=current_lon,
            window_id=w,
            origin=origin_time,
            n_resid=length(res_u_mv),
            
            LB_u=LB_u_mv,
            LB_v=LB_v_mv,
            
            ML_u=ML_u_mv,
            ML_v=ML_v_mv,
            
            ARCH_u=ARCH_u_mv,
            ARCH_v=ARCH_v_mv,
            
            res_cor_uv=res_cor_uv_mv,
            
            strongest_CCF=
              as.numeric(cc_mv$acf[idx_mv]),
            
            CCF_lag=
              as.integer(round(cc_mv$lag[idx_mv]))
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
          "- Sparse MV ARX elapsed time:",
          round(elapsed, 2),
          "seconds\n"
        )
        
      } # rolling-window loop
      
      list(
        coefficients = coef_results,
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
    unlist(
      lapply(parallel_results, `[[`, "coefficients"),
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
    "(all windows) - Sparse MV ARX done\n"
  )
  
} # location loop


# ============================================================
# SAVE METHOD 3 OUTPUTS
# ============================================================

# -------------------- All coefficients --------------------

coef_df <- dplyr::bind_rows(coef_results) %>%
  dplyr::arrange(
    loc_id, window_id, response, predictor
  )

arrow::write_parquet(
  coef_df,
  sink = sprintf(
    "coefficients_mv_arx_part%02d.parquet",
    task_id
  ),
  compression = "zstd"
)

# -------------------- Maximum selected lags --------------------
max_lag_df <- dplyr::bind_rows(max_lag_results) %>%
  dplyr::arrange(loc_id, window_id)

readr::write_csv(
  max_lag_df,
  sprintf("max_lags_mv_arx_part%02d.csv", task_id)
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
    "hourly_forecast_mv_arx_12hours_part%02d.csv",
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
    "residual_diagnostics_mv_arx_part%02d.csv",
    task_id
  )
)

cat(
  "Method 3: Sparse MV ARX completed successfully.\n"
)
