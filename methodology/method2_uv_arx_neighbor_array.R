# ============================================================
# METHOD 2: SPARSE UV ARX-NEIGHBOR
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
# NEIGHBOR TRAINING DATA WITH ROLLING-WINDOW IMPUTATION
# ============================================================
# Only the training interval is accessed; no test values enter fitting.
prepare_neighbor_training <- function(neighbors, df, dat, r, hc, H, aux_series) {
  train_time <- dat$time[seq_len(nrow(dat) - H)]
  neigh_data <- lapply(seq_len(nrow(neighbors)), function(j) {
    ni <- match_neighbor_index(neighbors$lat[j],neighbors$lon[j])
    if (length(ni)!=1L) return(NULL)
    full <- aux_series[[as.character(ni)]]
    end <- match(tail(train_time,1L),full$time)
    if (is.na(end) || end<length(train_time)) return(NULL)
    nd <- full[seq.int(end-length(train_time)+1L,end),,drop=FALSE]
    if (!all(nd$time==train_time)) return(NULL)
    # Reproduce Method 1's seed for on-grid auxiliary training windows.
    nw <- (end - train_window) / step_hours + 1
    aligned <- is.finite(nw) && nw >= 1 && nw == floor(nw)
    # Reuse is possible only for origins in Method 1's forecast grid.
    neighbor_w <- if (aligned && end <= nrow(full) - H) as.integer(nw) else NA_integer_
    neighbor_coords <- find_nearest_coords(neighbors$lat[j], neighbors$lon[j])
    # Location-specific seed for both on-grid and off-grid windows.
    seed_w <- if (aligned) as.integer(nw) else -(end - length(train_time) + 1L)
    set.seed(as.integer(1 + ((as.double(ni) * 100000 + seed_w) %% 2147483646)))
    nd <- impute_window(nd,neighbor_coords,df,noise_frac=0.1)
    if (any(!is.finite(nd$u)) || any(!is.finite(nd$v))) return(NULL)
    list(u=as.numeric(nd$u),v=as.numeric(nd$v),neighbor_i=ni,neighbor_w=neighbor_w)
  })
  neigh_data <- Filter(Negate(is.null), neigh_data)
  if (!length(neigh_data)) return(NULL)
  # Fit neighbor tidal harmonics on their imputed training data only.
  neigh_adjusted <- lapply(seq_along(neigh_data), function(j) {
    nd <- neigh_data[[j]]
    fit_u <- TideHarmonics::ftide(nd$u, train_time, hcn=hc, nodal=FALSE)
    fit_v <- TideHarmonics::ftide(nd$v, train_time, hcn=hc, nodal=FALSE)
    tide_u <- as.numeric(predict(fit_u, from=min(train_time), to=max(train_time), by=1, msl=FALSE))
    tide_v <- as.numeric(predict(fit_v, from=min(train_time), to=max(train_time), by=1, msl=FALSE))
    u <- nd$u - tide_u
    v <- nd$v - tide_v
    lags <- cbind(sapply(seq_len(r), function(k) lagm(u,k)),
                  sapply(seq_len(r), function(k) lagm(v,k)))
    colnames(lags) <- c(paste0("neigh",j,"_u_lag",seq_len(r)),
                        paste0("neigh",j,"_v_lag",seq_len(r)))
    list(u_train=u, v_train=v, lags=lags)
  })
  list(lags=do.call(cbind,lapply(neigh_adjusted,`[[`,"lags")),
       u_hist=lapply(neigh_adjusted,`[[`,"u_train"),
       v_hist=lapply(neigh_adjusted,`[[`,"v_train"),
       raw=neigh_data)
}

# ============================================================
# EXPANDING-WINDOW CV: TARGET AND NEIGHBOR PREDICTORS
# ============================================================
# Each fold fits target and neighbor tidal harmonics on its training block.
forward_cv_uv_arx_neighbor <- function(u, v, time, neighbor_raw, p, r, hc,
                                       nfolds=10L, initial_frac=0.5, alpha=1) {
  n_raw <- length(u)
  stopifnot(length(v)==n_raw, length(time)==n_raw, n_raw>max(p,r),
            all(is.finite(u)),all(is.finite(v)),
            all(vapply(neighbor_raw,function(x) length(x$u)==n_raw &&
              length(x$v)==n_raw && all(is.finite(x$u)) &&
              all(is.finite(x$v)),logical(1))),p >= 1L, r >= 1L, nfolds >= 1L,
            initial_frac > 0, initial_frac < 1, !anyNA(time),
            !is.unsorted(time), !anyDuplicated(time))
  lag_start <- max(p,r)
  n <- n_raw-lag_start
  initial <- floor(n*initial_frac)
  if (initial<3L || n-initial<nfolds) stop("Insufficient observations for neighbor forward CV")
  bounds <- floor(seq(initial,n,length.out=nfolds+1L))
  adjust_one <- function(x,train_end,through) {
    fit <- TideHarmonics::ftide(x[seq_len(train_end)],time[seq_len(train_end)],
                                hcn=hc,nodal=FALSE)
    tide <- as.numeric(predict(fit,from=time[1],to=time[through],by=1,msl=FALSE))
    if (length(tide)!=through) stop("Fold tidal prediction length mismatch")
    x[seq_len(through)]-tide
  }
  make_design <- function(train_end,through) {
    ua <- adjust_one(u,train_end,through)
    va <- adjust_one(v,train_end,through)
    cols <- list()
    for (k in seq_len(p)) cols[[paste0("own_u_lag",k)]] <- lagm(ua,k)
    for (k in seq_len(p)) cols[[paste0("own_v_lag",k)]] <- lagm(va,k)
    for (j in seq_along(neighbor_raw)) {
      nu <- adjust_one(neighbor_raw[[j]]$u,train_end,through)
      nv <- adjust_one(neighbor_raw[[j]]$v,train_end,through)
      for (k in seq_len(r)) cols[[paste0("neigh",j,"_u_lag",k)]] <- lagm(nu,k)
      for (k in seq_len(r)) cols[[paste0("neigh",j,"_v_lag",k)]] <- lagm(nv,k)
    }
    valid <- seq.int(lag_start+1L,through)
    X <- do.call(cbind,cols)[valid,,drop=FALSE]
    # Match Method 1 and Method 2 predictor ordering.
    order_v <- c(p + seq_len(p), seq_len(p), 2L*p + seq_len(ncol(X)-2L*p))
    list(Xu=X, Xv=X[,order_v,drop=FALSE], yu=ua[valid], yv=va[valid])
  }
  initial_data <- make_design(lag_start+initial,lag_start+initial)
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
    d <- make_design(lag_start+train_end,lag_start+max(val_idx))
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
# EXPANDING-WINDOW CV FOR AUXILIARY NEIGHBOR UV ARX MODELS
# ============================================================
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

# Method 1 part directory: use the same season and preprocessing settings.
method1_dir <- Sys.getenv("METHOD1_DIR", unset=".")
match_neighbor_index <- function(lat,lon) {
  which(abs(all_loc$lat-lat)<1e-8 & abs(all_loc$lon-lon)<1e-8)
}
read_aux_part <- function(i) {
  if (p != r) return(NULL)
  task <- ((i-1L) %% n_tasks)+1L
  path <- file.path(method1_dir,sprintf("coefficients_uv_arx_part%02d.parquet",task))
  if (!file.exists(path)) return(NULL)
  tryCatch({
    d <- arrow::read_parquet(path,col_select=c("loc_id","origin","window_id","response","predictor","estimate","n_train"))
    d <- d[d$loc_id==all_loc$loc_id[i],,drop=FALSE]
    split(d,as.character(d$window_id))
  },error=function(e) { warning("Cannot read auxiliary part: ",path,": ",conditionMessage(e)); NULL })
}
get_aux_coef <- function(cache,loc,origin,w,r) {
  if (is.null(cache) || is.na(w)) return(NULL)
  d <- cache[[as.character(w)]]
  if (is.null(d)) return(NULL)
  d <- d[d$loc_id==loc & d$origin==origin,,drop=FALSE]
  expected <- c("(Intercept)",paste0("own_u_lag",seq_len(r)),paste0("own_v_lag",seq_len(r)))
  if (nrow(d)!=2L*length(expected) || anyNA(d$n_train) || any(d$n_train!=train_window-r)) return(NULL)
  out <- lapply(c("u","v"),function(resp) {
    z <- d[d$response==resp,,drop=FALSE]
    if (nrow(z)!=length(expected) || anyDuplicated(z$predictor) || !setequal(z$predictor,expected)) return(NULL)
    b <- z$estimate[match(expected,z$predictor)]
    if (any(!is.finite(b))) return(NULL)
    b
  })
  if (any(vapply(out,is.null,logical(1)))) return(NULL)
  cbind(u=out[[1]],v=out[[2]])
}
predict_aux_uv <- function(model,x) {
  as.numeric(c(1,x) %*% model$coefficients)
}

# ============================================================
# BOOTSTRAP PREDICTION INTERVALS: SPARSE UV ARX-NEIGHBOR
# ============================================================

bootstrap_pi_uv_neighbor <- function(
    fit_u, fit_v,
    lambda_u, lambda_v,
    x_train_u, x_train_v,
    y_train_u, y_train_v,
    u_train, v_train,
    neighbor_train,
    neigh_models,
    p, r, H, B,
    levels = pi_levels) {
  
  # ----------------------------------------------------------
  # Target fitted values and paired residuals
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
    warning("Insufficient finite target residual pairs for bootstrap PI.")
    return(NULL)
  }
  
  # Center paired target residuals
  res <- sweep(
    res,
    2,
    colMeans(res),
    "-"
  )
  
  # ----------------------------------------------------------
  # Neighbor residuals
  # ----------------------------------------------------------
  
  neigh_res <- lapply(
    seq_along(neigh_models),
    function(j) {
      
      rr <- neigh_models[[j]]$residuals

      keep_j <- is.finite(rr[, "u"]) &
        is.finite(rr[, "v"])
      
      rr <- rr[keep_j, , drop = FALSE]
      
      if (nrow(rr) < 2L) {
        return(NULL)
      }
      
      sweep(
        rr,
        2,
        colMeans(rr),
        "-"
      )
    }
  )
  
  if (any(vapply(neigh_res, is.null, logical(1)))) {
    warning("Insufficient finite neighbor residual pairs for bootstrap PI.")
    return(NULL)
  }
  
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
    
    # Resample paired target training residuals
    id_train <- sample(
      seq_len(nrow(res)),
      size = nrow(res),
      replace = TRUE
    )
    
    y_boot_u <- fitted_u_boot + res[id_train, "u"]
    y_boot_v <- fitted_v_boot + res[id_train, "v"]
    
    # Refit target models at originally selected lambdas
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

    # Start from actual training histories
    u_hist_b <- u_train
    v_hist_b <- v_train
    
    neigh_u_hist_b <- neighbor_train$u_hist
    neigh_v_hist_b <- neighbor_train$v_hist
    
    for (hh in seq_len(H)) {
      
      # Target lags
      u_lags <- rev(tail(u_hist_b, p))
      v_lags <- rev(tail(v_hist_b, p))
      
      # Neighbor lags
      neigh_lags <- unlist(
        lapply(
          seq_along(neigh_u_hist_b),
          function(j) {
            c(
              rev(tail(neigh_u_hist_b[[j]], r)),
              rev(tail(neigh_v_hist_b[[j]], r))
            )
          }
        )
      )
      
      xnew_u_b <- matrix(
        c(u_lags, v_lags, neigh_lags),
        nrow = 1
      )
      
      xnew_v_b <- matrix(
        c(v_lags, u_lags, neigh_lags),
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
      
      # Joint target innovation
      id_future <- sample(
        seq_len(nrow(res)),
        size = 1L
      )
      
      sim_u <- mean_u_b + res[id_future, "u"]
      sim_v <- mean_v_b + res[id_future, "v"]
      
      boot_u[b, hh] <- sim_u
      boot_v[b, hh] <- sim_v
      
      # Feed simulated target values back
      u_hist_b <- c(u_hist_b, sim_u)
      v_hist_b <- c(v_hist_b, sim_v)
      
      # --------------------------------------------------------
      # Simulate neighbors recursively
      # --------------------------------------------------------
      
      for (j in seq_along(neigh_models)) {
        
        nu_lags <- rev(
          tail(neigh_u_hist_b[[j]], r)
        )
        
        nv_lags <- rev(
          tail(neigh_v_hist_b[[j]], r)
        )
        
        mean_n <- predict_aux_uv(neigh_models[[j]], c(nu_lags,nv_lags))
        mean_nu <- mean_n[1L]
        mean_nv <- mean_n[2L]

        res_j <- neigh_res[[j]]
        
        id_n_future <- sample(
          seq_len(nrow(res_j)),
          size = 1L
        )
        
        sim_nu <- mean_nu + res_j[id_n_future, "u"]
        sim_nv <- mean_nv + res_j[id_n_future, "v"]
        
        neigh_u_hist_b[[j]] <- c(
          neigh_u_hist_b[[j]],
          sim_nu
        )
        
        neigh_v_hist_b[[j]] <- c(
          neigh_v_hist_b[[j]],
          sim_nv
        )
      }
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
  
  if (N < train_window + H) {
    warning("Insufficient observations for ", current_loc)
    next
  }
  
  forecast_origins <- seq(
    from = train_window,
    to = N - H,
    by = step_hours
  )
  
  # -------------------- Identify spatial neighbors --------------------
  neighbors <- find_nearest_coords(current_lat,current_lon)
  # Read only the required Method 1 parts once per target location.
  aux_cache <- list()
  aux_series <- list()
  for (j in seq_len(nrow(neighbors))) {
    ni <- match_neighbor_index(neighbors$lat[j],neighbors$lon[j])
    if (length(ni)==1L) {
      aux_cache[as.character(ni)] <- list(read_aux_part(ni))
      aux_series[[as.character(ni)]] <- get_series(ni)
    }
  }
  
  
  # ==========================================================
  # PARALLEL ROLLING WINDOWS
  # ==========================================================
  window_ids <- seq_along(forecast_origins)
  window_chunks <- split(window_ids,ceiling(seq_along(window_ids)/16L))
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
        
        dat <- dat_full[window_start:test_end, , drop = FALSE]
        origin_time <- dat_full$time[origin]
        
        # -------------------- Train/test split --------------------
        n_total <- nrow(dat)
        n_train_raw <- n_total - H
        
        train_idx <- seq_len(n_train_raw)
        test_idx <- (n_train_raw + 1L):n_total
        
        actual_u <- dat$u[test_idx]
        actual_v <- dat$v[test_idx]
        
        test_observed_raw <- dat$imputation[test_idx] == 0
        
        if (!any(test_observed_raw)) {
          warning(
            "No originally observed test values for ",
            current_loc, " window ", w
          )
          next
        }
        
        # -------------------- Spatial imputation --------------------
        dat_train <- dat[train_idx,,drop=FALSE]
        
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
        # TARGET TIDAL ADJUSTMENT: TRAINING DATA ONLY
        # ========================================================
        
        fit_harmonics_u <- TideHarmonics::ftide(
          dat$u[train_idx],
          dat$time[train_idx],
          hcn = hc,
          nodal = FALSE
        )
        
        fit_harmonics_v <- TideHarmonics::ftide(
          dat$v[train_idx],
          dat$time[train_idx],
          hcn = hc,
          nodal = FALSE
        )
        
        u_tide_train <- predict(
          fit_harmonics_u,
          from = min(dat$time[train_idx]),
          to = max(dat$time[train_idx]),
          by = 1,
          msl = FALSE
        )
        
        v_tide_train <- predict(
          fit_harmonics_v,
          from = min(dat$time[train_idx]),
          to = max(dat$time[train_idx]),
          by = 1,
          msl = FALSE
        )
        
        u_tide_test <- predict(
          fit_harmonics_u,
          from = min(dat$time[test_idx]),
          to = max(dat$time[test_idx]),
          by = 1,
          msl = FALSE
        )
        
        v_tide_test <- predict(
          fit_harmonics_v,
          from = min(dat$time[test_idx]),
          to = max(dat$time[test_idx]),
          by = 1,
          msl = FALSE
        )
        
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
        
        colnames(own_u_train) <- paste0("own_u_lag", seq_len(p))
        colnames(own_v_train) <- paste0("own_v_lag", seq_len(p))
        
        valid_train <- (max(p, r) + 1L):length(u_train)
        
        y_train_u <- u_train[valid_train]
        y_train_v <- v_train[valid_train]

        # ========================================================
        # NEIGHBOR TRAINING DATA
        # ========================================================
        
        neighbor_train <- prepare_neighbor_training(
          neighbors=neighbors,df=df,dat=dat,r=r,hc=hc,H=H,aux_series=aux_series
        )
        
        if (is.null(neighbor_train)) {
          warning(
            "No aligned neighbors for ",
            current_loc, " window ", w
          )
          next
        }
        
        # ========================================================
        # MODEL 2: SPARSE UV ARX-NEIGHBOR
        # ========================================================
    
        # Target + neighbor lag predictors
        x_train_u_n <- cbind(
          own_u_train,
          own_v_train,
          neighbor_train$lags
        )[valid_train, , drop=FALSE]
    
        x_train_v_n <- cbind(
          own_v_train,
          own_u_train,
          neighbor_train$lags
        )[valid_train, , drop=FALSE]
    
        # -------------------- Select lambda -----------------------
        cv <- forward_cv_uv_arx_neighbor(
          u=dat$u[train_idx], v=dat$v[train_idx], time=dat$time[train_idx],
          neighbor_raw=neighbor_train$raw, p=p, r=r, hc=hc,
          nfolds=10L, initial_frac=0.5, alpha=1
        )
        lambda_u_n <- cv$u$lambda.min
        lambda_v_n <- cv$v$lambda.min

        # -------------------- Final target LASSO models ----------
        fit_u_n <- glmnet::glmnet(
          x_train_u_n,
          y_train_u,
          alpha=1,
          lambda=lambda_u_n
        )
    
        fit_v_n <- glmnet::glmnet(
          x_train_v_n,
          y_train_v,
          alpha=1,
          lambda=lambda_v_n
        )
    
        # Extract maximum selected lags
        lags_u <- get_max_lags(fit_u_n, lambda_u_n)
        lags_v <- get_max_lags(fit_v_n, lambda_v_n)
    
        max_own_lag <- max_lag(lags_u["max_own_lag"], lags_v["max_own_lag"])
        max_neigh_lag <- max_lag(lags_u["max_neigh_lag"], lags_v["max_neigh_lag"])
        max_overall_lag <- max_lag(max_own_lag, max_neigh_lag)
    
        max_lag_results[[length(max_lag_results) + 1L]] <- data.frame(
          method = "Sparse UV ARX-neighbor",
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
        # AUXILIARY RECURSIVE FORECASTING MODELS FOR NEIGHBORS
        # ========================================================
        
        neigh_models <- lapply(seq_along(neighbor_train$u_hist), function(j) {
          nu <- neighbor_train$u_hist[[j]]
          nv <- neighbor_train$v_hist[[j]]
          raw <- neighbor_train$raw[[j]]
          valid <- seq.int(r + 1L, length(nu))
          X <- cbind(sapply(seq_len(r), function(k) lagm(nu,k)), sapply(seq_len(r), function(k) lagm(nv,k)))[valid,,drop=FALSE]
          colnames(X) <- c(paste0("own_u_lag",seq_len(r)),paste0("own_v_lag",seq_len(r)))
          Xv <- X[,c(r+seq_len(r),seq_len(r)),drop=FALSE]
          Y <- cbind(u=nu[valid],v=nv[valid])
          cached <- get_aux_coef(aux_cache[[as.character(raw$neighbor_i)]], all_loc$loc_id[raw$neighbor_i], origin_time, raw$neighbor_w, r)
          if (!is.null(cached)) {
            coefficients <- cached
          } else {
            cv <- forward_cv_uv_arx(raw$u,raw$v,dat$time[train_idx],p=r,hc=hc,nfolds=10L,initial_frac=0.5,alpha=1)
            fit_u <- glmnet::glmnet(X,Y[,"u"],alpha=1,lambda=cv$u$lambda.min)
            fit_v <- glmnet::glmnet(Xv,Y[,"v"],alpha=1,lambda=cv$v$lambda.min)
            cu <- coef(fit_u,s=cv$u$lambda.min)
            cvv <- coef(fit_v,s=cv$v$lambda.min)
            expected <- c("(Intercept)",colnames(X))
            coefficients <- cbind(u=as.numeric(cu[match(expected,rownames(cu)),1]),v=as.numeric(cvv[match(expected,rownames(cvv)),1]))
          }
          list(coefficients=coefficients, residuals=Y-cbind(1,X)%*%coefficients)
        })

        # ========================================================
        # FIXED-ORIGIN RECURSIVE TARGET + NEIGHBOR FORECASTING
        # ========================================================
    
        # Target histories available at the forecast origin
        u_hist <- u_train
        v_hist <- v_train
    
        # Neighbor histories available at the forecast origin
        neigh_u_hist <- neighbor_train$u_hist
        neigh_v_hist <- neighbor_train$v_hist
    
        pred_u_adj_n <- numeric(H)
        pred_v_adj_n <- numeric(H)
    
        for (hh in seq_len(H)) {
      
          # -------------------- Target lags -----------------------
          u_lags <- rev(tail(u_hist, p))
          v_lags <- rev(tail(v_hist, p))
      
          # -------------------- Neighbor lags ---------------------
          # At h > 1, these contain recursively forecast neighbor
          # values rather than observed future values.
          neigh_lags <- unlist(
            lapply(
              seq_along(neigh_u_hist),
              function(j) {
                c(
                  rev(tail(neigh_u_hist[[j]], r)),
                  rev(tail(neigh_v_hist[[j]], r))
                )
              }
            )
          )
      
          # -------------------- Forecast target -------------------
          xnew_u <- matrix(
            c(u_lags, v_lags, neigh_lags),
            nrow=1
          )
      
          xnew_v <- matrix(
            c(v_lags, u_lags, neigh_lags),
            nrow=1
          )
      
          pred_u_adj_n[hh] <- as.numeric(
            predict(
              fit_u_n,
              newx=xnew_u,
              s=lambda_u_n
            )
          )
      
          pred_v_adj_n[hh] <- as.numeric(
            predict(
              fit_v_n,
              newx=xnew_v,
              s=lambda_v_n
            )
          )
      
          # Feed target forecasts back; do NOT use test observations
          u_hist <- c(
            u_hist,
            pred_u_adj_n[hh]
          )
      
          v_hist <- c(
            v_hist,
            pred_v_adj_n[hh]
          )
      
          # ======================================================
          # FORECAST EACH NEIGHBOR ONE STEP AHEAD
          # ======================================================
      
          for (j in seq_along(neigh_models)) {
        
            nu_lags <- rev(
              tail(
                neigh_u_hist[[j]],
                r
              )
            )
        
            nv_lags <- rev(
              tail(
                neigh_v_hist[[j]],
                r
              )
            )
        
            pred_n <- predict_aux_uv(neigh_models[[j]], c(nu_lags,nv_lags))
            pred_nu <- pred_n[1L]
            pred_nv <- pred_n[2L]

            # Feed forecasted neighbor values back for next horizon
            neigh_u_hist[[j]] <- c(
              neigh_u_hist[[j]],
              pred_nu
            )
        
            neigh_v_hist[[j]] <- c(
              neigh_v_hist[[j]],
              pred_nv
            )
          }
        }
    
        # Add target-location tidal component back
        pred_u_n <- pred_u_adj_n + u_tide_test
        pred_v_n <- pred_v_adj_n + v_tide_test
    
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
            bootstrap_pi_uv_neighbor(
              fit_u = fit_u_n,
              fit_v = fit_v_n,
              lambda_u = lambda_u_n,
              lambda_v = lambda_v_n,
              x_train_u = x_train_u_n,
              x_train_v = x_train_v_n,
              y_train_u = y_train_u,
              y_train_v = y_train_v,
              u_train = u_train,
              v_train = v_train,
              neighbor_train = neighbor_train,
              neigh_models = neigh_models,
              r = r,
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
            fit_response <- fit_u_n
            lambda_response <- lambda_u_n
            n_train_response <- nrow(x_train_u_n)
          } else {
            fit_response <- fit_v_n
            lambda_response <- lambda_v_n
            n_train_response <- nrow(x_train_v_n)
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
            method = "Sparse UV ARX-neighbor",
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
                method = "Sparse UV ARX-neighbor",
                loc_id = current_loc,
                lat = current_lat,
                lon = current_lon,
                window_id = w,
                origin = origin_time,
                horizon = hh,
            
                actual_u = actual_u[hh],
                pred_u = pred_u_n[hh],
            
                lower_u_90 = pi_boot$lower_u_90[hh],
                upper_u_90 = pi_boot$upper_u_90[hh],
            
                lower_u_95 = pi_boot$lower_u_95[hh],
                upper_u_95 = pi_boot$upper_u_95[hh],
            
                lower_u_99 = pi_boot$lower_u_99[hh],
                upper_u_99 = pi_boot$upper_u_99[hh],
            
                actual_v = actual_v[hh],
                pred_v = pred_v_n[hh],
            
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
    
        # Target training fitted values
        fitted_u_n <- as.numeric(
          predict(
            fit_u_n,
            newx=x_train_u_n,
            s=lambda_u_n
          )
        )
    
        fitted_v_n <- as.numeric(
          predict(
            fit_v_n,
            newx=x_train_v_n,
            s=lambda_v_n
          )
        )
    
        # Target training residuals
        res_u_n <- y_train_u - fitted_u_n
        res_v_n <- y_train_v - fitted_v_n
    
        # Contemporaneous residual u-v correlation
        res_cor_uv_n <- stats::cor(
          res_u_n,
          res_v_n,
          use="complete.obs"
        )
    
        # Ljung-Box tests
        LB_u_n <- res_box_test(
          res_u_n,
          "LB"
        )
    
        LB_v_n <- res_box_test(
          res_v_n,
          "LB"
        )
    
        # McLeod-Li-type tests
        ML_u_n <- res_box_test(
          res_u_n,
          "ML"
        )
    
        ML_v_n <- res_box_test(
          res_v_n,
          "ML"
        )
    
        # Engle's ARCH-LM tests
        ARCH_u_n <- arch_test(res_u_n)
        ARCH_v_n <- arch_test(res_v_n)
    
        # Residual cross-correlation
        cc_n <- stats::ccf(
          res_u_n,
          res_v_n,
          lag.max=res_ccf_lag,
          plot=FALSE
        )
    
        idx_n <- which.max(
          abs(cc_n$acf)
        )
    
        # Store diagnostic results
        res_diag_result[[length(res_diag_result)+1L]] <-
          data.frame(
            method="Sparse UV ARX-neighbor",
            loc_id=current_loc,
            lat=current_lat,
            lon=current_lon,
            window_id=w,
            origin=origin_time,
            n_resid=length(res_u_n),
        
            LB_u=LB_u_n,
            LB_v=LB_v_n,
        
            ML_u=ML_u_n,
            ML_v=ML_v_n,
        
            ARCH_u=ARCH_u_n,
            ARCH_v=ARCH_v_n,
        
            res_cor_uv=res_cor_uv_n,
        
            strongest_CCF=
              as.numeric(cc_n$acf[idx_n]),
        
            CCF_lag=
              as.integer(round(cc_n$lag[idx_n]))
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
          "- Sparse UV ARX-neighbor elapsed time:",
          round(elapsed, 2),
          "seconds\n"
        )
    
      } # rolling-window loop
      
      list(coefficients=coef_results,max_lag=max_lag_results,
           hourly=hourly_results,diagnostics=res_diag_result)
      
    },
    future.seed=TRUE,
    future.scheduling=Inf
  )
  
  coef_results <- c(coef_results,unlist(lapply(parallel_results,`[[`,"coefficients"),recursive=FALSE))
  max_lag_results <- c(max_lag_results,unlist(lapply(parallel_results,`[[`,"max_lag"),recursive=FALSE))
  hourly_results <- c(hourly_results,unlist(lapply(parallel_results,`[[`,"hourly"),recursive=FALSE))
  res_diag_result <- c(res_diag_result,unlist(lapply(parallel_results,`[[`,"diagnostics"),recursive=FALSE))
  rm(parallel_results)
  
  cat(
    current_loc,
    "(all windows) - Sparse UV ARX-neighbor done\n"
  )
  
} # location loop


# ============================================================
# SAVE METHOD 2 OUTPUTS
# ============================================================

# -------------------- All coefficients --------------------
coef_df <- dplyr::bind_rows(coef_results) %>%
  dplyr::arrange(loc_id,window_id,response,predictor)
arrow::write_parquet(coef_df,
  sink=sprintf("coefficients_uv_arx_neighbor_part%02d.parquet",task_id),
  compression="zstd")

# -------------------- Maximum selected lags --------------------
max_lag_df <- dplyr::bind_rows(max_lag_results) %>%
  dplyr::arrange(loc_id, window_id)

readr::write_csv(
  max_lag_df,
  sprintf("max_lags_uv_arx_neighbor_part%02d.csv", task_id)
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
    "hourly_forecast_uv_arx_neighbor_12hours_part%02d.csv",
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
    "residual_diagnostics_uv_arx_neighbor_part%02d.csv",
    task_id
  )
)

cat(
  "Method 2: Sparse UV ARX-neighbor completed successfully.\n"
)
