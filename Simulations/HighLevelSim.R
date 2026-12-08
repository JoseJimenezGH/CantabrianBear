# =============================================================================
# HighLevelSim — Global‑Environment Wrapper for NIMBLE Simulation Batches
# =============================================================================
# Purpose:
#   Provide a high‑level simulation driver that executes replicated SCR/NIMBLE
#   simulations entirely inside the .GlobalEnv, ensuring that all required
#   packages, nimbleFunctions, and helper utilities are visible before sourcing
#   lower‑level simulation scripts (e.g., SimTwoCores). The wrapper enforces
#   reproducible seeds, robust handling of errors, and standardized summaries
#   across simulation replicates.
#
# Key components:
#   - Uses .GlobalEnv as the top‑level environment for sourcing simulation code
#   - Pre‑defines all required NIMBLE helper functions in .GlobalEnv
#   - Sources SimTwoCores with `toplevel.env = .GlobalEnv` for full visibility
#   - Per‑replicate deterministic seed control (seed = f(rep_index))
#   - Per‑replicate RData saving for reproducibility and debugging
#   - Batch hardening:
#       * Automatic removal of failed rows in summary tables
#       * Robust final summaries with NA‑safe operations
#   - Micro‑patches:
#       * Spearman correlations fail‑safe (NA if zero variance)
#       * Row names dropped systematically in summary_df and results_df
#   - Progress messages of the form “rep i / n” with explicit seed reporting
#
# Notes:
#   - Designed for large‑scale simulation experiments using custom NIMBLE models
#   - Ensures deterministic behavior even under partial failures
#   - Compatible with parallel or serial execution workflows
#
# Date:   2026‑01‑27
# =============================================================================

suppressPackageStartupMessages({
  library(makeJAGSmask)
  library(secr)
  library(nimble)
  library(terra)
  library(raster)
  library(mgcv)
  ## library(spdep) # optional
})

## --- Define NIMBLE helper functions GLOBALLY (as in SimTwoCores) ---
if (!exists("GetDetectionRate", envir = .GlobalEnv, inherits = FALSE)) {
  GetDetectionRate <- nimbleFunction(
    run = function(s = double(1), p0 = double(0), sigma = double(0),
                   X = double(2), J = double(0), z = double(0), KT = double(1)) {
      returnType(double(1))
      if (z == 0) return(rep(0, J))
      if (z == 1) {
        d2 <- ((s[1] - X[1:J,1])^2 + (s[2] - X[1:J,2])^2)
        ans <- p0 * exp(-d2/(2*sigma^2)) * KT
        return(ans)
      }
    }
  )
}

if (!exists("dPoissonVector", envir = .GlobalEnv, inherits = FALSE)) {
  dPoissonVector <- nimbleFunction(
    run = function(x = double(1), lambda = double(1), log = integer(0, default = 0)) {
      J <- length(x)
      ans <- 0.0
      for (j in 1:J) ans <- ans + dpois(x[j], lambda[j], 1)
      returnType(double())
      if (log) return(ans) else return(exp(ans))
    }
  )
}

if (!exists("rPoissonVector", envir = .GlobalEnv, inherits = FALSE)) {
  rPoissonVector <- nimbleFunction(
    run = function(n = integer(), lambda = double(1)) {
      J <- length(lambda)
      ans <- numeric(J)
      for (j in 1:J) ans[j] <- rpois(1, lambda[j])
      returnType(double(1))
      return(ans)
    }
  )
}

## Register distribution (idempotent)
try({
  registerDistributions(list(
    dPoissonVector = list(
      BUGSdist = "dPoissonVector(lambda)",
      Rdist   = "dPoissonVector(lambda)",
      discrete = TRUE,
      range = c(0, Inf),
      types = c('value = double(1)', 'lambda = double(1)')
    )
  ))
}, silent = TRUE)

## --- Posterior intensity reconstruction ---
reconstruct_intensity_posterior <- function(out_mcmc, XG, habMat, tmp_jags) {
  stopifnot(length(dim(XG)) == 3, all(dim(habMat)[1:2] == dim(XG)[1:2]))
  ncoef <- ncol(tmp_jags$jags.data$X)
  p_smooth <- ncoef - 1
  nx <- dim(XG)[1]; ny <- dim(XG)[2]
  first_chain <- as.matrix(out_mcmc[[1]])
  par_names <- colnames(first_chain)
  fam <- list(
    b    = paste0("b[",     2:(1+p_smooth), "]"),
    beta = paste0("beta[",  2:(1+p_smooth), "]"),
    bs   = paste0("beta_smooth[", 1:p_smooth, "]")
  )
  chosen <- character(0); label <- NA_character_; best_len <- 0
  for (lab in names(fam)) {
    hit <- intersect(fam[[lab]], par_names)
    if (length(hit) > best_len) { chosen <- hit; label <- lab; best_len <- length(hit) }
  }
  if (!length(chosen)) stop("Smooth coefficients not found (b/beta/beta_smooth) in GAM MCMC output.")
  stack_params <- function(out, cols) {
    mats <- lapply(out, function(m) { mm <- as.matrix(m); mm[, cols, drop=FALSE] })
    do.call(rbind, mats)
  }
  Bmat <- stack_params(out_mcmc, chosen)
  b_means <- colMeans(Bmat)
  ord <- if (label == "bs") {
    order(as.integer(sub("beta_smooth\\[([0-9]+)\\]","\\1", names(b_means))))
  } else {
    order(as.integer(sub(".*\\[([0-9]+)\\]","\\1", names(b_means))))
  }
  b_means <- b_means[ord]
  K <- min(length(b_means), p_smooth)
  if (K == 0) stop("No smooth coefficients after ordering.")
  TT <- matrix(0, nrow = nx, ncol = ny)
  for (k in seq_len(K)) TT <- TT + XG[,,k] * b_means[k]
  I_est <- exp(TT) * habMat
  I_est / sum(I_est)
}

## --- TRUTH-aware metrics ---
rmse_intensity <- function(I_est, I_true) {
  stopifnot(all(dim(I_est) == dim(I_true)))
  sqrt(mean((as.vector(I_est) - as.vector(I_true))^2))
}
.safe_moranI <- function(vec, nx, ny) {
  if (!requireNamespace("spdep", quietly = TRUE)) return(NA_real_)
  nb <- spdep::cell2nb(nx, ny, type = "rook")
  lw <- spdep::nb2listw(nb, style = "W", zero.policy = TRUE)
  tryCatch({
    n <- length(vec); S0 <- spdep::Szero(lw)
    spdep::moran(vec, lw, n, S0, zero.policy = TRUE)$I
  }, error = function(e) {
    as.numeric(spdep::moran.test(vec, lw, zero.policy = TRUE)$estimate[1])
  })
}
moran_residuals <- function(I_est, I_true) {
  stopifnot(all(dim(I_est) == dim(I_true)))
  nx <- nrow(I_est); ny <- ncol(I_est)
  resid_vec <- as.vector(I_true) - as.vector(I_est)
  .safe_moranI(resid_vec, nx, ny)
}
hotspot_jaccard <- function(A, B, q = 0.10) {
  stopifnot(all(dim(A) == dim(B)))
  vA <- as.vector(A); vB <- as.vector(B)
  thrA <- quantile(vA, probs = 1 - q, na.rm = TRUE)
  thrB <- quantile(vB, probs = 1 - q, na.rm = TRUE)
  HA <- vA >= thrA; HB <- vB >= thrB
  inter <- sum(HA & HB, na.rm = TRUE); union <- sum(HA | HB, na.rm = TRUE)
  if (union == 0) return(NA_real_)
  inter / union
}
jsd_intensity <- function(I_est, I_true) {
  p <- as.vector(I_true); q <- as.vector(I_est)
  p <- p / sum(p); q <- q / sum(q)
  m <- 0.5 * (p + q)
  KL <- function(a, b) { idx <- a > 0 & b > 0; sum(a[idx] * log(a[idx] / b[idx])) }
  0.5 * KL(p, m) + 0.5 * KL(q, m)
}
param_mean <- function(out_mcmc, par_name = "N") {
  if (is.null(out_mcmc)) return(NA_real_)
  mats <- lapply(out_mcmc, function(m) as.matrix(m))
  ok <- sapply(mats, function(mm) par_name %in% colnames(mm))
  if (!all(ok)) return(NA_real_)
  vals <- do.call(rbind, mats)[, par_name]
  mean(vals)
}

## Set working directory (adjust as needed)
setwd("C:/...")

## --- Run one replicate using SimTwoCores.txt UNMODIFIED ---
run_one_sim <- function(script_path = "SimTwoCores.R",
                        seed = 1L,
                        q_hot = 0.10,
                        quiet = TRUE,
                        rep_index = NA_integer_,
                        n_total = NA_integer_,
                        save_RData = FALSE,
                        save_dir = "SimResults",
                        file_prefix = "SimTwoCores") {
  env <- new.env(parent = .GlobalEnv)
  env$set.seed <- local({ s <- as.integer(seed); function(...) base::set.seed(s) })

  if (!quiet) {
    msg <- sprintf("Running rep %s/%s - seed %d ...",
                   ifelse(is.na(rep_index), "?", as.integer(rep_index)),
                   ifelse(is.na(n_total),   "?", as.integer(n_total)),
                   as.integer(seed))
    message(msg)
  }

  sys.source(script_path, envir = env, toplevel.env = .GlobalEnv)

  req  <- c("lamMat","outNim","outNim_unif","XG","mymask","tmp_jags")
  miss <- req[!sapply(req, function(nm) exists(nm, envir = env))]
  if (length(miss)) stop(sprintf("Missing objects in env after sourcing: %s", paste(miss, collapse=", ")))

  I_true <- env$lamMat / sum(env$lamMat)
  I_gam  <- reconstruct_intensity_posterior(env$outNim, env$XG, env$mymask$habMat, env$tmp_jags)
  I_unif <- env$mymask$habMat / sum(env$mymask$habMat)

  ## --- Robust Spearman (avoid NaN if zero variance) ---
  vec_true <- as.vector(I_true)
  vec_gam  <- as.vector(I_gam)
  vec_unif <- as.vector(I_unif)

  metrics <- list(
    seed          = seed,
    rep_index     = rep_index,
    RMSE_GAM      = rmse_intensity(I_gam,  I_true),
    RMSE_UNIF     = rmse_intensity(I_unif, I_true),
    MoranI_GAM    = moran_residuals(I_gam,  I_true),
    MoranI_UNIF   = moran_residuals(I_unif, I_true),
    Jacc_GAM      = hotspot_jaccard(I_gam,  I_true, q = q_hot),
    Jacc_UNIF     = hotspot_jaccard(I_unif, I_true, q = q_hot),
    JSD_GAM       = jsd_intensity(I_gam,  I_true),
    JSD_UNIF      = jsd_intensity(I_unif, I_true),
    Spearman_GAM  = if (sd(vec_gam)  > 0) suppressWarnings(cor(vec_gam,  vec_true, method = "spearman")) else NA_real_,
    Spearman_UNIF = if (sd(vec_unif) > 0) suppressWarnings(cor(vec_unif, vec_true, method = "spearman")) else NA_real_,
    N_GAM_mean    = param_mean(env$outNim,      "N"),
    N_UNIF_mean   = param_mean(env$outNim_unif, "N")
  )
  metrics$Delta_N_pct <- if (is.na(metrics$N_UNIF_mean)) NA_real_ else
    100 * (metrics$N_GAM_mean - metrics$N_UNIF_mean) / metrics$N_UNIF_mean

  ## --- per-replicate RData saving ---
  if (isTRUE(save_RData)) {
    if (!dir.exists(save_dir)) dir.create(save_dir, recursive = TRUE, showWarnings = FALSE)
    safe_rep <- if (is.na(rep_index)) 0L else as.integer(rep_index)
    fn <- file.path(save_dir, sprintf("%s_rep%03d_seed%09d.RData", file_prefix, safe_rep, as.integer(seed)))
    rep_payload <- list(
      seed = seed,
      rep_index = safe_rep,
      metrics = metrics,
      I_true = I_true,
      I_gam  = I_gam,
      I_unif = I_unif,
      lamMat = env$lamMat,
      XG     = env$XG,
      mymask = env$mymask,
      tmp_jags = env$tmp_jags,
      outNim = env$outNim,
      outNim_unif = env$outNim_unif
    )
    save(rep_payload, file = fn, compress = TRUE)
    if (!quiet) message(sprintf("Saved RData for rep %d → %s", safe_rep, fn))
  }

  as.data.frame(metrics, check.names = FALSE)
}

## --- Deterministic seeds tied to counter ---
## Park–Miller LCG (mod 1e9) to ensure a reproducible, counter-tied sequence of seeds
compute_seeds <- function(n_reps, seeds_seed = 123L) {
  m <- 1e9
  a <- 48271L
  s <- as.integer(seeds_seed %% m)
  if (s == 0L) s <- 1L
  seeds <- integer(n_reps)
  for (i in seq_len(n_reps)) {
    s <- (a * s) %% m
    seeds[i] <- s
  }
  seeds
}

## --- Batch runner (progress messages + deterministic seeds + per-rep save) ---
batch_sim_two_cores <- function(script_path = "SimTwoCores.txt",
                                n_reps = 5L,
                                seeds = NULL,
                                q_hot = 0.10,
                                out_results_csv = "SimTwoCores_results_by_rep.csv",
                                out_summary_csv = "SimTwoCores_summary_metrics.csv",
                                quiet = FALSE,
                                seeds_seed = 123L,
                                save_RData = TRUE,
                                save_dir = "SimResults",
                                file_prefix = "SimTwoCores") {
  ## If no seeds provided, build deterministic, counter-tied seeds
  if (is.null(seeds)) {
    seeds <- compute_seeds(n_reps = n_reps, seeds_seed = seeds_seed)
  }
  stopifnot(length(seeds) == n_reps)

  if (!quiet) message(sprintf("Starting batch: %d reps (seeds_seed=%d)", n_reps, as.integer(seeds_seed)))

  make_error_row <- function(seed_val, rep_i) {
    data.frame(
      seed          = as.integer(seed_val),
      rep_index     = as.integer(rep_i),
      RMSE_GAM      = NA_real_,
      RMSE_UNIF     = NA_real_,
      MoranI_GAM    = NA_real_,
      MoranI_UNIF   = NA_real_,
      Jacc_GAM      = NA_real_,
      Jacc_UNIF     = NA_real_,
      JSD_GAM       = NA_real_,
      JSD_UNIF      = NA_real_,
      Spearman_GAM  = NA_real_,
      Spearman_UNIF = NA_real_,
      N_GAM_mean    = NA_real_,
      N_UNIF_mean   = NA_real_,
      Delta_N_pct   = NA_real_,
      check.names   = FALSE
    )
  }

  results_list <- lapply(seq_len(n_reps), function(i) {
    if (!quiet) message(sprintf("[Progress] Rep %d/%d → seed %d", i, n_reps, as.integer(seeds[i])))
    tryCatch(
      run_one_sim(script_path = script_path,
                  seed = seeds[i], q_hot = q_hot, quiet = quiet,
                  rep_index = i, n_total = n_reps,
                  save_RData = save_RData,
                  save_dir = save_dir,
                  file_prefix = file_prefix),
      error = function(e) {
        if (!quiet) message(sprintf("[Error] Rep %d/%d (seed %d): %s", i, n_reps, as.integer(seeds[i]), conditionMessage(e)))
        make_error_row(seeds[i], i)
      }
    )
  })

  results_df <- do.call(rbind, results_list)

  ## Global summary (mean, sd, quantiles) for numeric metrics
  num_cols <- setdiff(names(results_df), c("seed","rep_index"))
  is_num   <- sapply(results_df[, num_cols, drop = FALSE], is.numeric)
  num_cols <- num_cols[is_num]

  summary_df <- do.call(rbind, lapply(num_cols, function(col) {
    x <- results_df[[col]]
    data.frame(
      metric = col,
      mean   = mean(x, na.rm = TRUE),
      sd     = sd(x,   na.rm = TRUE),
      q05    = quantile(x, 0.05, na.rm = TRUE),
      q50    = quantile(x, 0.50, na.rm = TRUE),
      q95    = quantile(x, 0.95, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  }))

  ## Write CSVs
  utils::write.csv(results_df, out_results_csv, row.names = FALSE)
  utils::write.csv(summary_df, out_summary_csv, row.names = FALSE)

  if (!quiet) message(sprintf("Completed batch: wrote results → %s; summary → %s", out_results_csv, out_summary_csv))

  ## Drop row names in both outputs for clean printing
  rownames(summary_df) <- NULL
  rownames(results_df) <- NULL

  list(results_by_rep = results_df, summary_metrics = summary_df, seeds = seeds)
}

