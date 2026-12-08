# =============================================================================
# Simulation Pipeline for SCR-GAM and SCR-Uniform Models
# Patchy-Habitat Mask Construction, Two-Core Density Surface,
# Posterior Reconstruction, and NIMBLE Model Execution
# Low scenario: beta_true = 0.575 | spatial smooths: s(x, k = 6) + s(y, k = 3)
# =============================================================================
# Purpose:
#   Build a complete reproducible simulation environment for testing
#   Spatial Capture-Recapture (SCR) models under both GAM-based and
#   uniform spatial intensity formulations. The script constructs a
#   patchy-habitat mask, simulates a two-core Gaussian density surface,
#   generates activity centers and detection data, prepares covariate
#   arrays from a GAM basis (mgcv::jagam), and fits SCR-GAM and SCR-Uniform
#   models using NIMBLE with custom distributions and initialization routines.
#
# Key components:
#   - Loading required SCR/NIMBLE packages and helper tools
#   - Building a polygon-bounded habitat mask using `secr` and `makeJAGSmask`
#   - Constructing a two-core Gaussian density field and z-scored covariate layer
#   - Simulating true activity centers (ACs) from spatial intensity
#   - Simulating Poisson trap counts under pixel-space distances
#   - Data augmentation and construction of y matrices
#   - Generation of GAM-based design matrices via `mgcv::jagam`
#   - Reshaping basis functions into 3D arrays for SCR-GAM
#   - Preparing model constants, data lists, and robust initialization functions
#   - Full NIMBLE workflows:
#       * SCR-GAM model (additive spatial smooth intensity)
#       * SCR-Uniform model (constant intensity over habitat)
#   - Posterior extraction, intensity reconstruction, and diagnostic summaries
#
# Requirements:
#   - R packages:
#       secr, nimble, makeJAGSmask, scrbook,
#       terra, raster, mgcv, coda
#   - External files:
#       none required; simulation is self-contained
#
# Inputs produced internally:
#   - Spatial mask, traps, covariate rasters, ACs, detection counts
#   - GAM basis arrays and penalty matrices (Sx1, Sx2, Sy1, Sy2)
#
# Outputs:
#   - Simulated detection histories and augmented data
#   - Fitted NIMBLE models (SCR-GAM and SCR-Uniform)
#   - Posterior summaries and reconstructed intensity surfaces
#   - Per-replicate simulation results and performance summaries
#
# Notes:
#   - The SCR-GAM formulation uses separate additive smooths for the
#     spatial coordinates: s(x, k = 6) + s(y, k = 3).
#   - The spatial workflow follows the Cantabrian brown bear SCR model.
#   - All spatial operations maintain a strict 100 x 100 grid alignment.
#   - Custom detection and Poisson-vector distributions are registered
#     for use in NIMBLE.
# =============================================================================
rm(list = ls())

suppressPackageStartupMessages({
  library(secr); library(nimble); library(makeJAGSmask)
  library(scrbook); library(terra); library(raster)
  library(mgcv); library(coda)
})

# -----------------------------------------------------------------------------
# Settings
# -----------------------------------------------------------------------------

n_reps <- 100L; master_seed <- 12345L
beta_true <- 0.575; N_true <- 120L
K <- 10L; p0_true <- 0.05; sigma_true <- 50
M <- 300L; n_chains <- 3L
n_keep <- 4000L; burnin_gam <- 1000L; burnin_unif <- 1000L
pixelWidth <- 10; intensity_block <- 500L
keep_chains <- FALSE
save_dir    = "C:/Users/Jose_/OneDrive/Simulations/SimResults3"
file_prefix <- "SimTwoCores_LOW"

if (!dir.exists(save_dir)) dir.create(save_dir, recursive = TRUE)

set.seed(master_seed)
rep_seeds <- sample.int(1e8, n_reps, replace = FALSE)
stopifnot(length(unique(rep_seeds)) == n_reps)

# -----------------------------------------------------------------------------
# Traps, raster template, and external true density surface
# -----------------------------------------------------------------------------

traps <- secr::make.grid(nx = 10, ny = 10, spacing = 100, origin = c(50, 50))

patchDF <- data.frame(
  x = c(0, 1000, 1000, 0, 0),
  y = c(0, 0, 1000, 1000, 0)
)

secrmask <- secr::make.mask(traps, spacing = pixelWidth, type = "polygon", poly = patchDF)

rtemp <- raster::raster(xmn = 0, xmx = 1000, ymn = 0, ymx = 1000, res = pixelWidth)
xy <- raster::xyFromCell(rtemp, seq_len(raster::ncell(rtemp)))

gaussian_kernel <- function(xy, center, sigma) {
  delta <- xy - matrix(center, nrow(xy), 2L, byrow = TRUE)
  exp(-0.5 * rowSums(delta^2) / sigma^2)
}

dens_raw <- 0.5 * gaussian_kernel(xy, c(250, 500), 110) +
            0.5 * gaussian_kernel(xy, c(750, 500), 110)

dens_z <- as.numeric(scale(dens_raw))
dens_z[!is.finite(dens_z)] <- 0

r_dens <- raster::setValues(raster::raster(rtemp), dens_z)
names(r_dens) <- "densS"

# -----------------------------------------------------------------------------
# jagam basis: s(x, k = 6) + s(y, k = 3)
# -----------------------------------------------------------------------------

# Coordinates in raster-cell units, preserving raster-cell order
r_x <- raster::setValues(raster::raster(rtemp), xy[, 1] / pixelWidth)
r_y <- raster::setValues(raster::raster(rtemp), xy[, 2] / pixelWidth)

plane_coord <- data.frame(
  x = raster::getValues(r_x),
  y = raster::getValues(r_y)
)

nsite <- nrow(plane_coord)

stopifnot(
  nsite == raster::ncell(rtemp),
  nsite == 10000L,
  all(is.finite(plane_coord$x)),
  all(is.finite(plane_coord$y))
)

jags_file <- tempfile(pattern = "tmp_jagam_sep_6_3_", fileext = ".jags")

tmp_jags <- mgcv::jagam(
  response ~ s(x, k = 6) + s(y, k = 3),
  data = data.frame(response = rep(1, nsite), x = plane_coord$x, y = plane_coord$y),
  family = "poisson",
  file = jags_file
)

X_jg <- as.matrix(tmp_jags$jags.data$X)
zero <- as.numeric(tmp_jags$jags.data$zero)

Sx1 <- as.matrix(tmp_jags$pregam$smooth[[1]]$S[[1]])
Sx2 <- as.matrix(tmp_jags$pregam$smooth[[1]]$S[[2]])
Sy1 <- as.matrix(tmp_jags$pregam$smooth[[2]]$S[[1]])
Sy2 <- as.matrix(tmp_jags$pregam$smooth[[2]]$S[[2]])

storage.mode(X_jg) <- "double"
storage.mode(zero) <- "double"
storage.mode(Sx1) <- "double"
storage.mode(Sx2) <- "double"
storage.mode(Sy1) <- "double"
storage.mode(Sy2) <- "double"

nBx <- 5L
nBy <- 2L
p_smooth <- nBx + nBy
ncoef <- ncol(X_jg)
n_lambda <- length(tmp_jags$jags.ini$lambda)

zeroX <- as.numeric(zero[2:6])
zeroY <- as.numeric(zero[7:8])

storage.mode(zeroX) <- "double"
storage.mode(zeroY) <- "double"

stopifnot(
  ncoef == 8L,
  p_smooth == 7L,
  n_lambda == 4L,
  all(dim(X_jg) == c(nsite, 8L)),
  all(dim(Sx1) == c(5L, 5L)),
  all(dim(Sx2) == c(5L, 5L)),
  all(dim(Sy1) == c(2L, 2L)),
  all(dim(Sy2) == c(2L, 2L)),
  length(zero) == 8L,
  length(zeroX) == 5L,
  length(zeroY) == 2L,
  length(tmp_jags$jags.ini$b) == 8L,
  length(tmp_jags$jags.ini$lambda) == 4L,
  all(is.finite(X_jg)),
  all(is.finite(Sx1)),
  all(is.finite(Sx2)),
  all(is.finite(Sy1)),
  all(is.finite(Sy2)),
  all(is.finite(zeroX)),
  all(is.finite(zeroY))
)

# -----------------------------------------------------------------------------
# Convert GAM bases using the brown bear model workflow
# -----------------------------------------------------------------------------

D_list <- lapply(seq_len(p_smooth), function(k) {
  D <- raster::setValues(raster::raster(rtemp), X_jg[, k + 1L])
  names(D) <- paste0("D", k)
  D
})

JJ <- raster::stack(c(list(r_dens), D_list))
names(JJ) <- c("densS", paste0("D", seq_len(p_smooth)))

stopifnot(
  raster::nlayers(JJ) == p_smooth + 1L,
  all(vapply(seq_len(raster::nlayers(JJ)), function(k) {
    raster::compareRaster(JJ[[1]], JJ[[k]], extent = TRUE, rowcol = TRUE, crs = TRUE, res = TRUE, orig = TRUE, rotation = TRUE, stopiffalse = FALSE)
  }, logical(1)))
)

mymask <- convertRaster(JJ, as.data.frame(traps))

habMat <- as.matrix(mymask$habMat)
trapMat <- as.matrix(mymask$trapMat)
upperLimit <- as.numeric(mymask$upperLimit)
covMat <- as.matrix(mymask$densS)

storage.mode(habMat) <- "double"
storage.mode(trapMat) <- "double"
storage.mode(covMat) <- "double"

nTraps <- nrow(trapMat)
XG <- array(NA_real_, dim = c(nrow(habMat), ncol(habMat), p_smooth))

for (k in seq_len(p_smooth)) {
  XG[, , k] <- as.matrix(mymask[[paste0("D", k)]]) * habMat
}

storage.mode(XG) <- "double"

stopifnot(
  all(dim(habMat) == c(100L, 100L)),
  all(dim(XG) == c(100L, 100L, 7L)),
  all(habMat %in% c(0, 1)),
  all(is.finite(habMat)),
  all(is.finite(trapMat)),
  all(is.finite(covMat)),
  all(is.finite(XG)),
  all(upperLimit == c(101, 101))
)

cat(sprintf("jagam: %d total coefficients | %d x bases | %d y bases | %d penalties\n", ncoef, nBx, nBy, n_lambda))
cat("Spatial conversion completed: densS, habMat, trapMat and XG share makeJAGSmask orientation.\n")

# -----------------------------------------------------------------------------
# True normalized intensity
# -----------------------------------------------------------------------------

lamMat <- exp(beta_true * covMat) * habMat
lamMat[!is.finite(lamMat)] <- 0
I_true <- lamMat / sum(lamMat)

stopifnot(
  all(is.finite(I_true)),
  all(I_true >= 0),
  abs(sum(I_true) - 1) < 1e-10
)

# -----------------------------------------------------------------------------
# Custom NIMBLE functions
# -----------------------------------------------------------------------------

GetDetectionRate <- nimbleFunction(
  run = function(s = double(1), p0 = double(0), sigma = double(0), X = double(2), J = integer(0), z = double(0), KT = double(1)) {
    returnType(double(1))
    if (z == 0) return(rep(0, J))
    d2 <- (s[1] - X[1:J, 1])^2 + (s[2] - X[1:J, 2])^2
    return(p0 * exp(-d2 / (2 * sigma^2)) * KT)
  }
)

dPoissonVector <- nimbleFunction(
  run = function(x = double(1), lambda = double(1), log = integer(0, default = 0)) {
    returnType(double())
    ans <- 0.0
    for (j in 1:length(x)) ans <- ans + dpois(x[j], lambda[j], log = TRUE)
    if (log) return(ans)
    return(exp(ans))
  }
)

rPoissonVector <- nimbleFunction(
  run = function(n = integer(), lambda = double(1)) {
    returnType(double(1))
    ans <- numeric(length(lambda))
    for (j in 1:length(lambda)) ans[j] <- rpois(1, lambda[j])
    return(ans)
  }
)

registerDistributions(list(
  dPoissonVector = list(
    BUGSdist = "dPoissonVector(lambda)",
    Rdist = "dPoissonVector(lambda)",
    discrete = TRUE,
    range = c(0, Inf),
    types = c("value = double(1)", "lambda = double(1)")
  )
))

# -----------------------------------------------------------------------------
# Utility functions
# -----------------------------------------------------------------------------

clip01 <- function(x, lo = 0, hi = 1) pmin(hi, pmax(lo, x))

make_seed <- function(seed, offset, chain = 0L) {
  as.integer((seed + offset + chain) %% 1e8 + 1L)
}

is_hab_cell <- function(i, j, habMat) {
  if (i < 1L || j < 1L || i > nrow(habMat) || j > ncol(habMat)) return(FALSE)
  habMat[i, j] == 1
}

nearest_hab_cell <- function(xy, habMat) {
  i <- min(max(1L, floor(xy[1])), nrow(habMat))
  j <- min(max(1L, floor(xy[2])), ncol(habMat))

  if (is_hab_cell(i, j, habMat)) return(c(i, j))

  for (r in seq_len(max(dim(habMat)))) {
    ii <- (i-r):(i+r)
    jj <- (j-r):(j+r)
    ii <- ii[ii >= 1L & ii <= nrow(habMat)]
    jj <- jj[jj >= 1L & jj <= ncol(habMat)]
    grid <- expand.grid(ii, jj)
    hit <- which(habMat[cbind(grid[, 1], grid[, 2])] == 1)
    if (length(hit)) return(as.numeric(grid[hit[1], ]))
  }

  c(i, j)
}

weighted_centroids <- function(yObs, trapMat, habMat = NULL) {
  S <- matrix(NA_real_, nrow(yObs), 2L)

  for (i in seq_len(nrow(yObs))) {
    w <- yObs[i, ]

    xy <- if (sum(w) > 0) {
      c(sum(trapMat[, 1] * w), sum(trapMat[, 2] * w)) / sum(w)
    } else {
      colMeans(trapMat)
    }

    S[i, ] <- if (is.null(habMat)) {
      xy + runif(2, 0, 0.2)
    } else {
      nearest_hab_cell(xy, habMat) + runif(2, 0, 0.9)
    }
  }

  S
}

estimate_sigma_p0 <- function(yObs, trapMat, nOcc) {
  S <- weighted_centroids(yObs, trapMat)

  distances <- unlist(lapply(seq_len(nrow(yObs)), function(i) {
    hit <- which(yObs[i, ] > 0)
    if (!length(hit)) return(NULL)
    sqrt((S[i, 1] - trapMat[hit, 1])^2 + (S[i, 2] - trapMat[hit, 2])^2)
  }))

  sigma <- if (length(distances)) median(distances) * 0.6 else 5
  p0 <- median(apply(yObs, 1, max, na.rm = TRUE) / mean(nOcc))

  list(
    sigma = pmin(25, pmax(1, sigma)),
    p0 = pmin(0.5, pmax(1e-3, p0))
  )
}

sample_S_aug <- function(n, habMat) {
  imax <- nrow(habMat)
  pick <- sample(which(habMat == 1), n, replace = TRUE)

  ij <- cbind(
    ((pick - 1L) %% imax) + 1L,
    ((pick - 1L) %/% imax) + 1L
  )

  ij + cbind(runif(n, 0, 0.95), runif(n, 0, 0.95))
}

validate_inits <- function(inits, habMat, upperLimit) {
  S <- inits$S
  S[, 1] <- pmin(upperLimit[1], pmax(1, S[, 1]))
  S[, 2] <- pmin(upperLimit[2], pmax(1, S[, 2]))

  for (i in seq_len(nrow(S))) {
    ij <- floor(S[i, ])

    if (!is_hab_cell(ij[1], ij[2], habMat)) {
      S[i, ] <- nearest_hab_cell(S[i, ], habMat) + runif(2, 0, 0.9)
    }
  }

  inits$S <- S
  inits$sigma <- pmin(200, pmax(1e-3, inits$sigma))
  inits$p0 <- pmin(2, pmax(1e-4, inits$p0))
  inits$psi <- clip01(inits$psi, 0.01, 0.99)
  inits$z <- as.numeric(replace(inits$z, is.na(inits$z), 0) > 0.5)

  if (!is.null(inits$beta)) {
    stopifnot(length(inits$beta) == p_smooth, all(is.finite(inits$beta)))
  }

  if (!is.null(inits$lambda)) {
    stopifnot(length(inits$lambda) == n_lambda, all(is.finite(inits$lambda)), all(inits$lambda > 0))
  }

  inits
}

summarize_post <- function(x, truth) {
  q <- unname(quantile(x, c(0.025, 0.975)))

  c(
    mean = mean(x),
    lower = q[1],
    upper = q[2],
    covered = as.numeric(q[1] <= truth && q[2] >= truth)
  )
}

posterior_mean_intensity <- function(samples, XG, habMat, block_size = 500L) {
  beta_names <- paste0("beta[", seq_len(dim(XG)[3]), "]")
  stopifnot(all(beta_names %in% colnames(samples)))

  beta_draws <- samples[, beta_names, drop = FALSE]
  XG_mat <- matrix(XG, ncol = dim(XG)[3])
  hab_vec <- as.vector(habMat)
  intensity_sum <- numeric(length(hab_vec))
  n_draws <- nrow(beta_draws)

  for (first in seq.int(1L, n_draws, by = block_size)) {
    last <- min(first + block_size - 1L, n_draws)
    eta <- XG_mat %*% t(beta_draws[first:last, , drop = FALSE])
    eta <- sweep(eta, 2, apply(eta, 2, max), "-")
    intensity <- exp(eta) * hab_vec
    intensity <- sweep(intensity, 2, colSums(intensity), "/")
    intensity_sum <- intensity_sum + rowSums(intensity)
  }

  matrix(intensity_sum / n_draws, nrow = nrow(habMat), ncol = ncol(habMat))
}

# -----------------------------------------------------------------------------
# Models
# -----------------------------------------------------------------------------

code_gam <- nimbleCode({
  sigma ~ dunif(0, 200)
  p0 ~ dunif(0, 2)
  psi ~ dbeta(1, 1)

  Kx[1:nBx, 1:nBx] <- Sx1[1:nBx, 1:nBx] * lambda[1] + Sx2[1:nBx, 1:nBx] * lambda[2]
  Ky[1:nBy, 1:nBy] <- Sy1[1:nBy, 1:nBy] * lambda[3] + Sy2[1:nBy, 1:nBy] * lambda[4]

  beta[1:nBx] ~ dmnorm(zeroX[1:nBx], Kx[1:nBx, 1:nBx])
  beta[(nBx + 1):(nBx + nBy)] ~ dmnorm(zeroY[1:nBy], Ky[1:nBy, 1:nBy])

  for (q in 1:4) {
    lambda[q] ~ dgamma(0.05, 0.005)
  }

  for (i in 1:imax) {
    for (j in 1:jmax) {
      log(lam[i, j]) <- inprod(beta[1:pSmooth], XG[i, j, 1:pSmooth])
    }
  }

  lamS[1:imax, 1:jmax] <- lam[1:imax, 1:jmax] * habMat[1:imax, 1:jmax]
  probs[1:imax, 1:jmax] <- lamS[1:imax, 1:jmax] / sum(lamS[1:imax, 1:jmax])

  for (i in 1:M) {
    z[i] ~ dbern(psi)
    S[i, 1] ~ dunif(1, upperLimit[1])
    S[i, 2] ~ dunif(1, upperLimit[2])

    negLogDen[i] <- -log(probs[trunc(S[i, 1]), trunc(S[i, 2])])
    zeros[i] ~ dpois(negLogDen[i])

    p[i, 1:nTraps] <- GetDetectionRate(
      s = S[i, 1:2],
      X = trapMat[1:nTraps, 1:2],
      J = nTraps,
      sigma = sigma,
      KT = nOcc[1:nTraps],
      p0 = p0,
      z = z[i]
    )

    y[i, 1:nTraps] ~ dPoissonVector(p[i, 1:nTraps])
  }

  N <- sum(z[1:M])
  sigmaR <- sigma * pixelWidth
})

code_unif <- nimbleCode({
  sigma ~ dunif(0, 200)
  p0 ~ dunif(0, 2)
  psi ~ dbeta(1, 1)

  probs[1:imax, 1:jmax] <- habMat[1:imax, 1:jmax] / sum(habMat[1:imax, 1:jmax])

  for (i in 1:M) {
    z[i] ~ dbern(psi)
    S[i, 1] ~ dunif(1, upperLimit[1])
    S[i, 2] ~ dunif(1, upperLimit[2])

    negLogDen[i] <- -log(probs[trunc(S[i, 1]), trunc(S[i, 2])])
    zeros[i] ~ dpois(negLogDen[i])

    p[i, 1:nTraps] <- GetDetectionRate(
      s = S[i, 1:2],
      X = trapMat[1:nTraps, 1:2],
      J = nTraps,
      sigma = sigma,
      KT = nOcc[1:nTraps],
      p0 = p0,
      z = z[i]
    )

    y[i, 1:nTraps] ~ dPoissonVector(p[i, 1:nTraps])
  }

  N <- sum(z[1:M])
  sigmaR <- sigma * pixelWidth
})

# -----------------------------------------------------------------------------
# Run one independent replicate
# -----------------------------------------------------------------------------

# Plot true density surface, traps and simulated activity centers
# -----------------------------------------------------------------------------

plot_density_surface <- function(
  densS,
  habMat,
  trapMat,
  S_true = NULL,
  main = "Two-core Gaussian density surface"
) {
  stopifnot(all(dim(densS) == dim(habMat)))

  zplot <- densS
  zplot[habMat == 0] <- NA

  nx <- nrow(zplot)
  ny <- ncol(zplot)

  image(
    x = seq_len(nx),
    y = seq_len(ny),
    z = zplot,
    col = heat.colors(60, rev = TRUE),
    xlab = "x (pixels)",
    ylab = "y (pixels)",
    xlim = c(-10, 110),
    ylim = c(-10, 110),
    asp = 1,
    main = main
  )

  points(
    trapMat[, 1],
    trapMat[, 2],
    pch = 3,
    col = "black"
  )

  if (!is.null(S_true)) {
    points(
      S_true[, 1],
      S_true[, 2],
      pch = 16,
      col = adjustcolor("blue", 0.7),
      cex = 1
    )

    legend(
      "topright",
      bg = "white",
      legend = c("Traps", "Simulated ACs"),
      pch = c(3, 16),
      col = c("black", "blue")
    )
  }

  box()
}

run_rep <- function(rep_index, rep_seed) {
  cat(sprintf("Running rep %d/%d - seed %d ...\n", rep_index, n_reps, rep_seed))

  set.seed(rep_seed)

  cell_ids <- sample.int(length(I_true), N_true, replace = TRUE, prob = as.vector(I_true))
  ij <- arrayInd(cell_ids, dim(habMat))

  S_true <- cbind(
    ij[, 1] + runif(N_true),
    ij[, 2] + runif(N_true)
  )
  
  plot_density_surface(
    densS = covMat,
    habMat = habMat,
    trapMat = trapMat,
    S_true = S_true,
    main = sprintf(
      "Two-core density surface - replicate %d",
      rep_index
    )
  )
  
  sigmaPX <- sigma_true / pixelWidth
  Y_all <- matrix(0L, N_true, nTraps)

  for (i in seq_len(N_true)) {
    d2 <- (S_true[i, 1] - trapMat[, 1])^2 + (S_true[i, 2] - trapMat[, 2])^2
    rate <- K * p0_true * exp(-d2 / (2 * sigmaPX^2))
    Y_all[i, ] <- rpois(nTraps, rate)
  }

  yObs <- Y_all[rowSums(Y_all) > 0, , drop = FALSE]
  n_captured <- nrow(yObs)

  if (!n_captured || n_captured >= M) stop("Invalid captured count in replicate ", rep_index)

  y <- rbind(yObs, matrix(0, M - n_captured, nTraps))
  storage.mode(y) <- "double"

  make_inits <- function(chain, gam = TRUE) {
    set.seed(make_seed(rep_seed, if (gam) 1000L else 2000L, chain))

    n_aug <- M - n_captured
    S_cap <- weighted_centroids(yObs, trapMat, habMat)
    S_aug <- sample_S_aug(n_aug, habMat)
    det <- estimate_sigma_p0(yObs, trapMat, rep(K, nTraps))

    ans <- list(
      z = c(rep(1, n_captured), rep(0, n_aug)),
      S = rbind(S_cap, S_aug),
      sigma = det$sigma + runif(1, -0.3, 0.3),
      p0 = det$p0 * runif(1, 0.9, 1.1),
      psi = clip01(1.25 * n_captured / M, 0.05, 0.95)
    )

    if (gam) {
      ans$beta <- as.numeric(tmp_jags$jags.ini$b[2:8])
      ans$lambda <- as.numeric(tmp_jags$jags.ini$lambda[1:4])

      stopifnot(
        length(ans$beta) == 7L,
        length(ans$beta) == p_smooth,
        length(ans$lambda) == 4L,
        length(ans$lambda) == n_lambda,
        all(is.finite(ans$beta)),
        all(is.finite(ans$lambda)),
        all(ans$lambda > 0)
      )
    }

    validate_inits(ans, habMat, upperLimit)
  }

  inits_gam <- lapply(seq_len(n_chains), make_inits, gam = TRUE)
  inits_unif <- lapply(seq_len(n_chains), make_inits, gam = FALSE)

  stopifnot(
    all(vapply(inits_gam, function(x) length(x$beta) == 7L, logical(1))),
    all(vapply(inits_gam, function(x) length(x$lambda) == 4L, logical(1)))
  )

  constants_common <- list(
    M = M,
    nTraps = nTraps,
    nOcc = rep(K, nTraps),
    pixelWidth = pixelWidth,
    upperLimit = upperLimit,
    imax = nrow(habMat),
    jmax = ncol(habMat)
  )

  constants_gam <- c(
    constants_common,
    list(nBx = 5L, nBy = 2L, pSmooth = 7L)
  )

  data_gam <- list(
    XG = XG,
    Sx1 = Sx1,
    Sx2 = Sx2,
    Sy1 = Sy1,
    Sy2 = Sy2,
    zeroX = zeroX,
    zeroY = zeroY,
    habMat = habMat,
    trapMat = trapMat,
    y = y,
    zeros = numeric(M)
  )

  data_unif <- list(
    habMat = habMat,
    trapMat = trapMat,
    y = y,
    zeros = numeric(M)
  )

  stopifnot(
    constants_gam$nBx == 5L,
    constants_gam$nBy == 2L,
    constants_gam$pSmooth == 7L,
    all(dim(data_gam$XG) == c(100L, 100L, 7L)),
    all(dim(data_gam$Sx1) == c(5L, 5L)),
    all(dim(data_gam$Sx2) == c(5L, 5L)),
    all(dim(data_gam$Sy1) == c(2L, 2L)),
    all(dim(data_gam$Sy2) == c(2L, 2L)),
    length(data_gam$zeroX) == 5L,
    length(data_gam$zeroY) == 2L,
    all(vapply(data_gam, is.numeric, logical(1))),
    all(vapply(data_unif, is.numeric, logical(1)))
  )

  params_gam <- c("N", "p0", "psi", "sigmaR", "beta", "lambda")
  params_unif <- c("N", "p0", "psi", "sigmaR")

  # Fit SCR-GAM
  R_gam <- nimbleModel(
    code_gam,
    constants = constants_gam,
    data = data_gam,
    inits = inits_gam[[1]],
    check = FALSE
  )

  R_gam$initializeInfo()
  stopifnot(is.finite(R_gam$calculate()))

  C_gam <- compileNimble(R_gam)
  conf_gam <- configureMCMC(R_gam, monitors = params_gam)

  conf_gam$removeSampler("beta[1:5]")
  conf_gam$addSampler(target = "beta[1:5]", type = "RW_block", silent = TRUE)

  conf_gam$removeSampler("beta[6:7]")
  conf_gam$addSampler(target = "beta[6:7]", type = "RW_block", silent = TRUE)

  M_gam <- buildMCMC(conf_gam)
  CM_gam <- compileNimble(M_gam, project = R_gam)

  gam_seeds <- vapply(seq_len(n_chains), function(ch) {
    make_seed(rep_seed, 10000L, ch)
  }, integer(1))

  out_gam <- runMCMC(
    CM_gam,
    niter = burnin_gam + n_keep,
    nburnin = burnin_gam,
    nchains = n_chains,
    inits = inits_gam,
    setSeed = gam_seeds,
    progressBar = TRUE,
    samplesAsCodaMCMC = TRUE
  )

  # Fit SCR-Uniform
  R_unif <- nimbleModel(
    code_unif,
    constants = constants_common,
    data = data_unif,
    inits = inits_unif[[1]],
    check = FALSE
  )

  R_unif$initializeInfo()
  stopifnot(is.finite(R_unif$calculate()))

  C_unif <- compileNimble(R_unif)
  conf_unif <- configureMCMC(R_unif, monitors = params_unif)
  M_unif <- buildMCMC(conf_unif)
  CM_unif <- compileNimble(M_unif, project = R_unif)

  unif_seeds <- vapply(seq_len(n_chains), function(ch) {
    make_seed(rep_seed, 20000L, ch)
  }, integer(1))

  out_unif <- runMCMC(
    CM_unif,
    niter = burnin_unif + n_keep,
    nburnin = burnin_unif,
    nchains = n_chains,
    inits = inits_unif,
    setSeed = unif_seeds,
    progressBar = TRUE,
    samplesAsCodaMCMC = TRUE
  )

  gam <- as.matrix(out_gam)
  unif <- as.matrix(out_unif)

  stopifnot(
    all(paste0("beta[", 1:7, "]") %in% colnames(gam)),
    all(paste0("lambda[", 1:4, "]") %in% colnames(gam))
  )

  I_gam <- posterior_mean_intensity(gam, XG, habMat, block_size = intensity_block)
  I_unif <- habMat / sum(habMat)

  N_gam <- summarize_post(gam[, "N"], N_true)
  N_unif <- summarize_post(unif[, "N"], N_true)
  sigma_gam <- summarize_post(gam[, "sigmaR"], sigma_true)
  sigma_unif <- summarize_post(unif[, "sigmaR"], sigma_true)

  result <- list(
    seed = rep_seed,
    rep_index = rep_index,
    n_captured = n_captured,
    total_detections = sum(yObs),

    metrics = c(
      RMSE_GAM = sqrt(mean((I_true - I_gam)^2)),
      RMSE_UNIF = sqrt(mean((I_true - I_unif)^2)),
      Spearman_GAM = cor(c(I_true), c(I_gam), method = "spearman"),

      N_GAM_mean = N_gam[["mean"]],
      N_UNIF_mean = N_unif[["mean"]],

      N_GAM_lower = N_gam[["lower"]],
      N_GAM_upper = N_gam[["upper"]],
      N_GAM_covered = N_gam[["covered"]],

      N_UNIF_lower = N_unif[["lower"]],
      N_UNIF_upper = N_unif[["upper"]],
      N_UNIF_covered = N_unif[["covered"]],

      sigma_GAM_mean = sigma_gam[["mean"]],
      sigma_UNIF_mean = sigma_unif[["mean"]],

      sigma_GAM_lower = sigma_gam[["lower"]],
      sigma_GAM_upper = sigma_gam[["upper"]],
      sigma_GAM_covered = sigma_gam[["covered"]],

      sigma_UNIF_lower = sigma_unif[["lower"]],
      sigma_UNIF_upper = sigma_unif[["upper"]],
      sigma_UNIF_covered = sigma_unif[["covered"]]
    )
  )

  if (keep_chains) {
    result$outNim <- out_gam
    result$outNim_unif <- out_unif
    result$I_gam <- I_gam
  }

  rm(
    R_gam, C_gam, conf_gam, M_gam, CM_gam,
    R_unif, C_unif, conf_unif, M_unif, CM_unif,
    gam, unif
  )

  gc()
  result
}

# -----------------------------------------------------------------------------
# Run all replicates and save each one immediately
# -----------------------------------------------------------------------------

results <- vector("list", n_reps)

for (r in seq_len(n_reps)) {
  results[[r]] <- run_rep(r, rep_seeds[r])
  rep_payload <- results[[r]]

  save(
    rep_payload,
    file = file.path(save_dir, sprintf("%s_rep%03d_seed%09d.RData", file_prefix, r, rep_seeds[r])),
    compress = TRUE
  )
}

# -----------------------------------------------------------------------------
# Result tables
# -----------------------------------------------------------------------------

replicate_summary <- do.call(
  rbind,
  lapply(results, function(x) {
    data.frame(
      replicate = x$rep_index,
      seed = x$seed,
      n_captured = x$n_captured,
      total_detections = x$total_detections,
      as.list(x$metrics),
      check.names = FALSE
    )
  })
)

perf <- function(est, covered, truth) {
  e <- est - truth

  c(
    coverage_pct = 100 * mean(as.logical(covered)),
    mean_estimate = mean(est),
    relative_rmse_pct = 100 * sqrt(mean(e^2)) / truth,
    relative_bias_pct = 100 * mean(e) / truth
  )
}

performance_summary <- rbind(
  `N | SCR-GAM` = with(replicate_summary, perf(N_GAM_mean, N_GAM_covered, N_true)),
  `N | SCR-Uniform` = with(replicate_summary, perf(N_UNIF_mean, N_UNIF_covered, N_true)),
  `sigma | SCR-GAM` = with(replicate_summary, perf(sigma_GAM_mean, sigma_GAM_covered, sigma_true)),
  `sigma | SCR-Uniform` = with(replicate_summary, perf(sigma_UNIF_mean, sigma_UNIF_covered, sigma_true))
)

comparison_summary <- with(
  replicate_summary,
  c(
    GAM_above_Uniform = sum(N_GAM_mean > N_UNIF_mean),
    GAM_above_truth = sum(N_GAM_mean > N_true),
    Uniform_above_truth = sum(N_UNIF_mean > N_true),
    GAM_lower_absolute_error = sum(abs(N_GAM_mean - N_true) < abs(N_UNIF_mean - N_true))
  )
)

print(round(performance_summary, 3))
print(comparison_summary)

print(
  head(
    replicate_summary[, c(
      "replicate",
      "seed",
      "n_captured",
      "total_detections",
      "N_GAM_mean",
      "N_UNIF_mean"
    )],
    10
  )
)
