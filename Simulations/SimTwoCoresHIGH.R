# =============================================================================
# Simulation Pipeline for SCR-GAM and SCR-Uniform Models
# Patchy-Habitat Mask Construction, Two-Core Density Surface,
# Posterior Reconstruction, and NIMBLE Model Execution
# High scenario: beta_true = 2.30 | spatial smooths: s(x, k = 10) + s(y, k = 5)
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
#   - GAM basis arrays and penalty matrices (S1, S2, zeroS)
#
# Outputs:
#   - Simulated detection histories and augmented data
#   - Fitted NIMBLE models (SCR-GAM and SCR-Uniform)
#   - Posterior summaries and reconstructed intensity surfaces
#   - Per-replicate simulation results and performance summaries
#
# Notes:
#   - The SCR-GAM formulation uses separate additive smooths for the
#     spatial coordinates: s(x, k = 10) + s(y, k = 5).
#   - The GAM formulation is adapted directly from the Cantabrian bear model.
#   - All spatial operations maintain a strict 100 x 100 grid alignment.
#   - Custom detection and Poisson-vector distributions are registered
#     for use in NIMBLE.
# =============================================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(secr); library(nimble); library(makeJAGSmask)
  library(scrbook); library(raster); library(terra)
  library(mgcv); library(coda)
})

nimble:::setNimbleOption("allowDynamicIndexing", TRUE)

# -----------------------------------------------------------------------------
# Settings
# -----------------------------------------------------------------------------

n_reps <- 100L
master_seed <- 12345L

beta_true <- 2.30
N_true <- 120L
K <- 10L
p0_true <- 0.05
sigma_true <- 50

M <- 300L
n_chains <- 3L
burnin <- 1000L
n_keep <- 4000L
pixelWidth <- 10
intensity_block <- 500L

save_dir <- "C:/Simulations/SimResults3"
file_prefix <- "SimTwoCores_beta230_sep105"

if (!dir.exists(save_dir))
  dir.create(save_dir, recursive = TRUE)

set.seed(master_seed)
rep_seeds <- sample.int(1e8, n_reps, replace = FALSE)
stopifnot(length(unique(rep_seeds)) == n_reps)

# -----------------------------------------------------------------------------
# Traps and raster template
# -----------------------------------------------------------------------------

traps <- secr::make.grid(
  nx = 10, ny = 10, spacing = 100,
  origin = c(50, 50)
)

rtemp <- raster::raster(
  ncol = 100, nrow = 100,
  xmn = 0, xmx = 1000,
  ymn = 0, ymx = 1000
)

xy <- raster::xyFromCell(
  rtemp,
  seq_len(raster::ncell(rtemp))
)

stopifnot(
  raster::nrow(rtemp) == 100L,
  raster::ncol(rtemp) == 100L,
  nrow(xy) == 10000L
)

# -----------------------------------------------------------------------------
# External true two-core surface
# -----------------------------------------------------------------------------

gaussian_kernel <- function(xy, center, sigma) {
  d <- xy - matrix(center, nrow(xy), 2L, byrow = TRUE)
  exp(-0.5 * rowSums(d^2) / sigma^2)
}

dens_raw <-
  0.5 * gaussian_kernel(xy, c(250, 500), 110) +
  0.5 * gaussian_kernel(xy, c(750, 500), 110)

dens_z <- as.numeric(scale(dens_raw))
dens_z[!is.finite(dens_z)] <- 0

dens <- raster::setValues(
  raster::raster(rtemp),
  dens_z
)

names(dens) <- "densS"

# -----------------------------------------------------------------------------
# Explicit X and Y rasters, as in the bear model
# -----------------------------------------------------------------------------

rx <- raster::raster(rtemp)

raster::values(rx) <- matrix(
  rep(seq_len(raster::ncol(rx)), raster::nrow(rx)),
  ncol = raster::ncol(rx),
  nrow = raster::nrow(rx),
  byrow = TRUE
)

names(rx) <- "X"

ry <- raster::raster(rtemp)

raster::values(ry) <- matrix(
  rep(seq_len(raster::nrow(ry)), raster::ncol(ry)),
  ncol = raster::ncol(ry),
  nrow = raster::nrow(ry),
  byrow = FALSE
)

names(ry) <- "Y"

# -----------------------------------------------------------------------------
# First conversion: true density, X and Y
# -----------------------------------------------------------------------------

JJ0 <- raster::stack(dens, rx, ry)
names(JJ0) <- c("densS", "X", "Y")

mymask0 <- convertRaster(
  JJ0,
  as.data.frame(traps)
)

trapMat <- as.matrix(mymask0$trapMat)
habMat <- as.matrix(mymask0$habMat)
covMat <- as.matrix(mymask0$densS)
upperLimit <- as.numeric(mymask0$upperLimit)

storage.mode(trapMat) <- "double"
storage.mode(habMat) <- "double"
storage.mode(covMat) <- "double"

nTraps <- nrow(trapMat)

stopifnot(
  all(dim(habMat) == c(100L, 100L)),
  all(dim(covMat) == dim(habMat)),
  all(habMat %in% c(0, 1)),
  all(is.finite(trapMat)),
  all(is.finite(covMat)),
  all(upperLimit == c(101, 101))
)

lamMat <- exp(beta_true * covMat) * habMat
I_true <- lamMat / sum(lamMat)
I_unif <- habMat / sum(habMat)

stopifnot(
  all(is.finite(I_true)),
  all(I_true >= 0),
  abs(sum(I_true) - 1) < 1e-10,
  abs(sqrt(mean((I_true - I_unif)^2)) - 5.070755e-4) < 1e-10
)

cat(
  "Concentrated scenario: beta_true = 2.30 | RMSE_UNIF = ",
  format(sqrt(mean((I_true - I_unif)^2)), scientific = TRUE),
  "\n",
  sep = ""
)

# -----------------------------------------------------------------------------
# plane_coord from converted X, as in the bear model
# -----------------------------------------------------------------------------

Xc <- terra::rast(mymask0$X)

plane_coord <- as.data.frame(
  Xc,
  xy = TRUE,
  na.rm = FALSE
)

nsite <- nrow(plane_coord)

stopifnot(
  nsite == 10000L,
  all(is.finite(plane_coord[, 1])),
  all(is.finite(plane_coord[, 2]))
)

# -----------------------------------------------------------------------------
# jagam: s(x, k = 10) + s(y, k = 5)
# -----------------------------------------------------------------------------

jags_file <- tempfile(
  pattern = "tmp_jagam_sep_10_5_",
  fileext = ".jags"
)

tmp_jags <- mgcv::jagam(
  response ~ s(x, k = 10) + s(y, k = 5),
  data = data.frame(
    response = rep(1, nsite),
    x = plane_coord[, 1],
    y = plane_coord[, 2]
  ),
  family = "poisson",
  file = jags_file
)

X_jg <- as.matrix(tmp_jags$jags.data$X)
S1 <- as.matrix(tmp_jags$jags.data$S1)
S2 <- as.matrix(tmp_jags$jags.data$S2)
zeroS <- as.numeric(tmp_jags$jags.data$zero)

storage.mode(X_jg) <- "double"
storage.mode(S1) <- "double"
storage.mode(S2) <- "double"
storage.mode(zeroS) <- "double"

ncoef <- ncol(X_jg)
p_smooth <- ncoef - 1L

stopifnot(
  ncoef == 14L,
  p_smooth == 13L,
  all(dim(X_jg) == c(nsite, 14L)),
  all(dim(S1) == c(9L, 18L)),
  all(dim(S2) == c(4L, 8L)),
  length(zeroS) == 14L,
  length(tmp_jags$jags.ini$b) == 14L,
  length(tmp_jags$jags.ini$lambda) == 4L,
  all(is.finite(X_jg)),
  all(is.finite(S1)),
  all(is.finite(S2)),
  all(is.finite(zeroS))
)

cat(
  "jagam: 14 coefficients | 9 x bases | ",
  "4 y bases | 4 penalties\n",
  sep = ""
)

# -----------------------------------------------------------------------------
# Basis rasters, following the bear model
# -----------------------------------------------------------------------------

XX <- array(
  X_jg,
  dim = c(
    terra::ncol(Xc),
    terra::nrow(Xc),
    ncoef
  )
)

stopifnot(
  all(dim(XX) == c(100L, 100L, 14L))
)

template <- terra::rast(rtemp)
D_list <- vector("list", p_smooth)

for (i in 2:ncoef) {
  D <- terra::rast(t(XX[, , i]))
  terra::ext(D) <- terra::ext(template)

  D <- terra::resample(
    D,
    template,
    method = "bilinear"
  )

  D_list[[i - 1L]] <- raster::raster(D)
  names(D_list[[i - 1L]]) <- paste0("D", i - 1L)
}

JJ_basis <- raster::stack(D_list)
names(JJ_basis) <- paste0("D", seq_len(p_smooth))

stopifnot(
  raster::nlayers(JJ_basis) == 13L,
  raster::compareRaster(
    JJ_basis,
    rtemp,
    extent = TRUE,
    rowcol = TRUE,
    res = TRUE,
    orig = TRUE,
    rotation = TRUE,
    stopiffalse = FALSE
  )
)

# -----------------------------------------------------------------------------
# Second conversion: GAM bases
# -----------------------------------------------------------------------------

mymask <- convertRaster(
  JJ_basis,
  as.data.frame(traps)
)

stopifnot(
  max(abs(as.matrix(mymask$habMat) - habMat)) < 1e-12,
  max(abs(as.matrix(mymask$trapMat) - trapMat)) < 1e-12,
  max(abs(as.numeric(mymask$upperLimit) - upperLimit)) < 1e-12
)

XG <- array(
  NA_real_,
  dim = c(
    nrow(habMat),
    ncol(habMat),
    p_smooth
  )
)

for (i in seq_len(p_smooth)) {
  XG[, , i] <- as.matrix(
    mymask[[paste0("D", i)]]
  ) * habMat
}

storage.mode(XG) <- "double"

stopifnot(
  all(dim(XG) == c(100L, 100L, 13L)),
  all(is.finite(XG))
)

# Check smooth orientation
basis_axis_check <- data.frame(
  basis = paste0("D", seq_len(p_smooth)),
  row_variation = vapply(
    seq_len(p_smooth),
    function(k) mean(apply(XG[, , k], 2, sd)),
    numeric(1)
  ),
  col_variation = vapply(
    seq_len(p_smooth),
    function(k) mean(apply(XG[, , k], 1, sd)),
    numeric(1)
  )
)

basis_axis_check$dimension <- ifelse(
  basis_axis_check$row_variation >
    basis_axis_check$col_variation,
  "rows_x",
  "columns_y"
)

print(basis_axis_check)

stopifnot(
  all(basis_axis_check$dimension[1:9] == "rows_x"),
  all(basis_axis_check$dimension[10:13] == "columns_y")
)

# -----------------------------------------------------------------------------
# Custom NIMBLE functions
# -----------------------------------------------------------------------------

GetDetectionRate <- nimbleFunction(
  run = function(
    s = double(1), p0 = double(0), sigma = double(0),
    X = double(2), J = integer(0), z = double(0),
    KT = double(1)
  ) {
    returnType(double(1))
    if (z == 0) return(rep(0, J))

    d2 <- (s[1] - X[1:J, 1])^2 +
          (s[2] - X[1:J, 2])^2

    return(p0 * exp(-d2 / (2 * sigma^2)) * KT)
  }
)

dPoissonVector <- nimbleFunction(
  run = function(
    x = double(1), lambda = double(1),
    log = integer(0, default = 0)
  ) {
    returnType(double())
    ans <- 0.0

    for (j in 1:length(x))
      ans <- ans + dpois(x[j], lambda[j], log = TRUE)

    if (log) return(ans)
    return(exp(ans))
  }
)

rPoissonVector <- nimbleFunction(
  run = function(n = integer(), lambda = double(1)) {
    returnType(double(1))
    ans <- numeric(length(lambda))

    for (j in 1:length(lambda))
      ans[j] <- rpois(1, lambda[j])

    return(ans)
  }
)

registerDistributions(list(
  dPoissonVector = list(
    BUGSdist = "dPoissonVector(lambda)",
    Rdist = "dPoissonVector(lambda)",
    discrete = TRUE,
    range = c(0, Inf),
    types = c(
      "value = double(1)",
      "lambda = double(1)"
    )
  )
))

# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------

is_hab_cell <- function(i, j, habMat) {
  if (
    i < 1L || j < 1L ||
    i > nrow(habMat) || j > ncol(habMat)
  ) return(FALSE)

  habMat[i, j] == 1
}

nearest_hab_cell <- function(xy, habMat) {
  i <- min(max(1L, floor(xy[1])), nrow(habMat))
  j <- min(max(1L, floor(xy[2])), ncol(habMat))

  if (is_hab_cell(i, j, habMat))
    return(c(i, j))

  for (r in seq_len(max(dim(habMat)))) {
    ii <- (i-r):(i+r)
    jj <- (j-r):(j+r)

    ii <- ii[ii >= 1L & ii <= nrow(habMat)]
    jj <- jj[jj >= 1L & jj <= ncol(habMat)]

    grid <- expand.grid(ii, jj)
    hit <- which(
      habMat[cbind(grid[, 1], grid[, 2])] == 1
    )

    if (length(hit))
      return(as.numeric(grid[hit[1], ]))
  }

  c(i, j)
}

weighted_centroids <- function(yObs, trapMat, habMat) {
  S <- matrix(NA_real_, nrow(yObs), 2L)

  for (i in seq_len(nrow(yObs))) {
    w <- yObs[i, ]

    xy <- c(
      sum(trapMat[, 1] * w),
      sum(trapMat[, 2] * w)
    ) / sum(w)

    S[i, ] <- nearest_hab_cell(xy, habMat) +
      runif(2, 0, 0.9)
  }

  S
}

sample_S_aug <- function(n, habMat) {
  imax <- nrow(habMat)

  pick <- sample(
    which(habMat == 1),
    n,
    replace = TRUE
  )

  ij <- cbind(
    ((pick - 1L) %% imax) + 1L,
    ((pick - 1L) %/% imax) + 1L
  )

  ij + cbind(
    runif(n, 0, 0.95),
    runif(n, 0, 0.95)
  )
}

estimate_sigma_p0 <- function(yObs, trapMat, nOcc, habMat) {
  S <- weighted_centroids(yObs, trapMat, habMat)

  distances <- unlist(lapply(seq_len(nrow(yObs)), function(i) {
    hit <- which(yObs[i, ] > 0)

    sqrt(
      (S[i, 1] - trapMat[hit, 1])^2 +
      (S[i, 2] - trapMat[hit, 2])^2
    )
  }))

  list(
    sigma = pmin(25, pmax(1, median(distances) * 0.6)),
    p0 = pmin(
      0.5,
      pmax(
        1e-3,
        median(apply(yObs, 1, max) / mean(nOcc))
      )
    )
  )
}

posterior_intensity <- function(
  samples,
  XG,
  habMat,
  block = 500L
) {
  beta <- samples[
    ,
    paste0("beta[", 2:14, "]"),
    drop = FALSE
  ]

  X <- matrix(XG, ncol = 13L)
  h <- as.vector(habMat)
  out <- numeric(length(h))

  for (first in seq.int(1L, nrow(beta), by = block)) {
    last <- min(first + block - 1L, nrow(beta))

    eta <- X %*%
      t(beta[first:last, , drop = FALSE])

    eta <- sweep(
      eta,
      2,
      apply(eta, 2, max),
      "-"
    )

    intensity <- exp(eta) * h

    intensity <- sweep(
      intensity,
      2,
      colSums(intensity),
      "/"
    )

    out <- out + rowSums(intensity)
  }

  matrix(
    out / nrow(beta),
    nrow = nrow(habMat),
    ncol = ncol(habMat)
  )
}

# -----------------------------------------------------------------------------
# Models
# -----------------------------------------------------------------------------

code_gam <- nimbleCode({
  sigma ~ dunif(0, 200)
  p0 ~ dunif(0, 2)
  psi ~ dbeta(1, 1)

  beta[1] ~ dnorm(0, 0.75)
  K1[1:9, 1:9] <-S1[1:9, 1:9] * lambdaS[1] + S1[1:9, 10:18] * lambdaS[2]
  beta[2:10] ~ dmnorm(zeroS[2:10],K1[1:9, 1:9])
  K2[1:4, 1:4] <-S2[1:4, 1:4] * lambdaS[3] + S2[1:4, 5:8] * lambdaS[4]
  beta[11:14] ~ dmnorm(zeroS[11:14],K2[1:4, 1:4])

  for (i in 1:4){
    lambdaS[i] ~ dgamma(0.05, 0.005)
  }
  
  for (i in 1:imax) {
    for (j in 1:jmax) {
      log(lam[i, j]) <-inprod(beta[2:10], XG[i, j, 1:9]) + inprod(beta[11:14], XG[i, j, 10:13])
    }
  }

  lamZ[1:imax, 1:jmax] <-lam[1:imax, 1:jmax] *habMat[1:imax, 1:jmax]
  probs[1:imax, 1:jmax] <-lamZ[1:imax, 1:jmax] /sum(lamZ[1:imax, 1:jmax])

  for (i in 1:M) {
    z[i] ~ dbern(psi)
    S[i, 1] ~ dunif(1, upperLimit[1])
    S[i, 2] ~ dunif(1, upperLimit[2])
    negLogDen[i] <- -log(probs[trunc(S[i, 1]),trunc(S[i, 2])])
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

    y[i, 1:nTraps] ~
      dPoissonVector(p[i, 1:nTraps])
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
    negLogDen[i] <- -log(probs[trunc(S[i, 1]),trunc(S[i, 2])])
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
# Run one replicate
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
  cat(sprintf(
    "\nRunning rep %d/%d - seed %d\n",
    rep_index,
    n_reps,
    rep_seed
  ))

  set.seed(rep_seed)

  cell_ids <- sample.int(
    length(I_true),
    N_true,
    replace = TRUE,
    prob = as.vector(I_true)
  )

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
    d2 <- (S_true[i, 1] - trapMat[, 1])^2 +
          (S_true[i, 2] - trapMat[, 2])^2

    rate <- K * p0_true *
      exp(-d2 / (2 * sigmaPX^2))

    Y_all[i, ] <- rpois(nTraps, rate)
  }

  yObs <- Y_all[
    rowSums(Y_all) > 0,
    ,
    drop = FALSE
  ]

  n_captured <- nrow(yObs)
  total_detections <- sum(yObs)

  cat(sprintf(
    "N_true=%d | captured=%d | detections=%d\n",
    N_true,
    n_captured,
    total_detections
  ))

  if (n_captured == 0L || n_captured >= M)
    stop("Invalid captured count in replicate ", rep_index)

  Yaug <- array(0, dim = c(M, nTraps))
  Yaug[seq_len(n_captured), ] <- yObs
  storage.mode(Yaug) <- "double"

  set.seed(rep_seed + 1000L)

  Sst <- rbind(
    weighted_centroids(yObs, trapMat, habMat),
    sample_S_aug(M - n_captured, habMat)
  )

  zst <- c(
    rep(1, n_captured),
    rbinom(M - n_captured, 1, 0.7)
  )

  det <- estimate_sigma_p0(
    yObs,
    trapMat,
    rep(K, nTraps),
    habMat
  )

  data_gam <- list(
    y = Yaug,
    XG = XG,
    S1 = tmp_jags$jags.data$S1,
    S2 = tmp_jags$jags.data$S2,
    zeroS = tmp_jags$jags.data$zero,
    zeros = rep(0, M),
    habMat = habMat,
    trapMat = trapMat
  )

  data_unif <- list(
    y = Yaug,
    zeros = rep(0, M),
    habMat = habMat,
    trapMat = trapMat
  )

  constants <- list(
    M = M,
    nTraps = nTraps,
    nOcc = rep(K, nTraps),
    pixelWidth = pixelWidth,
    upperLimit = upperLimit,
    imax = upperLimit[1] - 1L,
    jmax = upperLimit[2] - 1L
  )

  inits_gam <- list(
    z = zst,
    S = Sst,
    beta = as.numeric(tmp_jags$jags.ini$b),
    lambdaS = as.numeric(tmp_jags$jags.ini$lambda),
    sigma = det$sigma,
    p0 = det$p0,
    psi = runif(1, 0.6, 0.9)
  )

  inits_unif <- list(
    z = zst,
    S = Sst,
    sigma = det$sigma,
    p0 = det$p0,
    psi = runif(1, 0.6, 0.9)
  )

  stopifnot(
    length(inits_gam$beta) == 14L,
    length(inits_gam$lambdaS) == 4L,
    all(dim(data_gam$S1) == c(9L, 18L)),
    all(dim(data_gam$S2) == c(4L, 8L)),
    length(data_gam$zeroS) == 14L,
    all(dim(data_gam$XG) == c(100L, 100L, 13L))
  )

  # GAM model
  R_gam <- nimbleModel(
    code = code_gam,
    constants = constants,
    data = data_gam,
    inits = inits_gam,
    check = FALSE,
    calculate = FALSE
  )

  R_gam$initializeInfo()
  stopifnot(is.finite(R_gam$calculate()))

  C_gam <- compileNimble(R_gam)

  conf_gam <- configureMCMC(
    R_gam,
    monitors = c(
      "N", "p0", "psi", "sigmaR",
      "beta", "lambdaS"
    ),
    useConjugacy = FALSE
  )

  conf_gam$removeSamplers("S")

  ACnodes <- paste0(
    "S[",
    seq_len(M),
    ", 1:2]"
  )

  for (node in ACnodes) {
    conf_gam$addSampler(
      target = node,
      type = "RW_block",
      control = list(adaptScaleOnly = TRUE),
      silent = TRUE
    )
  }

  conf_gam$removeSampler("beta[2:10]")

  conf_gam$addSampler(
    target = "beta[2:10]",
    type = "RW_block",
    silent = TRUE
  )

  conf_gam$removeSampler("beta[11:14]")

  conf_gam$addSampler(
    target = "beta[11:14]",
    type = "RW_block",
    silent = TRUE
  )

  conf_gam$removeSamplers("z")

  for (node in R_gam$expandNodeNames("z")) {
    conf_gam$addSampler(
      target = node,
      type = "slice",
      silent = TRUE
    )
  }

  M_gam <- buildMCMC(conf_gam)

  CM_gam <- compileNimble(
    M_gam,
    project = R_gam
  )

  gam_seeds <- as.integer(
    (
      rep_seed +
      10000L +
      seq_len(n_chains)
    ) %% 1e8 +
      1L
  )

  out_gam <- runMCMC(
    CM_gam,
    niter = burnin + n_keep,
    nburnin = burnin,
    nchains = n_chains,
    inits = inits_gam,
    setSeed = gam_seeds,
    progressBar = TRUE,
    samplesAsCodaMCMC = TRUE
  )

  # Uniform model
  R_unif <- nimbleModel(
    code = code_unif,
    constants = constants,
    data = data_unif,
    inits = inits_unif,
    check = FALSE,
    calculate = FALSE
  )

  R_unif$initializeInfo()
  stopifnot(is.finite(R_unif$calculate()))

  C_unif <- compileNimble(R_unif)

  conf_unif <- configureMCMC(
    R_unif,
    monitors = c(
      "N", "p0", "psi", "sigmaR"
    ),
    useConjugacy = FALSE
  )

  conf_unif$removeSamplers("S")

  for (node in ACnodes) {
    conf_unif$addSampler(
      target = node,
      type = "RW_block",
      control = list(adaptScaleOnly = TRUE),
      silent = TRUE
    )
  }

  conf_unif$removeSamplers("z")

  for (node in R_unif$expandNodeNames("z")) {
    conf_unif$addSampler(
      target = node,
      type = "slice",
      silent = TRUE
    )
  }

  M_unif <- buildMCMC(conf_unif)

  CM_unif <- compileNimble(
    M_unif,
    project = R_unif
  )

  unif_seeds <- as.integer(
    (
      rep_seed +
      20000L +
      seq_len(n_chains)
    ) %% 1e8 +
      1L
  )

  out_unif <- runMCMC(
    CM_unif,
    niter = burnin + n_keep,
    nburnin = burnin,
    nchains = n_chains,
    inits = inits_unif,
    setSeed = unif_seeds,
    progressBar = TRUE,
    samplesAsCodaMCMC = TRUE
  )

  gam_samples <- as.matrix(out_gam)
  unif_samples <- as.matrix(out_unif)

  I_gam <- posterior_intensity(
    gam_samples,
    XG,
    habMat,
    block = intensity_block
  )

  N_gam <- unname(
    quantile(gam_samples[, "N"], c(0.025, 0.975))
  )

  N_unif <- unname(
    quantile(unif_samples[, "N"], c(0.025, 0.975))
  )

  sigma_gam <- unname(
    quantile(gam_samples[, "sigmaR"], c(0.025, 0.975))
  )

  sigma_unif <- unname(
    quantile(unif_samples[, "sigmaR"], c(0.025, 0.975))
  )

  beta_sd <- apply(
    gam_samples[
      ,
      paste0("beta[", 2:14, "]"),
      drop = FALSE
    ],
    2,
    sd
  )

  stopifnot(all(beta_sd > 0))

  result <- list(
    seed = rep_seed,
    rep_index = rep_index,
    n_captured = n_captured,
    total_detections = total_detections,

    metrics = c(
      RMSE_GAM =
        sqrt(mean((I_true - I_gam)^2)),

      RMSE_UNIF =
        sqrt(mean((I_true - I_unif)^2)),

      Spearman_GAM =
        cor(c(I_true), c(I_gam), method = "spearman"),

      N_GAM_mean =
        mean(gam_samples[, "N"]),

      N_UNIF_mean =
        mean(unif_samples[, "N"]),

      N_GAM_lower = N_gam[1],
      N_GAM_upper = N_gam[2],

      N_GAM_covered =
        N_gam[1] <= N_true &&
        N_gam[2] >= N_true,

      N_UNIF_lower = N_unif[1],
      N_UNIF_upper = N_unif[2],

      N_UNIF_covered =
        N_unif[1] <= N_true &&
        N_unif[2] >= N_true,

      sigma_GAM_mean =
        mean(gam_samples[, "sigmaR"]),

      sigma_UNIF_mean =
        mean(unif_samples[, "sigmaR"]),

      sigma_GAM_lower = sigma_gam[1],
      sigma_GAM_upper = sigma_gam[2],

      sigma_GAM_covered =
        sigma_gam[1] <= sigma_true &&
        sigma_gam[2] >= sigma_true,

      sigma_UNIF_lower = sigma_unif[1],
      sigma_UNIF_upper = sigma_unif[2],

      sigma_UNIF_covered =
        sigma_unif[1] <= sigma_true &&
        sigma_unif[2] >= sigma_true
    ),

    beta_sd = beta_sd
  )

  rm(
    R_gam, C_gam, conf_gam, M_gam, CM_gam,
    R_unif, C_unif, conf_unif, M_unif, CM_unif,
    out_gam, out_unif, gam_samples, unif_samples, I_gam
  )

  gc()
  result
}

# -----------------------------------------------------------------------------
# Run and save all replicates
# -----------------------------------------------------------------------------

results <- vector("list", n_reps)

for (r in seq_len(n_reps)) {
  results[[r]] <- run_rep(
    rep_index = r,
    rep_seed = rep_seeds[r]
  )

  rep_payload <- results[[r]]

  save(
    rep_payload,
    file = file.path(
      save_dir,
      sprintf(
        "%s_rep%03d_seed%09d.RData",
        file_prefix,
        r,
        rep_seeds[r]
      )
    ),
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

perf <- function(estimate, covered, truth) {
  error <- estimate - truth

  c(
    coverage_pct =
      100 * mean(as.logical(covered)),

    mean_estimate =
      mean(estimate),

    relative_rmse_pct =
      100 * sqrt(mean(error^2)) / truth,

    relative_bias_pct =
      100 * mean(error) / truth
  )
}

performance_summary <- rbind(
  `N | SCR-GAM` = with(
    replicate_summary,
    perf(N_GAM_mean, N_GAM_covered, N_true)
  ),

  `N | SCR-Uniform` = with(
    replicate_summary,
    perf(N_UNIF_mean, N_UNIF_covered, N_true)
  ),

  `sigma | SCR-GAM` = with(
    replicate_summary,
    perf(
      sigma_GAM_mean,
      sigma_GAM_covered,
      sigma_true
    )
  ),

  `sigma | SCR-Uniform` = with(
    replicate_summary,
    perf(
      sigma_UNIF_mean,
      sigma_UNIF_covered,
      sigma_true
    )
  )
)

comparison_summary <- with(
  replicate_summary,
  c(
    GAM_above_Uniform =
      sum(N_GAM_mean > N_UNIF_mean),

    GAM_above_truth =
      sum(N_GAM_mean > N_true),

    Uniform_above_truth =
      sum(N_UNIF_mean > N_true),

    GAM_lower_absolute_error =
      sum(
        abs(N_GAM_mean - N_true) <
          abs(N_UNIF_mean - N_true)
      )
  )
)

cat("\nSimulation performance:\n")
print(round(performance_summary, 3))

cat("\nModel comparisons:\n")
print(comparison_summary)

cat("\nFirst ten replicates:\n")

print(
  head(
    replicate_summary[
      ,
      c(
        "replicate",
        "seed",
        "n_captured",
        "total_detections",
        "N_GAM_mean",
        "N_UNIF_mean"
      )
    ],
    10
  )
)