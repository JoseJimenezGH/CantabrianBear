# =============================================================================
# Simulation Pipeline for SCR‑GAM and SCR‑Uniform Models
# Patchy‑Habitat Mask Construction, Two‑Core Density Surface,
# Posterior Reconstruction, and NIMBLE Model Execution
# Medium scenario: beta_true = 1.15 | spatial smooth: s(x, y, k = 15)
# =============================================================================
# Purpose:
#   Build a complete reproducible simulation environment for testing
#   Spatial Capture‑Recapture (SCR) models under both GAM‑based and
#   uniform spatial intensity formulations. The script constructs a
#   patchy‑habitat mask, simulates a two‑core Gaussian density surface,
#   generates activity centers and detection data, prepares covariate
#   arrays from a GAM basis (mgcv::jagam), and fits SCR‑GAM and SCR‑Uniform
#   models using NIMBLE with custom distributions and initialization routines.
#
# Key components:
#   - Loading required SCR/NIMBLE packages and helper tools
#   - Building a polygon‑bounded habitat mask using `secr` and `makeJAGSmask`
#   - Constructing a two‑core Gaussian density field and z‑scored covariate layer
#   - Simulating true activity centers (ACs) from spatial intensity
#   - Simulating Poisson trap counts under pixel‑space distances
#   - Data augmentation and construction of y matrices
#   - Generation of GAM‑based design matrices via `mgcv::jagam`
#   - Reshaping basis functions into 3D arrays for SCR‑GAM
#   - Preparing model constants, data lists, and robust initialization functions
#   - Full NIMBLE workflows:
#       * SCR‑GAM model (spatial smooth intensity)
#       * SCR‑Uniform model (constant intensity over habitat)
#   - Posterior extraction, intensity reconstruction, and diagnostic summaries
#
# Requirements:
#   - R packages:
#       secr, nimble, makeJAGSmask, mcmcOutput, scrbook,
#       terra, raster, mgcv, sf (optional), fields, etc.
#   - External files:
#       none required; simulation is self‑contained
#
# Inputs produced internally:
#   - Spatial mask, traps, covariate rasters, ACs, detection counts
#   - GAM basis arrays and penalty matrices (S1, zero)
#
# Outputs:
#   - Simulated detection histories and augmented data
#   - Fitted NIMBLE models (SCR‑GAM and SCR‑Uniform)
#   - Posterior summaries and reconstructed intensity surfaces
#   - Diagnostic plots and timing information
#
# Notes:
#   - The script mirrors the structure of the original example from
#     https://mmeredith.net/blog/2016/SECR_patchy_habitat_makeJAGSmask.htm
#     but extends it to a full SCR‑GAM simulation/estimation pipeline.
#   - All spatial operations maintain a strict 100 × 100 grid alignment.
#   - Custom detection and Poisson‑vector distributions are registered
#     for use in NIMBLE.
#
# Date:   2026‑01‑27
# =============================================================================


library(secr)
library(nimble)
library(makeJAGSmask)
library(mcmcOutput)
library(scrbook)
library(terra)
library(raster)
# (sf only needed if you want to set CRS WKT on plots; not required here)

## ---- Simulate ACs from Gaussian intensity surface & trap counts (Poisson) ----
set.seed(54279963) # reproducibility

## Align raster to 100x100 properly to avoid row mismatches
xlim <- c(0, 1000)   # aligned to pixelWidth=10 -> exactly 100 columns
ylim <- c(0, 1000)   # aligned to pixelWidth=10 -> exactly 100 rows

## ---- Traps: 10 x 10 grid fully inside the polygon (avoid boundary) ----
## Traps at 50,150,...,950 (no trap on the border)
traps <- secr::make.grid(nx = 10, ny = 10, spacing = 100, origin = c(50, 50))

## ---- Square polygon (CLOSED: repeat first vertex at the end) ----
pixelWidth <- 10  # -> 100 x 100 grid
patchDF <- data.frame(
  x = c(xlim[1], xlim[2], xlim[2], xlim[1], xlim[1]),
  y = c(ylim[1], ylim[1], ylim[2], ylim[2], ylim[1])
)

## ---- Build mask over the polygon ----
secrmask <- secr::make.mask(traps, spacing = pixelWidth,
                            type = "polygon", poly = patchDF)
mymask <- convertMask(secrmask, traps)

## ---- Create a two-core Gaussian density raster over the square ----
## Horizontal alignment: same y, different x (more separation)
rtemp <- raster::raster(xmn = xlim[1], xmx = xlim[2],
                        ymn = ylim[1], ymx = ylim[2], res = pixelWidth)
xy <- raster::xyFromCell(rtemp, 1:raster::ncell(rtemp))  # 10000 x 2

mu1 <- c(250, 500)
mu2 <- c(750, 500)
sigmaD1 <- 110
sigmaD2 <- 110

dens1 <- exp(-0.5 * rowSums((xy - matrix(mu1, nrow = nrow(xy), ncol = 2, byrow = TRUE))^2) / sigmaD1^2)
dens2 <- exp(-0.5 * rowSums((xy - matrix(mu2, nrow = nrow(xy), ncol = 2, byrow = TRUE))^2) / sigmaD2^2)

## Combine cores equally (same structure; keep variable names)
densRawVals <- 0.5 * dens1 + 0.5 * dens2

## z-score (no intercept in model; baseline at exp(0))
densS_vals <- scale(densRawVals)[, 1]
densS_vals[!is.finite(densS_vals)] <- 0 # safety
r_densS <- raster::setValues(rtemp, densS_vals)

## Push covariate into JAGSmask matrices
patchRS <- raster::stack(r_densS); names(patchRS) <- "densS"
mymask <- convertRaster(patchRS, traps)

## ---- 1) Target abundance (density or fixed N_true)
area_m2 <- diff(xlim) * diff(ylim)
area_ha <- area_m2 / 1e4
D_target <- 1.2  # animals per hectare
N_true <- max(50L, round(D_target * area_ha)) # minimum to avoid too few animals

## ---- 2) Build intensity (NO intercept) and sample ACs on the mask grid
beta_true <- 1.15 # strength of density effect
lamMat <- exp(beta_true * mymask$covMat) # mymask$covMat is your densS matrix
lamMat[!is.finite(lamMat)] <- 0 # safety
lamMat <- lamMat * mymask$habMat # outside habitat -> 0
tot <- sum(lamMat)
stopifnot(is.finite(tot), tot > 0)
probs <- as.vector(lamMat) / tot
cell_ids <- sample.int(n = length(probs), size = N_true, replace = TRUE, prob = probs)
ij <- arrayInd(cell_ids, .dim = dim(mymask$habMat))

## Continuous AC within pixel (uniform jitter in [0,1))
S_true_pix <- cbind(ij[, 1] + runif(N_true), ij[, 2] + runif(N_true))

## Optional: convert ACs to real-world coordinates for plotting against traps
S_true_real <- makeJAGSmask::convertOutput(S_true_pix, mymask) # [N_true, 2] in real units

## ---- 3) Simulate Poisson counts per trap & occasion using pixel-space distances
K <- 10           # occasions per trap (increase captures)
g0_val <- 0.05    # detection rate at the center per occasion
sigmaR <- 50      # detection scale in real units
sigmaPX <- sigmaR / mymask$pixelWidth # convert to pixel units for distance calc

d2fun <- function(s, X) (s[1] - X[, 1])^2 + (s[2] - X[, 2])^2
nTraps <- nrow(mymask$trapMat)
Y_all <- matrix(0L, nrow = N_true, ncol = nTraps)
for (i in seq_len(N_true)) {
  lam_i <- g0_val * exp(-d2fun(S_true_pix[i, ], mymask$trapMat) / (2 * sigmaPX^2)) * K
  Y_all[i, ] <- rpois(nTraps, lam_i)
}

## ---- 4) Keep only captured individuals and build yObs (original pipeline)
captured <- rowSums(Y_all) > 0
yObs <- Y_all[captured, , drop = FALSE]
n_captured <- nrow(yObs)
cat(sprintf("Simulated N_true = %d, captured = %d, total detections = %d\n",
            N_true, n_captured, sum(yObs)))

## ---- 5) Data augmentation (unchanged logic; uses the new yObs)
M <- 300L # or max(300L, n_captured + 100L)
y <- rbind(yObs, matrix(0L, (M - n_captured), nTraps))

## ---------- Plot A: density surface (z-scored) with traps ----------
plot_density_surface <- function(densS, habMat, trapMat, main = "Density surface (z-scored)") {
  stopifnot(all(dim(densS) == dim(habMat)))
  zplot <- densS
  zplot[habMat == 0] <- NA
  nx <- nrow(zplot); ny <- ncol(zplot)
  image(x = 1:nx, y = 1:ny, z = zplot,
        col = heat.colors(60, rev = TRUE),
        xlab = "x (pixels)", ylab = "y (pixels)",
        xlim = c(-10, 110), ylim = c(-10, 110), asp = 1, main = main)
  if (!is.null(trapMat)) {
    points(trapMat[, 1], trapMat[, 2], pch = 3, col = "black")
  }
  box()
}
plot_density_surface(densS = mymask$covMat,
                     habMat = mymask$habMat,
                     trapMat = mymask$trapMat,
                     main = "Two-core Gaussian density surface")
points(S_true_pix[, 1], S_true_pix[, 2],
       pch = 16, col = adjustcolor("blue", 0.7), cex = 1)
legend("topright", bg = "white",
       legend = c("Traps", "Simulated ACs"),
       pch = c(3, 16), col = c("black", "blue"))

## ---------- Prepare jagam basis (k = 10; fix row mismatch) ----------
Xc <- mymask$habMat
Xc <- rast(Xc)
## IMPORTANT: do not drop cells; ensures 10000 rows
plane_coord <- as.data.frame(Xc, xy = TRUE, na.rm = FALSE)
nsite <- nrow(plane_coord)  # should be exactly 10000

## The temporary GAM we will take apart (k = 10)
tmp_jags <- mgcv::jagam(
  response ~ s(x, y, k = 15),   # k=10 per your requirement
  data = data.frame(
    response = rep(1, nsite),
    x = plane_coord[, 1],
    y = plane_coord[, 2]
  ),
  family = "poisson",
  file = "tmp.jags"
)

## Design, penalty and zero from jagam
X_jg  <- tmp_jags$jags.data$X      # [10000 x ncoef]
S1    <- tmp_jags$jags.data$S1     # penalty matrix (smooth only; expected 9 x 18)
zero  <- tmp_jags$jags.data$zero   # zero vector (length = ncoef)

ncoef    <- ncol(X_jg)             # total coef (intercept + smooth)
p_smooth <- ncoef - 1              # number of smooth coefficients (should be 9 with k=10)

## Reshape X (excluding intercept) into 3D array [100,100,p_smooth] -> D1..D9
XX <- array(NA_real_, dim = c(100, 100, p_smooth))
for (j in 1:p_smooth) {
  XX[,,j] <- matrix(X_jg[, j + 1], nrow = 100, ncol = 100, byrow = TRUE)
}

## Stack raster (D1..D13) and push into JAGSmask as covariates
D_list <- vector("list", p_smooth)
for (i in 1:p_smooth) {
  D_i <- terra::rast(t(XX[,,i]))    # keep your earlier orientation choice
  D_list[[i]] <- raster::raster(D_i)
}
JJ <- raster::stack(D_list)
names(JJ) <- paste0("D", 1:p_smooth)

trapMat <- mymask$trapMat
habMat  <- mymask$habMat
mymask  <- convertRaster(JJ, as.data.frame(trapMat))
XG <- array(NA_real_, c(100, 100, p_smooth))
for (i in 1:p_smooth) {
  XG[,,i] <- mymask[[paste0("D", i)]] * habMat
}

## ---------- Prepare data & constants for NIMBLE (keep names; pass S1 & zero) ----------
str(dataList <- list(
  XG      = XG,
  habMat  = mymask$habMat,
  trapMat = mymask$trapMat,
  y       = y,
  zeros   = rep(0, M),
  S1      = S1,     # use S1 as given by jagam
  zeroS   = zero
))
constants <- list(
  M = M,
  nTraps = nTraps,
  nOcc = rep(10, nTraps),
  pixelWidth = mymask$pixelWidth,
  upperLimit = mymask$upperLimit
)
constants$imax <- constants$upperLimit[1] - 1L
constants$jmax <- constants$upperLimit[2] - 1L
str(constants)


## ============================= Start inits ================================

clip01 <- function(x, lo=0.0, hi=1.0) pmin(hi, pmax(lo, x))

is_hab_cell <- function(i,j, habMat) {
  if (i<1 || j<1 || i>nrow(habMat) || j>ncol(habMat)) return(FALSE)
  habMat[i,j] == 1
}

nearest_hab_cell <- function(xy, habMat) {
  # xy is continuous (pixel space). Return integer cell (i,j) that is hab==1
  i <- min(max(1L, floor(xy[1])), nrow(habMat))
  j <- min(max(1L, floor(xy[2])), ncol(habMat))
  if (is_hab_cell(i,j,habMat)) return(c(i,j))
  R <- max(nrow(habMat), ncol(habMat))
  for (r in 1:R) {
    ii <- (i-r):(i+r); jj <- (j-r):(j+r)
    ii <- ii[ii>=1 & ii<=nrow(habMat)]
    jj <- jj[jj>=1 & jj<=ncol(habMat)]
    grid <- expand.grid(ii, jj)
    hit <- which(habMat[cbind(grid[,1], grid[,2])] == 1)
    if (length(hit)>0) return(c(grid[hit[1],1], grid[hit[1],2]))
  }
  c(i,j)
}

safe_jitter <- function(n=1L, eps=0.25) { stats::runif(n, 0, eps) } # sub-pixel jitter

## Weighted centroids for captured individuals
weighted_centroids <- function(yObs, trapMat, habMat=NULL) {
  stopifnot(ncol(yObs) == nrow(trapMat))
  n_cap <- nrow(yObs)
  S_cap <- matrix(NA_real_, n_cap, 2)
  for (i in seq_len(n_cap)) {
    w <- yObs[i, ]
    if (sum(w) == 0) {
      S_cap[i, ] <- colMeans(trapMat) + safe_jitter(2, 0.5)
    } else {
      xw <- sum(trapMat[,1] * w) / sum(w)
      yw <- sum(trapMat[,2] * w) / sum(w)
      if (is.null(habMat)) {
        S_cap[i, ] <- c(xw, yw) + safe_jitter(2, 0.2)
      } else {
        ij <- nearest_hab_cell(c(xw, yw), habMat)
        S_cap[i, ] <- ij + safe_jitter(2, 0.9)
      }
    }
  }
  S_cap
}

## Sigma and p0 heuristics (pixels)
estimate_sigma_p0 <- function(yObs, trapMat, nOcc) {
  K <- if (length(nOcc)==1) nOcc[1] else mean(nOcc)
  S_cap <- weighted_centroids(yObs, trapMat, habMat=NULL)
  dists <- vector("list", nrow(yObs))
  for (i in seq_len(nrow(yObs))) {
    hit <- which(yObs[i,] > 0)
    if (length(hit) == 0) next
    dx <- ((S_cap[i,1] - trapMat[hit,1])^2 + (S_cap[i,2] - trapMat[hit,2])^2)
    dists[[i]] <- sqrt(dx)
  }
  all_d <- unlist(dists)
  sigma_init <- if (length(all_d)>0) stats::median(all_d) * 0.6 else 5
  sigma_init <- pmin(25, pmax(1, sigma_init)) # clamp [1,25] pixels

  max_per_ind <- apply(yObs, 1, function(r) max(r, na.rm=TRUE))
  p0_init <- stats::median(max_per_ind / K)
  p0_init <- pmin(0.5, pmax(1e-3, p0_init))
  list(sigma=sigma_init, p0=p0_init)
}

## Sample S for augmented individuals given a probability surface over habitat
sample_S_aug <- function(M_aug, habMat, probMat=NULL) {
  imax <- nrow(habMat); jmax <- ncol(habMat)
  ok <- which(habMat == 1)
  if (!is.null(probMat)) {
    prob <- probMat[ok]
    prob[!is.finite(prob)] <- 0
    if (sum(prob) <= 0) prob <- rep(1, length(ok))
    prob <- prob / sum(prob)
  } else {
    prob <- rep(1/length(ok), length(ok))
  }
  pick <- sample(ok, size=M_aug, replace=TRUE, prob=prob)
  ij <- cbind(((pick-1) %% imax) + 1L, ((pick-1) %/% imax) + 1L)
  S_aug <- ij + cbind(safe_jitter(nrow(ij), 0.95), safe_jitter(nrow(ij), 0.95))
  S_aug
}

## Validate and repair inits
validate_inits <- function(inits, habMat, upperLimit) {
  stopifnot(is.list(inits), is.matrix(inits$S))
  S <- inits$S
  S[,1] <- pmin(upperLimit[1], pmax(1, S[,1]))
  S[,2] <- pmin(upperLimit[2], pmax(1, S[,2]))
  for (i in seq_len(nrow(S))) {
    ij <- c(floor(S[i,1]), floor(S[i,2]))
    if (!is_hab_cell(ij[1], ij[2], habMat)) {
      fix <- nearest_hab_cell(S[i,], habMat)
      S[i,] <- fix + safe_jitter(2, 0.9)
    }
  }
  inits$S <- S
  inits$sigma <- pmin(200, pmax(1e-3, inits$sigma))
  inits$p0    <- pmin(2,    pmax(1e-4, inits$p0))
  inits$psi   <- clip01(inits$psi, 0.01, 0.99)
  inits$z[is.na(inits$z)] <- 0
  inits$z <- as.numeric(inits$z > 0.5)
  inits
}

## SCR-GAM init generator
make_inits_gam <- function(yObs, M, trapMat, habMat, mymask, nOcc,
                           tmp_jags=NULL, S1=NULL, zero=NULL, chain_id=1L) {
  set.seed(1000 + chain_id)
  n_captured <- nrow(yObs)
  S_cap <- weighted_centroids(yObs, trapMat, habMat)
  M_aug <- M - n_captured
  probMat <- if (!is.null(mymask$covMat)) {
    lam <- exp(mymask$covMat); lam[habMat==0] <- 0; lam/(sum(lam)+.Machine$double.eps)
  } else NULL
  S_aug <- sample_S_aug(M_aug, habMat, probMat)
  Sst <- rbind(S_cap, S_aug)
  z <- c(rep(1, n_captured), rep(0, M_aug))
  psi <- clip01(1.25 * n_captured / M, 0.05, 0.95)
  det_par <- estimate_sigma_p0(yObs, trapMat, nOcc)
  sigma_init <- det_par$sigma + stats::runif(1, -0.3, 0.3)
  p0_init    <- det_par$p0    * stats::runif(1, 0.9, 1.1)
  if (!is.null(tmp_jags) && !is.null(S1) && !is.null(zero)) {
    X_jg <- tmp_jags$jags.data$X
    ncoef <- ncol(X_jg)
    b0 <- tmp_jags$jags.ini$b
    lam0 <- tmp_jags$jags.ini$lambda
    beta_init <- rep(0, ncoef)
    beta_init[seq_len(min(length(b0), ncoef))] <- b0[seq_len(min(length(b0), ncoef))]
    lambda_init <- rep(10, 2)
    lambda_init[seq_len(min(2, length(lam0)))] <- lam0[seq_len(min(2, length(lam0)))]
  } else {
    beta_init <- c(0, rep(0, 14L))
    lambda_init <- c(10, 10)
  }
  inits <- list(z=z, S=Sst, sigma=sigma_init, p0=p0_init, psi=psi,
                beta=beta_init, lambda=lambda_init)
  validate_inits(inits, habMat, mymask$upperLimit)
}

## SCR-Uniform init generator
make_inits_uniform <- function(yObs, M, trapMat, habMat, mymask, nOcc, chain_id=1L) {
  set.seed(2000 + chain_id)
  n_captured <- nrow(yObs)
  S_cap <- weighted_centroids(yObs, trapMat, habMat)
  M_aug <- M - n_captured
  S_aug <- sample_S_aug(M_aug, habMat, probMat=NULL)
  Sst <- rbind(S_cap, S_aug)
  z <- c(rep(1, n_captured), rep(0, M_aug))
  psi <- clip01(1.25 * n_captured / M, 0.05, 0.95)
  det_par <- estimate_sigma_p0(yObs, trapMat, nOcc)
  sigma_init <- det_par$sigma + stats::runif(1, -0.3, 0.3)
  p0_init    <- det_par$p0    * stats::runif(1, 0.9, 1.1)
  inits <- list(z=z, S=Sst, sigma=sigma_init, p0=p0_init, psi=psi)
  validate_inits(inits, habMat, mymask$upperLimit)
}
## ================================= End init ===============================

params <- c('N','psi','p0','beta','lambda','sigma','sigmaR','S','z')

## Use observed captured matrix yObs already built above
n_captured <- nrow(yObs)

## Build per-chain init lists using robust generators
nc <- 3L  # number of chains (will be reused below)
inits_list <- lapply(1:nc, function(ch)
  make_inits_gam(
    yObs = yObs,
    M = M,
    trapMat = mymask$trapMat,
    habMat  = mymask$habMat,
    mymask  = mymask,
    nOcc    = rep(10, nrow(mymask$trapMat)),
    tmp_jags= tmp_jags,
    S1      = S1,
    zero    = zero,
    chain_id= ch
  )
)
## ============================================================
## SCR-GAM
## ============================================================

code1 <- nimbleCode({
  sigma ~ dunif(0, 200)
  p0    ~ dunif(0, 2)
  psi   ~ dbeta(1, 1)
  K1[1:14, 1:14] <- S1[1:14,1:14] * lambda[1]  + S1[1:14,15:28] * lambda[2]

  ## Intercept (placeholder)
  beta[1] ~ dnorm(0, 0.75)
  beta[2:15] ~ dmnorm(zeroS[2:15],K1[1:14,1:14]) 
  for (i in 1:2) {
    lambda[i] ~ dgamma(.05,.005)
  }
  
  ## Spatial intensity over habitat (no intercept):
  for (i in 1:imax) {
    for (j in 1:jmax) {
      log(lam[i, j]) <- inprod(beta[2:15], XG[i,j,1:14])
    }
  }
  lamS[1:imax, 1:jmax] <- lam[1:imax, 1:jmax] * habMat[1:imax, 1:jmax]
  probs[1:imax, 1:jmax] <- lamS[1:imax, 1:jmax] / sum(lamS[1:imax, 1:jmax])

  for (i in 1:M) {
    z[i] ~ dbern(psi)
    S[i, 1] ~ dunif(1, upperLimit[1])
    S[i, 2] ~ dunif(1, upperLimit[2])
    negLogDen[i] <- -log(probs[trunc(S[i,1]), trunc(S[i,2])])
    zeros[i] ~ dpois(negLogDen[i])

    p[i,1:nTraps] <- GetDetectionRate(
      s = S[i,1:2],
      X = trapMat[1:nTraps,1:2],
      J = nTraps,
      sigma = sigma,
      KT = nOcc[1:nTraps],
      p0 = p0,
      z  = z[i]
    )
    y[i,1:nTraps] ~ dPoissonVector(p[i,1:nTraps])
  }
  N      <- sum(z[1:M])
  sigmaR <- sigma * pixelWidth
})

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

dPoissonVector <- nimbleFunction(
  run = function(x = double(1), lambda = double(1), log = integer(0, default = 0)) {
    J <- length(x)
    ans <- 0.0
    for (j in 1:J) ans <- ans + dpois(x[j], lambda[j], 1)
    returnType(double())
    if (log) return(ans) else return(exp(ans))
  }
)

rPoissonVector <- nimbleFunction(
  run = function(n = integer(), lambda = double(1)) {
    J <- length(lambda)
    ans <- numeric(J)
    for (j in 1:J) ans[j] <- rpois(1, lambda[j])
    returnType(double(1))
    return(ans)
  }
)

registerDistributions(list(
  dPoissonVector = list(
    BUGSdist = "dPoissonVector(lambda)",
    Rdist    = "dPoissonVector(lambda)",
    discrete = TRUE,
    range    = c(0, Inf),
    types    = c('value = double(1)', 'lambda = double(1)')
  )
))

## ---------- Build & run MCMC (GAM) ----------

## --- GAM ---
Rmodel <- nimbleModel(code = code1, constants = constants,
                      data = dataList, inits = inits_list[[1]], check = FALSE)
Rmodel$initializeInfo(); Rmodel$calculate()
Cmodel <- compileNimble(Rmodel)
mcmc_conf <- configureMCMC(Rmodel, monitors = params)
MCMC <- buildMCMC(mcmc_conf)
CompMCMC <- compileNimble(MCMC, project = Rmodel)

## ---- Execute MCMC algorithm and extract samples ----
nb <- 5000 # Burnin
ni <- 5000 + nb # Iters
nc <- 3 # Chains
start.time2 <- Sys.time()
outNim <- runMCMC(CompMCMC, niter = ni, nburnin = nb, nchains = nc, inits = inits_list,
                  setSeed = TRUE, progressBar = TRUE, samplesAsCodaMCMC = TRUE)
end.time <- Sys.time()
print(end.time - start.time2) # post-compilation run time

print(summary(mcmcOutput(outNim[, c("N","p0","sigmaR","psi","lambda[1]","lambda[2]")])))

## Posterior intensity reconstruction (b[2..10])
b_names  <- paste0("beta[", 2:15, "]")
b_means  <- sapply(b_names, function(nm) mean(as.matrix(outNim[, nm])))

TT <- matrix(0, nrow = 100, ncol = 100)
for (k in 1:14) {
  TT <- TT + XG[,,k] * b_means[k]
}
image(x = 1:100, y = 1:100, z = exp(TT),
      useRaster = TRUE, asp = 1,
      xlab = "x (pixels)", ylab = "y (pixels)",
      main = "Posterior intensity (exp(TT))")
points(trapMat[,1], trapMat[,2], pch = 3, col = "black")

## ============================================================
## SCR-Uniform
## ============================================================
params <- c('N','psi','p0','sigmaR','S','z')

## Prepare data & constants for NIMBLE (only replace edgeS by densS)
str(dataList <- list(
  habMat = mymask$habMat,
  trapMat = mymask$trapMat,
  y = y,
  zeros = rep(0, M)
))
constants <- list(
  M = M,
  nTraps = nTraps,
  nOcc = rep(10, nTraps),
  pixelWidth = mymask$pixelWidth,
  upperLimit = mymask$upperLimit
)
constants$imax <- constants$upperLimit[1] - 1L
constants$jmax <- constants$upperLimit[2] - 1L


## -------- Initial values (robust system) --------
## Reuse utilities defined above; build per-chain inits for the uniform model
params <- c('N','psi','p0','sigmaR','S','z')

## Use observed captured matrix yObs built earlier
n_captured <- nrow(yObs)

nc <- 3L
inits_list <- lapply(1:nc, function(ch)
  make_inits_uniform(
    yObs = yObs,
    M = M,
    trapMat = mymask$trapMat,
    habMat  = mymask$habMat,
    mymask  = mymask,
    nOcc    = rep(10, nrow(mymask$trapMat)),
    chain_id= ch
  )
)

code2 <- nimbleCode({
  sigma ~ dunif(0, 200)
  p0 ~ dunif(0, 2)
  psi ~ dbeta(1, 1)

  ## Spatial intensity over habitat constant:
  probs[1:imax, 1:jmax] <- habMat[1:imax, 1:jmax] / sum(habMat[1:imax, 1:jmax])

  for (i in 1:M) {
    z[i] ~ dbern(psi)
    S[i, 1] ~ dunif(1, upperLimit[1])
    S[i, 2] ~ dunif(1, upperLimit[2])
    negLogDen[i] <- -log(probs[trunc(S[i,1]), trunc(S[i,2])])
    zeros[i] ~ dpois(negLogDen[i])

    p[i,1:nTraps] <- GetDetectionRate(
      s = S[i,1:2],
      X = trapMat[1:nTraps,1:2],
      J = nTraps,
      sigma = sigma,
      KT = nOcc[1:nTraps],
      p0 = p0,
      z = z[i]
    )
    y[i,1:nTraps] ~ dPoissonVector(p[i,1:nTraps])
  }
  N <- sum(z[1:M])
  sigmaR <- sigma * pixelWidth
})

# Reuse helper functions & registrations already defined above

## --- Uniform ---
Rmodel <- nimbleModel(code = code2, constants = constants,
                      data = dataList, inits = inits_list[[1]], check = FALSE)
Rmodel$initializeInfo(); Rmodel$calculate()
Cmodel <- compileNimble(Rmodel)
mcmc_conf <- configureMCMC(Rmodel, monitors = params)
MCMC <- buildMCMC(mcmc_conf)
CompMCMC <- compileNimble(MCMC, project = Rmodel)

nb <- 3000 # Burnin
ni <- 5000 + nb # Iters
nc <- 3 # Chains
start.time2 <- Sys.time()
outNim_unif <- runMCMC(CompMCMC, niter = ni, nburnin = nb, nchains = nc, inits = inits_list,
                       setSeed = TRUE, progressBar = TRUE, samplesAsCodaMCMC = TRUE)
end.time <- Sys.time()
print(end.time - start.time2)

summary(mcmcOutput(outNim_unif[, c('N','psi','p0','sigmaR')]))

