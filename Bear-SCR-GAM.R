# =============================================================================
# Integrated Spatial Capture‑Recapture (SCR-GAM) Model for Brown Bear Density
# Cantabrian Mountains — Full NIMBLE Implementation
# =============================================================================
# Purpose:
#   Implement a fully integrated Spatial Capture‑Recapture (SCR) model using
#   NIMBLE to estimate brown bear density across the Cantabrian Mountains,
#   covering Asturias, Cantabria, Castilla y León, and Galicia. The model
#   combines scat- and hair‑sample detections from transects with hair‑trap
#   detections, integrating multiple data sources within a unified hierarchical
#   framework. Habitat heterogeneity is incorporated via raster‑derived
#   covariates and GAM‑based smooth surfaces.
#
# Key components:
#   - Loading and preprocessing of detection histories and spatial covariates
#   - Construction of the habitat mask and spatial grid via `makeJAGSmask`
#   - Generation of GAM-based smooth covariates using `mgcv::jagam`
#   - Formulation of the SCR model in NIMBLE:
#       * hierarchical structure for intensity and detection
#       * vectorized custom detection functions
#       * custom Poisson likelihood (dPoissonVector)
#   - Data augmentation for unknown population size
#   - Initialization of latent states and MCMC configuration
#   - Custom samplers and monitoring configuration
#   - Posterior extraction and diagnostic summaries
#
# Requirements:
#   - R packages:
#       nimble, scrbook, terra, raster, secr, jagsUI,
#       mcmcOutput, tidyverse, ggplot2, mgcv, fields, etc.
#   - External files:
#       detection histories, trap locations,
#       spatial raster layers (elevation, forest, human density, etc.)
#       plus custom functions
#   - Custom functions/scripts:
#       SCR_bear_functions.R
#       convertRaster()
#       GetDetectionRate1()
#       GetDetectionRate2()
#       dPoissonVector()
#
# Inputs expected in the working environment:
#   - Detection histories for transects and hair traps
#   - Raster layers for environmental covariates
#   - Coordinates of sampling devices
#   - Settings for the spatial state space and augmentation level
#
# Outputs:
#   - Posterior summaries for density (D), abundance (N), sex ratio (SR),
#     detection parameters, and spatial intensity surface
#   - MCMC diagnostics and convergence summaries
#   - Posterior draws saved to disk (optional)
#
# Date: 2026-02-01
# José Jiménez
# =============================================================================


# -----------------------------------------------------------------------------
# Setup: working directory, packages, and custom functions
# -----------------------------------------------------------------------------
setwd('C:/...') # Update the path to reflect where the data and GIS folders are located

library(nimble)
nimble:::setNimbleOption('allowDynamicIndexing', TRUE)
library(basicMCMCplots)
library(coda)
library(lattice)
library(raster)
library(secr)
library(jagsUI)
library(makeJAGSmask)
library(terra)
library(scrbook)
library(mcmcOutput)
library(MCMCvis)
library(tidyverse)
library(ggplot2)

# Custom functions used throughout
source('SCR_bear_functions.R')

# -----------------------------------------------------------------------------
# Ensure PROJ and GDAL data are discoverable
# -----------------------------------------------------------------------------
# 1) Locate proj.db inside the sf package
projdb_path <- system.file("proj/proj.db", package = "sf")
projdb_path
# [It should return a valid path, e.g., "C:/Users/.../R/win-library/4.4/sf/proj/proj.db"]

# 2) Export PROJ_LIB pointing to its folder (not to the file)
Sys.setenv(PROJ_LIB = dirname(projdb_path))

# (Optional) Some installations also require GDAL_DATA:
gdal_data_path <- system.file("gdal", package = "sf")
if (nzchar(gdal_data_path)) Sys.setenv(GDAL_DATA = gdal_data_path)

# 3) Check that PROJ is now accessible
sf::sf_extSoftVersion()
target_wkt <- sf::st_crs(25830)$wkt  # ETRS89 / UTM zone 30N WKT target


# -----------------------------------------------------------------------------
# Detection data: scat and hair from transects, and hair traps
# -----------------------------------------------------------------------------
# Scat sampling (transects; detector='count', single occasion)
bearS.ch <- read.capthist("./data/captScat.txt", "./data/traps.txt",
                          detector = 'count', noccasions = 1)
bearS <- aperm(bearS.ch, c(1, 3, 2))
yS <- apply(bearS, c(1, 2), sum)
(nind <- dim(yS)[1])              # number of identified individuals
yS[, 1] <- 0                      # zero-count column (alignment)
sum(yS)
dim(yS[apply(yS, 1, sum) > 0, ])

# Hair sampling (transects; detector='count', single occasion)
bearH.ch <- read.capthist("./data/captHair.txt", "./data/traps.txt",
                          detector = 'count', noccasions = 1)
bearH <- aperm(bearH.ch, c(1, 3, 2))
yH <- apply(bearH, c(1, 2), sum)
(nind <- dim(yH)[1])
yH[, 1] <- 0
sum(yH)
dim(yH[apply(yH, 1, sum) > 0, ])

# Hair-trap sampling (Castilla y León; multiple occasions)
bearHTCyL.ch <- read.capthist("./data/captHairTrapsCyL.txt",
                              "./data/trapPeloCyL.txt",
                              detector = 'count', noccasions = 4)
bearHTCyL <- aperm(bearHTCyL.ch, c(1, 3, 2))
yHTCyL <- apply(bearHTCyL, c(1, 2), sum)
(nind <- dim(yHTCyL)[1])
yHTCyL[, 100] <- 0
sum(yHTCyL)

# Hair-trap sampling (Cantabria; multiple occasions)
bearHTCA.ch <- read.capthist("./data/captHairTrapsCA.txt",
                             "./data/trapPeloCA.txt",
                             detector = 'count', noccasions = 4)
bearHTCA <- aperm(bearHTCA.ch, c(1, 3, 2))
yHTCA <- apply(bearHTCA, c(1, 2), sum)
(nind <- dim(yHTCA)[1])
yHTCA[, 1] <- 0
sum(yHTCA)

# Sex information (encoded as factor → numeric)
sex <- read.table("./data/SEX.txt", header = TRUE)
sex <- as.numeric(as.factor(sex$Sex))
head(sex)

# Effort per unit (scaled)
EF <- read.table("./data/Effort.txt", header = FALSE)[, 1]
Eff <- EF / 10000

# Administrative regions for traps (factor-coded)
CA <- read.table("./data/CCAA.txt", header = TRUE)
CA <- as.numeric(as.factor(CA[, 2]))


# -----------------------------------------------------------------------------
# Spatial data preparation: study area and covariate rasters
# -----------------------------------------------------------------------------
bearPoly <- vect("./GIS/bearPoly.shp")
crs_target <- "EPSG:25830"

elevC <- rast("./GIS/elevation") |>
  aggregate(8) |>
  crop(bearPoly, mask = TRUE)
names(elevC) <- "Elev"

forestC <- rast("./GIS/forest.tif")
names(forestC) <- "Forest"
crs(forestC) <- crs(elevC)
forestC <- crop(forestC, bearPoly, mask = TRUE)

dens <- rast("./GIS/dens_REG.tif") |>
  terra::project(target_wkt)

crs(elevC) <- crs_target
crs(dens) <- crs_target

template <- crop(elevC, dens)
dens_aligned <- resample(dens, template, method = "bilinear")
elev_aligned <- crop(elevC, ext(template))

elev_aligned <- mask(elev_aligned, dens_aligned)
dens_aligned <- mask(dens_aligned, elev_aligned)
dens_aligned <- log(dens_aligned)



# -----------------------------------------------------------------------------
# Create X/Y index rasters to carry grid coordinates as covariates
# -----------------------------------------------------------------------------

library(raster)

grid_ext <- extent(-313100.2, 1306900, 3942375, 4954375)

rx <- raster(ncol = 405, nrow = 253, ext = grid_ext, crs = crs(elevC))
values(rx) <- rep(seq_len(ncol(rx)), each = nrow(rx))
Xc <- crop(rast(rx), bearPoly, mask = TRUE)

ry <- raster(ncol = 405, nrow = 253, ext = grid_ext, crs = crs(elevC))
values(ry) <- rep(seq_len(nrow(ry)), times = ncol(ry))
Yc <- crop(rast(ry), bearPoly, mask = TRUE)


# Harmonize raster classes for downstream use
elev <- raster(elevC)
forest <- resample(raster(forestC), elev)
dens <- raster(dens_aligned)


# -----------------------------------------------------------------------------
# Trap locations and visualization
# -----------------------------------------------------------------------------
traplocs <- secr::traps(bearS.ch)          # transect centroids (scat/hair)

# Castilla y León hair traps
traplocs2 <- traps(bearHTCyL.ch)
Xht1 <- data.matrix(traplocs2)
rownames(Xht1) <- 1:706
colnames(Xht1) <- c("X","Y")

# Cantabria hair traps
traplocs3 <- traps(bearHTCA.ch)
Xht2 <- data.matrix(traplocs3)
rownames(Xht2) <- 1:45
colnames(Xht2) <- c("X","Y")

# Combine all trap sets for plotting/checks
traps <- rbind(data.frame(traplocs),
               data.frame(traplocs2),
               data.frame(traplocs3))
plot(bearPoly, asp = TRUE)
points(traps, pch = "+")


# -----------------------------------------------------------------------------
# Build covariate stack for mask conversion
# -----------------------------------------------------------------------------
JJ0 <- stack(elev, forest, dens, raster(Xc), raster(Yc))
names(JJ0) <- c("Elev", "Forest", "HumDens", "X", "Y")

mask0 <- convertRaster(JJ0, traps)

Xc_grid <- rast(mask0$X)
plane_coord <- as.data.frame(Xc_grid, xy = TRUE)
nsite <- 80 * 44

# -----------------------------------------------------------------------------
# Generate smooth spatial covariates via mgcv::jagam 
# -----------------------------------------------------------------------------
tmp_jags <- mgcv::jagam(
  response ~ s(x, k = 10) + s(y, k = 5),
  data = data.frame(
    response = rep(1, nsite),
    x = plane_coord[[1]],
    y = plane_coord[[2]]
  ),
  family = "poisson",
  file = "tmp.jags"
)

str(tmp_jags$jags.data$S1)
str(tmp_jags$jags.data$X)

XX <- array(tmp_jags$jags.data$X, dim = c(44, 80, 15))

D_list <- lapply(2:14, function(i) {
  D <- rast(t(XX[, , i]))
  crs(D) <- crs_target
  ext(D) <- ext(elevC)
  D <- resample(D, elevC)
  D <- crop(D, elev, mask = TRUE)
  raster(D)
})
names(D_list) <- paste0("D", seq_along(D_list))


Elev <- elev
Forest <- forest
HumDens <- dens
Elev2 <- Elev^2
Forest2 <- Forest^2

JJ <- stack(
  D_list,
  scale(Elev),
  scale(Elev2),
  scale(Forest),
  scale(Forest2),
  scale(HumDens)
)

names(JJ) <- c(
  paste0("D", 1:13),
  "Elev", "Elev2", "Forest", "Forest2", "HumDens"
)

par(mfrow = c(6, 5), mar = rep(3.5, 4))
plot(JJ)
dev.off()


# -----------------------------------------------------------------------------
# NIMBLE model definition (SCR-GAM with mixture on sigma)
# -----------------------------------------------------------------------------
code <- nimbleCode({

  # Data augmentation parameter and sex proportion priors
  psi     ~ dunif(0, 1)  
  psi.sex ~ dunif(0, 1)
  
  # Gaussian priors for smooth basis coefficients (S1/S2) with lambda hyperpriors
  K1[1:9, 1:9]   <- S1[1:9, 1:9]     * lambdaS[1] + S1[1:9, 10:18] * lambdaS[2]
  beta[1:9]      ~ dmnorm(zeroS[2:10], K1[1:9, 1:9])
  K2[1:4, 1:4]   <- S2[1:4, 1:4]     * lambdaS[3] + S2[1:4, 5:8]   * lambdaS[4]
  beta[10:13]    ~ dmnorm(zeroS[11:14], K2[1:4, 1:4])

  # Smoothing parameter priors (weakly informative)
  for (i in 1:4) {
    lambdaS[i] ~ dgamma(.05, .005)
  } 
  
  # Linear effects for covariates
  for (i in 1:5) {
    b[i] ~ dnorm(0, 0.01)
  }

  # Baseline detection (log-scale) per method and region; sex effect is additive/subtractive
  alpha1.pS ~ dunif(-10, 10)
  alpha1.pH ~ dunif(-10, 10)
  for (r in 1:4) {
    alpha2.pS[r] ~ dunif(-10, 10)
    alpha2.pH[r] ~ dunif(-10, 10)
  }  
  lp0S.sex ~ dnorm(0, 0.01)
  lp0H.sex ~ dnorm(0, 0.01)
  
  # Hair-trap specific baseline detection rate (per-sex for CyL; one for Cantabria)
  for (i in 1:2) {
    p0HT1[i] ~ dunif(0, 5)
  }    
  p0HT2 ~ dunif(0, 5) 

  # Mixture proportions for movement scale by sex (two components)
  for (s in 1:2) {
    pi_group[s, 1:2] ~ ddirch(dirich_alpha[s, 1:2])  # s = 1 (female), s = 2 (male)
  }

  # Component-specific movement parameters (alpha1_mix → sigma_mix)
  for (s in 1:2) {
    for (g in 1:2) {
      alpha1_mix[s, g] ~ dnorm(0, 0.1)
      sigma_mix[s, g]  <- sqrt(1 / (2 * alpha1_mix[s, g]))
      sigmaR_mix[s, g] <- sigma_mix[s, g] * pixelWidth
    }
  }

  # Constraints: enforce sigma_mix[ ,1] < sigma_mix[ ,2] within each sex
  one[1] ~ dconstraint(sigma_mix[1, 1] < sigma_mix[1, 2])  # females
  one[2] ~ dconstraint(sigma_mix[2, 1] < sigma_mix[2, 2])  # males

  # Trap-level baseline detection p0 for scat/hair (transects), with regional and sex effects
  for (j in 1:nTraps1) {
    log(p0S[1, j]) <-  alpha1.pS * log.Eff[j] + alpha2.pS[CA[j]] + lp0S.sex
    log(p0S[2, j]) <-  alpha1.pS * log.Eff[j] + alpha2.pS[CA[j]] - lp0S.sex
    log(p0H[1, j]) <-  alpha1.pH * log.Eff[j] + alpha2.pH[CA[j]] + lp0H.sex
    log(p0H[2, j]) <-  alpha1.pH * log.Eff[j] + alpha2.pH[CA[j]] - lp0H.sex
  }
   
  # Spatial intensity (log-scale): smooth basis + raw covariates + interaction
  for (i in 1:up1) {
    for (j in 1:up2) {
      log(lam[i, j]) <- inprod(beta[1:9],   XG[i, j, 1:9])   +
                        inprod(beta[10:13], XG[i, j, 10:13]) +
                        b[1] * Elev[i, j]   + b[2] * Elev2[i, j] +
                        b[3] * Forest[i, j] +
                        b[4] * HumDens[i, j] +
                        b[5] * Elev[i, j] * HumDens[i, j]
    }
  }

  # Zero out non-habitat and normalize to a proper discrete distribution
  lamZ[1:up1, 1:up2] <- lam[1:up1, 1:up2] * habMat[1:up1, 1:up2]
  probs[1:up1, 1:up2] <- lamZ[1:up1, 1:up2] / sum(lamZ[1:up1, 1:up2])
  
  # Individual-level processes: sex, mixture component, activity centers (AC)
  for (i in 1:M) {
    SEX[i] ~ dbern(psi.sex)
    SEX2[i] <- SEX[i] + 1
    group[i] ~ dcat(pi_group[SEX2[i], 1:2])
    alpha1_ind[i] <- alpha1_mix[SEX2[i], group[i]]
    sigma_ind[i]  <- sqrt(1 / (2 * alpha1_ind[i]))
    males[i]    <- z[i] * SEX[i]          # realized males
    females[i]  <- z[i] * (1 - SEX[i])    # realized females
    z[i] ~ dbern(psi)
    S[i, 1] ~ dunif(1, upperLimit[1])     # AC
    S[i, 2] ~ dunif(1, upperLimit[2])
    negLogDen[i] <- -log(probs[trunc(S[i, 1]), trunc(S[i, 2])])  # zeros trick
    zerosL[i] ~ dpois(negLogDen[i])
    
    # Detection rates by method and trap set (vectorized)
    pS[i, 1:nTraps1] <- GetDetectionRate1(s = S[i, 1:2],
                                          X = trapMat1[1:nTraps1, 1:2],
                                          J = nTraps1,
                                          alpha1 = alpha1_ind[i],
                                          p0 = p0S[SEX2[i], 1:nTraps1],
                                          z = z[i])
    pH[i, 1:nTraps1] <- GetDetectionRate1(s = S[i, 1:2],
                                          X = trapMat1[1:nTraps1, 1:2],
                                          J = nTraps1,
                                          alpha1 = alpha1_ind[i],
                                          p0 = p0H[SEX2[i], 1:nTraps1],
                                          z = z[i])
    pHT1[i, 1:nTraps2] <- GetDetectionRate2(s = S[i, 1:2],
                                           X = trapMat2[1:nTraps2, 1:2],
                                           J = nTraps2,
                                           alpha1 = alpha1_ind[i],
                                           p0 = p0HT1[SEX2[i]],
                                           z = z[i])                                            
    pHT2[i, 1:nTraps3] <- GetDetectionRate2(s = S[i, 1:2],
                                           X = trapMat3[1:nTraps3, 1:2],
                                           J = nTraps3,
                                           alpha1 = alpha1_ind[i],
                                           p0 = p0HT2,
                                           z = z[i])    
  }

  # Observation model for identified individuals (vectorized Poisson likelihoods)
  for (i in 1:n0) {
    # Scat samples (transects)
    yS[i, 1:nTraps1]   ~ dPoissonVector(pS[i, 1:nTraps1])
    # Hair samples (transects)
    yH[i, 1:nTraps1]   ~ dPoissonVector(pH[i, 1:nTraps1])
    # Hair-trap samples (Castilla y León)
    yHT1[i, 1:nTraps2] ~ dPoissonVector(pHT1[i, 1:nTraps2]) 
    # Hair-trap samples (Cantabria)
    yHT2[i, 1:nTraps3] ~ dPoissonVector(pHT2[i, 1:nTraps3])
  }

  # Augmented individuals with zero-trick (R. Chandler approach)
  for (i in (n0 + 1):M) {
    zeros1[i] ~ dpois(sum(pS[i, 1:nTraps1]))
    zeros2[i] ~ dpois(sum(pH[i, 1:nTraps1]))
    zeros3[i] ~ dpois(sum(pHT1[i, 1:nTraps2]))
    zeros4[i] ~ dpois(sum(pHT2[i, 1:nTraps3]))
  }
  
  # Derived quantities
  N        <- sum(z[1:M])              # realized abundance
  Nmales   <- sum(males[1:M])          # realized males
  Nfemales <- sum(females[1:M])        # realized females
  SR       <- Nmales / N               # male sex ratio
  D        <- 1e+8 * N / area          # density (individuals per 100 sq.km)
})


# -----------------------------------------------------------------------------
# Custom NIMBLE functions: detection and vectorized Poisson
# -----------------------------------------------------------------------------
GetDetectionRate1 <- nimbleFunction(
  run = function(s = double(1), p0 = double(1), alpha1 = double(0),
                 X = double(2), J = double(0), z = double(0)) { 
    returnType(double(1))
    if (z == 0) return(rep(0, J))
    if (z == 1) {
      d2  <- ((s[1] - X[1:J, 1])^2 + (s[2] - X[1:J, 2])^2)
      ans <- p0 * exp(-alpha1 * d2)
      return(ans)
    }
  }
)

GetDetectionRate2 <- nimbleFunction(
  run = function(s = double(1), p0 = double(0), alpha1 = double(0),
                 X = double(2), J = double(0), z = double(0)) { 
    returnType(double(1))
    if (z == 0) return(rep(0, J))
    if (z == 1) {
      d2  <- ((s[1] - X[1:J, 1])^2 + (s[2] - X[1:J, 2])^2)
      ans <- p0 * exp(-alpha1 * d2)
      return(ans)
    }
  }
)

# Vectorized Poisson likelihood (sum of log-probabilities over traps)
dPoissonVector <- nimbleFunction(
  run = function(x = double(1), lambda = double(1),
                 log = integer(0, default = 0)) {
    J   <- length(x)
    ans <- 0.0
    for (j in 1:J)
      ans <- ans + dpois(x[j], lambda[j], 1)
    returnType(double())
    if (log) return(ans)
    else return(exp(ans))
  }
)

# Generator for vectorized Poisson (for simulation)
rPoissonVector <- nimbleFunction(
  run = function(n = integer(), lambda = double(1)) {
    J   <- length(lambda)
    ans <- numeric(J)
    for (j in 1:J)
      ans[j] <- rpois(1, lambda[j])
    returnType(double(1))
    return(ans)
  }
)

# Register distribution so it can be used in BUGS-style declarations
registerDistributions(list(
  dPoissonVector = list(
    BUGSdist = "dPoissonVector(lambda)",
    Rdist    = "dPoissonVector(lambda)",
    discrete = TRUE,
    range    = c(0, Inf),
    types    = c('value = double(1)', 'lambda = double(1)'))
))


# -----------------------------------------------------------------------------
# Data augmentation, trap matrices, and covariates
# -----------------------------------------------------------------------------
n0 <- nind 

# Polygons centroids ("traps") for transects
X1 <- data.matrix(traplocs)
rownames(X1) <- 1:668
colnames(X1) <- c("X","Y")

# Augmentation size
M   <- 500
SEX <- c(sex - 1, rep(NA, (M - nind)))  # 0/1 encoding, then NA for augmented

# Augmented detection arrays (initialized to zero; fill with observed for first nind)
YaugS     <- array(0, c(M, nrow(X1)));    YaugS[1:nind, ]     <- yS
YaugH     <- array(0, c(M, nrow(X1)));    YaugH[1:nind, ]     <- yH
YaugHTCyL <- array(0, c(M, nrow(Xht1)));  YaugHTCyL[1:nind, ] <- yHTCyL
YaugHTCA  <- array(0, c(M, nrow(Xht2)));  YaugHTCA[1:nind, ]  <- yHTCA

# Build 3D tensor of smooth covariates over grid and mask out non-habitat
XG <- array(NA, c(80, 44, 13))
for (i in 1:13) {
  XG[, , i] <- mymask[[paste0("D", i)]] * habMat
}

# Organize data list for NIMBLE
zeros <- c(rep(NA, n0), rep(0, M - n0))
str(data <- list(
  yS           = yS,
  yH           = yH,
  yHT1         = yHTCyL,
  yHT2         = yHTCA,
  log.Eff      = log(Eff),
  XG           = XG,
  Elev         = mymask$Elev,
  Elev2        = mymask$Elev2,
  Forest       = mymask$Forest,
  HumDens      = mymask$HumDens,
  SEX          = SEX,
  one          = c(1, 1),
  S1           = tmp_jags$jags.data$S1,
  S2           = tmp_jags$jags.data$S2,
  zeroS        = tmp_jags$jags.data$zero,
  zerosL       = rep(0, M),
  zeros1       = zeros,
  zeros2       = zeros,
  zeros3       = zeros,
  zeros4       = zeros,                    
  habMat       = mymask$habMat, 
  trapMat1     = mymask$trapMat[1:668, ],
  trapMat2     = mymask$trapMat[669:1374, ],
  trapMat3     = mymask$trapMat[1375:1419, ]
))

# Constants list for NIMBLE
str(constants <- list(
  M            = M,
  n0           = n0,
  CA           = CA,
  dirich_alpha = matrix(rep(1, 4), nrow = 2, ncol = 2),
  nTraps1      = nrow(mymask$trapMat[1:668, ]),
  nTraps2      = nrow(mymask$trapMat[669:1374, ]),
  nTraps3      = nrow(mymask$trapMat[1375:1419, ]),
  pixelWidth   = mymask$pixelWidth, 
  area         = area,
  up1          = mymask$upperLimit[1] - 1,
  up2          = mymask$upperLimit[2] - 1,
  upperLimit   = mymask$upperLimit
))


# -----------------------------------------------------------------------------
# Initial values for AC; build combined detections
# -----------------------------------------------------------------------------
nTraps <- nrow(X)
ySi <- yHi <- yHTi <- yHT2i <- array(0, c(nind, nTraps))
ySi[1:nind, 1:668]         <- yS
yHi[1:nind, 1:668]         <- yH
yHTi[1:nind, 669:1374]     <- yHTCyL
yHT2i[1:nind, 1375:1419]   <- yHTCA
yT <- ySi + yHi + yHTi + yHT2i

# Initial ACs from centroid of captured trap locations (seeded within habitat)
Sst <- matrix(NA, nrow(yT), 2)
for (i in 1:nrow(yT)) {
  captTraps <- which(yT[i, ] > 0)                   # traps with captures
  captLocs  <- mymask$trapMat[captTraps, , drop = FALSE] # locations of those traps
  Sst[i, ]  <- colMeans(captLocs)
  # Ensure within habitat (edge cases can fall on zero cells):
  stopifnot(mymask$habMat[Sst[i, , drop = FALSE]] == 1)
}
Sst <- randomPoints(M, mymask, Sst)                 # complete to M seeds
                                         
# -----------------------------------------------------------------------------
# Initial values for parameters and latent states
# -----------------------------------------------------------------------------
set.seed(1960)
zst        <- c(rep(1, nind), rbinom((M - nind), 1, 0.7))
zeros.init <- c(rep(0, n0), rep(NA, M - n0))

# Initialize alpha1_mix so that alpha1[1] > alpha1[2] → sigma[1] < sigma[2]
alpha1_mix <- matrix(NA, nrow = 2, ncol = 2)
alpha1_mix[1, ] <- sort(runif(2, 0.05, 2), decreasing = TRUE)  # females
alpha1_mix[2, ] <- sort(runif(2, 0.05, 2), decreasing = TRUE)  # males

str(inits <- list(
  z           = zst, 
  S           = Sst,
  beta        = c(tmp_jags$jags.ini$b)[-1],
  b           = runif(5, -2, 2),
  lambdaS     = tmp_jags$jags.ini$lambda,
  alpha1.pS   = runif(1, 0, 2),
  alpha1.pH   = runif(1, 0, 2),
  alpha2.pS   = runif(4, 0, 2),
  alpha2.pH   = runif(4, 0, 2),
  lp0S.sex    = runif(1, -2, 2),
  lp0H.sex    = runif(1, -2, 2),
  p0HT1       = runif(2, 0, 0.2),
  p0HT2       = runif(1, 0, 0.2),
  pi_group    = matrix(c(0.5, 0.5, 0.5, 0.5), nrow = 2, byrow = TRUE),
  alpha1_mix  = alpha1_mix,
  group       = sample(1:2, M, replace = TRUE),
  SEX         = c(rep(NA, nind), rbinom((M - nind), 1, 0.5)),
  zeros1      = zeros.init,
  zeros2      = zeros.init,
  zeros3      = zeros.init,
  zeros4      = zeros.init,
  psi.sex     = runif(1, 0.4, 0.7),
  psi         = runif(1, 0.6, 0.9)
))

# -----------------------------------------------------------------------------
# Build and compile NIMBLE model; simulate dependent nodes for consistency
# -----------------------------------------------------------------------------
Rmodel <- nimbleModel(code = code, constants = constants,
                      data = data, inits = inits,
                      check = FALSE, calculate = FALSE)

# Helper to initialize complex dependent nodes
InitNod <- function(simNodes) {
  simNodeScalar <- Rmodel$expandNodeNames(simNodes)
  allNodes      <- Rmodel$getNodeNames()
  nodesSorted   <- allNodes[allNodes %in% simNodeScalar]
  set.seed(1960) # reproducible simulation
  for (n in nodesSorted) {
    Rmodel$simulate(n)
    depNodes <- Rmodel$getDependencies(n)
    Rmodel$calculate(depNodes)
  }
}

InitNod(simNodes = 'SEX2')
any(is.na(Rmodel$SEX2))

Rmodel$initializeInfo()
Rmodel$calculate()

Cmodel <- compileNimble(Rmodel)

# -----------------------------------------------------------------------------
# MCMC configuration: monitors, custom samplers
# -----------------------------------------------------------------------------
params  <- c('N','Nmales','Nfemales','D','SR','psi.sex',
             'alpha1.pS','alpha1.pH',
             'alpha2.pS','alpha2.pH',
             'lp0S.sex','lp0H.sex',
             'sigmaR_mix','psi',
             'beta','b')
params2 <- c('S','z','group','SEX')
          
conf <- configureMCMC(Rmodel, monitors = params, monitors2 = params2,
                      useConjugacy = FALSE)

# Rebuild samplers: block RW for activity centres and beta vectors; slice for z and alpha1_mix
conf$removeSamplers("S")
ACnodes <- paste0("S[", 1:constants$M, ", 1:2]")
for (node in ACnodes) {
  conf$addSampler(target = node,
                  type = "RW_block",
                  control = list(adaptScaleOnly = TRUE),
                  silent = TRUE)
}
conf$removeSampler("beta[1:9]")
conf$addSampler(target = paste0("beta[1:9]"),  type = "RW_block")
conf$removeSampler("beta[10:13]")
conf$addSampler(target = paste0("beta[10:13]"), type = "RW_block")
conf$removeSamplers('z')
for (node in Rmodel$expandNodeNames('z')) conf$addSampler(target = node, type = 'slice')
conf$removeSamplers("alpha1_mix")
for (node in Rmodel$expandNodeNames("alpha1_mix")) conf$addSampler(target = node, type = "slice")

MCMC     <- buildMCMC(conf)
CompMCMC <- compileNimble(MCMC, project = Rmodel)


# -----------------------------------------------------------------------------
# Run MCMC and extract posterior samples
# -----------------------------------------------------------------------------
nb <- 50000        # burn-in
ni <- 200000 + nb  # total iterations
nc <- 3            # number of chains

start.time2 <- Sys.time()
outNim <- runMCMC(CompMCMC, niter = ni, nburnin = nb, nchains = nc, inits = inits,
                  setSeed = TRUE, progressBar = TRUE, samplesAsCodaMCMC = TRUE)
end.time <- Sys.time()
end.time - start.time2  # post-compilation runtime

outNim$WAIC

mc  <- mcmcOutput(window(outNim$samples, 1))
mc2 <- mcmcOutput(window(outNim$samples2, 1))
summary(mc)
diagPlot(mc)
