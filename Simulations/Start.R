suppressPackageStartupMessages({
  library(makeJAGSmask)
  library(secr)
  library(nimble)
  library(terra)
  library(raster)
  library(mgcv)
  library(spdep)
})

setwd("C:/Users/Jose_/OneDrive/Simulations/")

# Load the high-level runner (if not already sourced)
source("HighLevelSim.R")

# Target total reps and seeds identical to your original run
n_total <- 100
seeds <- compute_seeds(n_reps = n_total, seeds_seed = 123L)  # same seeds_seed you used

# Run: 1..100
tail_ix <- 1:100 #n_total
out_tail <- lapply(tail_ix, function(i) {
  run_one_sim(
    script_path = "C:/Simulations/SimTwoCoresLOW.R",
    seed        = seeds[i],
    q_hot       = 0.10,
    quiet       = FALSE,
    rep_index   = i,
    n_total     = n_total,
    save_RData  = TRUE,
    save_dir    = "C:/Simulations/SimResults3",
    file_prefix = "SimTwoCores"
  )
})

