# =============================================================================
# Post-processing (6): Abundance Inside and Outside the 50% HDR Cores
# =============================================================================
# Purpose:
#   Estimate posterior abundance inside and outside the western and eastern
#   50% highest-density regions (HDRs), using the same posterior draws retained
#   previously in cores_drawwise.rds. The fitted SCR model and MCMC chains are
#   not rerun.
#
#   For each retained posterior draw, the activity-center intensity surface is
#   reconstructed from the corresponding GAM and environmental coefficients and
#   normalized to obtain a utilization distribution. The 50% HDR is defined as
#   the set of highest-intensity raster cells accumulating 50% of the total
#   activity-center probability mass.
#
#   Spatially connected HDR components are identified using eight-neighbor cell
#   connectivity. When more than two components are present, the western and
#   eastern components are selected as the pair separated by at least 50 km
#   with the greatest combined probability mass. Their identities are assigned
#   according to centroid easting.
#
#   Individuals with z = 1 are assigned exhaustively to the western or eastern
#   core according to the nearest draw-specific HDR centroid. Each activity
#   center is then classified as inside or outside the HDR component associated
#   with its assigned core. Thus, individuals in the intervening lower-density
#   zone remain assigned to the nearest core but are classified as outside its
#   50% HDR.
#
# Draw-specific workflow:
#   1. Reconstruct the activity-center intensity surface from the matched
#      parameter draw.
#   2. Normalize the intensity surface to obtain the spatial probability
#      distribution of activity centers.
#   3. Extract the unsmoothed 50% HDR cells and identify the western and eastern
#      connected components.
#   4. Recover individuals with z = 1 and convert their latent activity-center
#      coordinates to UTM coordinates.
#   5. Assign each individual to the nearest western/eastern HDR centroid.
#   6. Classify each activity center as inside or outside the HDR component of
#      its assigned core.
#   7. Summarize western, eastern, and population-wide counts across posterior
#      draws using posterior means, medians, and 95% intervals.
#
# Inputs:
#   - outBearSCR-GAM.RData : fitted SCR-GAM posterior samples
#   - BearData.RData       : GAM bases and environmental covariates
#   - mymask.RData         : habitat mask, pixel width, and spatial origin
#   - cores_drawwise.rds   : posterior draws retained in the previous
#                            draw-specific core analysis
#
# Main settings:
#   - hdr_level  : cumulative activity-center probability defining the HDR
#                  (default: 0.50)
#   - min_sep_km : minimum separation between retained western and eastern
#                  HDR component centroids (default: 50 km)
#   - save_results
#
# Outputs when save_results = TRUE:
#   - hdr50_abundance_drawwise.rds
#   - hdr50_abundance_summary.rds
#   - hdr50_response_values.csv
#
# Reported quantities:
#   - total abundance assigned to the western and eastern cores
#   - abundance inside and outside each core-specific 50% HDR
#   - total abundance and percentage outside the two 50% HDRs
#   - probability mass retained by each selected component and by the complete
#     50% HDR
#   - distance between the western and eastern HDR centroids
#
# Notes:
#   - The HDRs are extracted directly from raster cells without spatial
#     smoothing, buffering, or polygon regularization.
#   - Core-level abundance is exhaustive because every individual with z = 1 is
#     assigned to the nearest western or eastern draw-specific centroid.
#   - "Outside the HDR" does not mean outside the population or state space. It
#     denotes activity centers assigned to a core but located outside that
#     core's selected 50% highest-density component.
#   - The complete 50% HDR can contain additional components that are not
#     selected as the western or eastern core. The script reports both total HDR
#     mass and the combined mass retained by the selected pair.
#   - Posterior uncertainty is propagated within the fitted SCR-GAM model by
#     repeating the complete calculation for each retained posterior draw.
#   - Spatial coordinates use ETRS89 / UTM zone 30N (EPSG:25830).
#
# Dependencies:
#   coda, terra, sf
#
# Date: 2026-02-03
# Jose Jimenez
# =============================================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(coda)
  library(terra)
})

# -----------------------------------------------------------------------------
# Files and settings
# -----------------------------------------------------------------------------

model_file <- "C:/Users/Jose_/OneDrive/11 Proyecto Oso/04 output/outBearSCR-GAM.RData"
data_file <- "C:/Users/Jose_/OneDrive/11 Proyecto Oso/05 R code/BearData.RData"
mask_file <- "C:/Users/Jose_/OneDrive/11 Proyecto Oso/05 R code/mymask.RData"
post_dir <- "C:/Users/Jose_/OneDrive/11 Proyecto Oso/05 R code/scr_postprocess"

hdr_level <- 0.50
min_sep_km <- 50
save_results <- FALSE

load(model_file)
load(data_file)
load(mask_file)

cores_draw <- readRDS(file.path(post_dir, "cores_drawwise.rds"))

# -----------------------------------------------------------------------------
# Coerce posterior outputs
# -----------------------------------------------------------------------------

as_sample_matrix <- function(x) {
  if (inherits(x, "mcmc.list") || inherits(x, "mcmc")) return(as.matrix(x))
  if (is.matrix(x) || is.data.frame(x)) return(as.matrix(x))
  stop("Unsupported posterior-sample object.")
}

mat_param <- as_sample_matrix(outNim$samples)
mat_latent <- as_sample_matrix(outNim$samples2)

stopifnot(
  nrow(mat_param) == nrow(mat_latent),
  nrow(cores_draw) > 0L,
  all(cores_draw$draw %in% seq_len(nrow(mat_param))),
  !anyDuplicated(cores_draw$draw)
)

# -----------------------------------------------------------------------------
# Geometry and model inputs
# -----------------------------------------------------------------------------

XG <- data$XG
Elev <- data$Elev
Elev2 <- data$Elev2
Forest <- data$Forest
HumDens <- data$HumDens

habMat <- as.matrix(mymask$habMat)
nx <- nrow(habMat)
ny <- ncol(habMat)

pix <- mymask$pixelWidth
origin <- attr(mymask, "origin")
epsg <- 25830
crs_wkt <- sf::st_crs(epsg)$wkt
cell_area <- pix^2

stopifnot(
  all(dim(habMat) == c(nx, ny)),
  all(dim(XG)[1:2] == c(nx, ny)),
  length(origin) == 2L,
  pix > 0
)

# -----------------------------------------------------------------------------
# Orientation and raster helpers
# -----------------------------------------------------------------------------

orient_mat_for_raster <- function(mat, swap_axes = TRUE, flip_y = TRUE) {
  m <- mat
  if (swap_axes) m <- t(m)
  if (flip_y) m <- m[nrow(m):1, , drop = FALSE]
  m
}

make_rast_from_oriented_mat <- function(mat, origin, pix, crs_wkt) {
  nr <- nrow(mat)
  nc <- ncol(mat)

  r <- terra::rast(
    nrows = nr,
    ncols = nc,
    xmin = origin[1],
    xmax = origin[1] + nc * pix,
    ymin = origin[2],
    ymax = origin[2] + nr * pix
  )

  terra::crs(r) <- crs_wkt
  r[] <- as.vector(t(mat))
  r
}

# -----------------------------------------------------------------------------
# Parameter-column identification
# -----------------------------------------------------------------------------

get_ordered_idx <- function(pattern, x) {
  idx <- grep(pattern, colnames(x))
  if (!length(idx)) stop("No columns matched: ", pattern)

  numbers <- as.integer(gsub("\\D", "", colnames(x)[idx]))
  idx[order(numbers)]
}

idx_beta <- get_ordered_idx("^beta\\[[0-9]+\\]$", mat_param)
idx_b <- get_ordered_idx("^b\\[[0-9]+\\]$", mat_param)

stopifnot(length(idx_beta) >= 13L, length(idx_b) >= 5L)

# -----------------------------------------------------------------------------
# Latent-column identification
# -----------------------------------------------------------------------------

parse_first_index <- function(x) {
  as.integer(sub("^.*\\[\\s*([0-9]+).*$", "\\1", x))
}

get_latent_idx <- function(variable, dimension = NULL) {
  if (is.null(dimension)) {
    pattern <- paste0("^", variable, "\\[\\s*[0-9]+\\s*\\]$")
  } else {
    pattern <- paste0(
      "^", variable, "\\[\\s*[0-9]+\\s*,\\s*",
      dimension, "\\s*\\]$"
    )
  }

  idx <- grep(pattern, colnames(mat_latent))
  if (!length(idx)) stop("No latent columns matched: ", pattern)

  idx[order(parse_first_index(colnames(mat_latent)[idx]))]
}

idx_sx <- get_latent_idx("S", 1)
idx_sy <- get_latent_idx("S", 2)
idx_z <- get_latent_idx("z")

id_sx <- parse_first_index(colnames(mat_latent)[idx_sx])
id_sy <- parse_first_index(colnames(mat_latent)[idx_sy])
id_z <- parse_first_index(colnames(mat_latent)[idx_z])

stopifnot(
  identical(id_sx, id_sy),
  identical(id_sx, id_z),
  length(idx_sx) == length(idx_z)
)

individual_ids <- id_z
M <- length(individual_ids)

# -----------------------------------------------------------------------------
# GAM design matrices
# -----------------------------------------------------------------------------

X1 <- matrix(XG[, , 1:9], nrow = nx * ny, ncol = 9)
X2 <- matrix(XG[, , 10:13], nrow = nx * ny, ncol = 4)

# -----------------------------------------------------------------------------
# Extract the 50% HDR and identify the western and eastern components
# -----------------------------------------------------------------------------

extract_two_components <- function(r_ud, q = 0.50, min_sep_km = 50) {
  ud <- terra::values(r_ud, mat = FALSE)
  xy <- terra::xyFromCell(r_ud, seq_len(terra::ncell(r_ud)))

  valid <- which(is.finite(ud) & ud > 0)
  if (!length(valid)) return(NULL)

  o <- valid[order(ud[valid], decreasing = TRUE)]
  cs <- cumsum(ud[o])

  n_keep <- which(cs >= q)[1]
  if (is.na(n_keep)) n_keep <- length(o)

  hdr_cells <- o[seq_len(n_keep)]

  r_bin <- r_ud
  r_bin[] <- NA_real_
  r_bin[hdr_cells] <- 1

  patches <- try(terra::patches(r_bin, directions = 8), silent = TRUE)
  if (inherits(patches, "try-error")) return(NULL)

  labels <- terra::values(patches, mat = FALSE)
  component_ids <- sort(unique(labels[is.finite(labels)]))

  if (length(component_ids) < 2L) return(NULL)

  components <- lapply(component_ids, function(id) {
    cells <- which(labels == id)
    mass <- sum(ud[cells], na.rm = TRUE)

    if (!is.finite(mass) || mass <= 0) return(NULL)

    data.frame(
      component = id,
      x = weighted.mean(xy[cells, 1], ud[cells]),
      y = weighted.mean(xy[cells, 2], ud[cells]),
      mass = mass,
      ncells = length(cells)
    )
  })

  components <- do.call(rbind, components)
  if (is.null(components) || nrow(components) < 2L) return(NULL)

  distances <- as.matrix(dist(components[, c("x", "y")])) / 1000
  distances[lower.tri(distances, diag = TRUE)] <- NA_real_

  eligible <- which(distances >= min_sep_km, arr.ind = TRUE)
  if (!nrow(eligible)) return(NULL)

  pair_mass <- components$mass[eligible[, 1]] +
               components$mass[eligible[, 2]]

  best <- eligible[which.max(pair_mass), , drop = FALSE]
  selected <- components[c(best[1, 1], best[1, 2]), , drop = FALSE]
  selected <- selected[order(selected$x), , drop = FALSE]
  rownames(selected) <- c("west", "east")

  west_cells <- which(labels == selected["west", "component"])
  east_cells <- which(labels == selected["east", "component"])

  list(
    centers = selected,
    west_cells = west_cells,
    east_cells = east_cells,
    total_hdr_cells = hdr_cells,
    retained_mass = sum(selected$mass),
    hdr_mass = sum(ud[hdr_cells]),
    distance_km = as.numeric(
      dist(selected[, c("x", "y")])
    ) / 1000
  )
}

# -----------------------------------------------------------------------------
# Convert continuous pixel-index coordinates to UTM
# -----------------------------------------------------------------------------
# In the NIMBLE model, S = 1 corresponds to the lower raster boundary.
# Therefore, the inverse conversion is origin + (S - 1) * pixel width.

pixel_to_utm <- function(sx, sy, origin, pix) {
  cbind(
    x = origin[1] + (sx - 1) * pix,
    y = origin[2] + (sy - 1) * pix
  )
}

# -----------------------------------------------------------------------------
# Process one posterior draw
# -----------------------------------------------------------------------------

process_draw <- function(ii) {
  beta_i <- as.numeric(mat_param[ii, idx_beta[1:13]])
  b_i <- as.numeric(mat_param[ii, idx_b[1:5]])

  lp <- X1 %*% beta_i[1:9] + X2 %*% beta_i[10:13]
  linpred <- matrix(lp, nrow = nx, ncol = ny)

  linpred <- linpred +
    b_i[1] * Elev +
    b_i[2] * Elev2 +
    b_i[3] * Forest +
    b_i[4] * HumDens +
    b_i[5] * (Elev * HumDens)

  mu <- exp(linpred)
  mu[!is.finite(mu)] <- 0
  mu[habMat == 0] <- 0

  total <- sum(mu) * cell_area
  if (!is.finite(total) || total <= 0) return(NULL)

  ud <- mu * cell_area / total
  ud_oriented <- orient_mat_for_raster(ud)

  r_ud <- make_rast_from_oriented_mat(
    ud_oriented,
    origin = origin,
    pix = pix,
    crs_wkt = crs_wkt
  )

  hdr <- extract_two_components(
    r_ud,
    q = hdr_level,
    min_sep_km = min_sep_km
  )

  if (is.null(hdr)) return(NULL)

  z <- as.numeric(mat_latent[ii, idx_z])
  sx <- as.numeric(mat_latent[ii, idx_sx])
  sy <- as.numeric(mat_latent[ii, idx_sy])

  included <- which(z > 0.5)

  if (!length(included)) return(NULL)

  coords <- pixel_to_utm(
    sx[included],
    sy[included],
    origin = origin,
    pix = pix
  )

  west_center <- as.numeric(hdr$centers["west", c("x", "y")])
  east_center <- as.numeric(hdr$centers["east", c("x", "y")])

  d_west <- sqrt(
    (coords[, "x"] - west_center[1])^2 +
    (coords[, "y"] - west_center[2])^2
  )

  d_east <- sqrt(
    (coords[, "x"] - east_center[1])^2 +
    (coords[, "y"] - east_center[2])^2
  )

  assigned_core <- ifelse(d_west <= d_east, "west", "east")

  activity_cells <- terra::cellFromXY(r_ud, coords)

  valid_cells <- !is.na(activity_cells)
  inside_west <- valid_cells & activity_cells %in% hdr$west_cells
  inside_east <- valid_cells & activity_cells %in% hdr$east_cells

  inside_assigned_hdr <- ifelse(
    assigned_core == "west",
    inside_west,
    inside_east
  )

  west <- assigned_core == "west"
  east <- assigned_core == "east"

  west_inside <- sum(west & inside_assigned_hdr)
  west_outside <- sum(west & !inside_assigned_hdr)
  east_inside <- sum(east & inside_assigned_hdr)
  east_outside <- sum(east & !inside_assigned_hdr)

  total_n <- length(included)
  total_inside <- west_inside + east_inside
  total_outside <- west_outside + east_outside

  data.frame(
    draw = ii,
    total_n = total_n,
    west_total = sum(west),
    east_total = sum(east),
    west_inside = west_inside,
    west_outside = west_outside,
    east_inside = east_inside,
    east_outside = east_outside,
    total_inside = total_inside,
    total_outside = total_outside,
    pct_outside = 100 * total_outside / total_n,
    west_hdr_mass = hdr$centers["west", "mass"],
    east_hdr_mass = hdr$centers["east", "mass"],
    retained_hdr_mass = hdr$retained_mass,
    full_hdr_mass = hdr$hdr_mass,
    core_distance_km = hdr$distance_km
  )
}

# -----------------------------------------------------------------------------
# Run the post-processing for the same draws used previously
# -----------------------------------------------------------------------------

draw_ids <- as.integer(cores_draw$draw)

message(
  "Processing ", length(draw_ids),
  " posterior draws using fixed 50% HDRs."
)

draw_results <- lapply(draw_ids, function(ii) {
  tryCatch(
    process_draw(ii),
    error = function(e) {
      warning("Draw ", ii, " failed: ", conditionMessage(e))
      NULL
    }
  )
})

success <- !vapply(draw_results, is.null, logical(1))
hdr_abundance_draws <- do.call(rbind, draw_results[success])
rownames(hdr_abundance_draws) <- NULL

message(
  "Successfully processed ", nrow(hdr_abundance_draws),
  " of ", length(draw_ids), " draws."
)

if (!nrow(hdr_abundance_draws)) {
  stop("No draw could be processed.")
}

# -----------------------------------------------------------------------------
# Internal consistency checks
# -----------------------------------------------------------------------------

stopifnot(
  all(
    hdr_abundance_draws$west_inside +
    hdr_abundance_draws$west_outside ==
    hdr_abundance_draws$west_total
  ),
  all(
    hdr_abundance_draws$east_inside +
    hdr_abundance_draws$east_outside ==
    hdr_abundance_draws$east_total
  ),
  all(
    hdr_abundance_draws$west_total +
    hdr_abundance_draws$east_total ==
    hdr_abundance_draws$total_n
  ),
  all(
    hdr_abundance_draws$total_inside +
    hdr_abundance_draws$total_outside ==
    hdr_abundance_draws$total_n
  ),
  all(hdr_abundance_draws$pct_outside >= 0),
  all(hdr_abundance_draws$pct_outside <= 100)
)

# -----------------------------------------------------------------------------
# Posterior summaries
# -----------------------------------------------------------------------------

posterior_summary <- function(x, digits = 0) {
  q <- quantile(
    x,
    probs = c(0.025, 0.975),
    na.rm = TRUE,
    names = FALSE
  )

  data.frame(
    mean = round(mean(x, na.rm = TRUE), digits),
    median = round(median(x, na.rm = TRUE), digits),
    lower_95 = round(q[1], digits),
    upper_95 = round(q[2], digits)
  )
}

variables <- c(
  "west_total",
  "west_inside",
  "west_outside",
  "east_total",
  "east_inside",
  "east_outside",
  "total_n",
  "total_inside",
  "total_outside"
)

count_summary <- do.call(rbind, lapply(variables, function(v) {
  out <- posterior_summary(hdr_abundance_draws[[v]], digits = 0)
  data.frame(quantity = v, out, row.names = NULL)
}))

percentage_summary <- data.frame(
  quantity = "pct_outside",
  posterior_summary(
    hdr_abundance_draws$pct_outside,
    digits = 1
  ),
  row.names = NULL
)

spatial_summary <- do.call(rbind, lapply(
  c(
    "west_hdr_mass",
    "east_hdr_mass",
    "retained_hdr_mass",
    "full_hdr_mass",
    "core_distance_km"
  ),
  function(v) {
    out <- posterior_summary(
      hdr_abundance_draws[[v]],
      digits = if (grepl("mass", v)) 3 else 1
    )
    data.frame(quantity = v, out, row.names = NULL)
  }
))

# -----------------------------------------------------------------------------
# Extract values for the response letter
# -----------------------------------------------------------------------------

get_summary_row <- function(name) {
  count_summary[count_summary$quantity == name, , drop = FALSE]
}

a <- get_summary_row("west_inside")
b <- get_summary_row("west_outside")
c <- get_summary_row("east_inside")
d <- get_summary_row("east_outside")
n_out <- get_summary_row("total_outside")
e <- percentage_summary

response_values <- data.frame(
  placeholder = c(
    "a_west_inside",
    "b_west_outside",
    "c_east_inside",
    "d_east_outside",
    "n_total_outside",
    "e_pct_outside"
  ),
  estimate = c(
    a$mean,
    b$mean,
    c$mean,
    d$mean,
    n_out$mean,
    e$mean
  ),
  lower_95 = c(
    a$lower_95,
    b$lower_95,
    c$lower_95,
    d$lower_95,
    n_out$lower_95,
    e$lower_95
  ),
  upper_95 = c(
    a$upper_95,
    b$upper_95,
    c$upper_95,
    d$upper_95,
    n_out$upper_95,
    e$upper_95
  )
)

# -----------------------------------------------------------------------------
# Print results
# -----------------------------------------------------------------------------

cat("\nPosterior abundance summaries:\n")
print(count_summary, row.names = FALSE)

cat("\nPosterior percentage outside the 50% HDRs:\n")
print(percentage_summary, row.names = FALSE)

cat("\nSpatial checks:\n")
print(spatial_summary, row.names = FALSE)

cat("\nValues for the response letter:\n")
print(response_values, row.names = FALSE)

cat(
  "\nChecks against the reported posterior means:\n",
  "Western assignment: ",
  round(mean(hdr_abundance_draws$west_total), 1), "\n",
  "Eastern assignment: ",
  round(mean(hdr_abundance_draws$east_total), 1), "\n",
  "Total abundance: ",
  round(mean(hdr_abundance_draws$total_n), 1), "\n",
  sep = ""
)

# -----------------------------------------------------------------------------
# Build the response paragraph automatically
# -----------------------------------------------------------------------------

response_paragraph <- sprintf(
  paste0(
    "To make this explicit, we now report how many individuals were located ",
    "inside and outside the 50%% highest-density regions. Of the individuals ",
    "assigned to the western core, %.0f (95%% BCI: %.0f-%.0f) had activity ",
    "centers inside the 50%% HDR and %.0f (%.0f-%.0f) outside it; the ",
    "corresponding estimates for the eastern core were %.0f (%.0f-%.0f) ",
    "and %.0f (%.0f-%.0f), respectively. Overall, %.1f%% (%.1f-%.1f) of ",
    "the population, corresponding to %.0f individuals (%.0f-%.0f), had ",
    "activity centers outside the 50%% HDRs, in the intervening lower-density ",
    "zone or around the periphery of the cores."
  ),
  a$mean, a$lower_95, a$upper_95,
  b$mean, b$lower_95, b$upper_95,
  c$mean, c$lower_95, c$upper_95,
  d$mean, d$lower_95, d$upper_95,
  e$mean, e$lower_95, e$upper_95,
  n_out$mean, n_out$lower_95, n_out$upper_95
)

cat("\nDraft response paragraph:\n\n")
cat(response_paragraph, "\n")

# -----------------------------------------------------------------------------
# Optional saving
# -----------------------------------------------------------------------------

if (save_results) {
  saveRDS(
    hdr_abundance_draws,
    file.path(post_dir, "hdr50_abundance_drawwise.rds")
  )

  saveRDS(
    list(
      draw_results = hdr_abundance_draws,
      count_summary = count_summary,
      percentage_summary = percentage_summary,
      spatial_summary = spatial_summary,
      response_values = response_values,
      response_paragraph = response_paragraph
    ),
    file.path(post_dir, "hdr50_abundance_summary.rds")
  )

  write.csv(
    response_values,
    file.path(post_dir, "hdr50_response_values.csv"),
    row.names = FALSE
  )

  cat("\nResults saved in:", normalizePath(post_dir), "\n")
}