# =============================================================================
# Post-processing of SCR Output (DRAW-wise): Intensity & Core Centers
# =============================================================================
# Purpose:
#   For a set of posterior draws, compute mu (intensity) and UD surfaces,
#   detect the two main cores under a minimum separation, and aggregate
#   draw-wise centers (median, 95% intervals). Also save a background mu map
#   (from posterior means) only for plotting, and a cloud figure of centers.
#
# Inputs expected in the environment:
#   - outNim$samples  : mcmc.list with parameters (beta[1:13], b[1:5])
#   - outNim$samples2 : mcmc.list with latents (S[i,1:2], z[i], SEX[i], group[i]) [not used here]
#   - mymask : list with $habMat [nx x ny], $pixelWidth, attr(., "origin")=c(x0,y0), corner
#   - data : list with
#       * XG [nx x ny x >=13]  (GAM bases; you used 9 + 4)
#       * Elev, Elev2, Forest, HumDens  [nx x ny]
#
# Outputs in 'scr_postprocess/':
#   - mu_spatraster_bg.rds  : SpatRaster of mu (posterior-means; for base map only)
#   - cores_drawwise.rds    : data.frame with west/east centers per draw + p_used + dist_km
#   - cores_summary.rds     : posterior medians & 95% intervals (west/east centers & distance)
#   - mu_centers_cloud.png  : cloud of centers + 95% ellipse + posterior medians over mu base
#   - scr_postprocess_bundle.rds : list bundling all the above + CRS
#
# Dependencies:
#   coda, dplyr, ggplot2, matrixStats, terra, sf, viridis, ggrepel
#
# Notes:
#   - The background mu (from posterior means) is only for plotting context.
#
# Date: 2026-02-01
# José Jiménez
# =============================================================================

load("C:\\Users\\Jose_\\OneDrive\\11 Proyecto Oso\\04 output\\outBearSCR-GAM.RData")

# ---- Libraries --------------------------------------------------------------
suppressPackageStartupMessages({
  library(coda)
  library(dplyr)
  library(ggplot2)
  library(matrixStats)
  library(terra)
  library(sf)
  library(viridis)
  library(ggrepel)
})

# ---- User Output Directory --------------------------------------------------
out_dir <- "scr_postprocess"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---- Load objects -----------------------------------------------------------
#   Expected in the global env:
#     - outNim$samples, outNim$samples2
#     - mymask  (habMat, pixelWidth, origin corner)
#     - data$XG, data$Elev, data$Elev2, data$Forest, data$HumDens
load("C:\\Users\\Jose_\\OneDrive\\11 Proyecto Oso\\05 R code\\BearData.RData")
load("C:\\Users\\Jose_\\OneDrive\\11 Proyecto Oso\\05 R code\\mymask.RData")

XG      <- data$XG
Elev    <- data$Elev
Elev2   <- data$Elev2
Forest  <- data$Forest
HumDens <- data$HumDens

# ---- Coerce MCMC outputs ----------------------------------------------------
outNim$samples  <- as.mcmc.list(mcmc(outNim$samples))
outNim$samples2 <- as.mcmc.list(mcmc(outNim$samples2))  # not used here

mat_param <- as.matrix(outNim$samples)

# ---- Dimensions & geometry --------------------------------------------------
nx <- nrow(mymask$habMat)
ny <- ncol(mymask$habMat)

pix    <- mymask$pixelWidth
origin <- attr(mymask, "origin")     # c(x0, y0) meters (corner)
epsg   <- 25830                      # ETRS89 / UTM 30N (Spain)
crs_wkt <- sf::st_crs(epsg)$wkt
cell_area <- pix * pix

# ---- Orientation helpers ----------------------------------------------------
# Same orientation as make_spatraster_from_matrix(): swap_axes=TRUE, flip_y=TRUE
orient_mat_for_raster <- function(mat, swap_axes = TRUE, flip_y = TRUE) {
  m <- mat
  if (swap_axes) m <- t(m)                         # swap rows <-> cols
  if (flip_y)    m <- m[nrow(m):1, , drop = FALSE] # put North up
  m
}

# Build a SpatRaster that MATCHES the oriented matrix dimensions (nr/nc),
# using the same origin (corner) and pixel size; then assign values in terra cell order.
make_rast_from_oriented_mat <- function(mat_oriented, origin, pix, crs_wkt) {
  nr <- nrow(mat_oriented); nc <- ncol(mat_oriented)
  r  <- terra::rast(nrows = nr, ncols = nc,
                    xmin = origin[1], xmax = origin[1] + nc * pix,
                    ymin = origin[2], ymax = origin[2] + nr * pix)
  terra::crs(r) <- crs_wkt
  # terra cell order expects row-major with x fastest:
  r[] <- as.vector(t(mat_oriented))
  r
}

# ---- Terra template (for CRS/later extent only; not for direct value assignment) ---
r_templ <- terra::rast(nrows = ny, ncols = nx,  # placeholder; sizes will be overwritten per oriented mat
                       xmin = origin[1], xmax = origin[1] + nx*pix,
                       ymin = origin[2], ymax = origin[2] + ny*pix)
terra::crs(r_templ) <- crs_wkt

# ---- Identify parameter columns (beta[1:13], b[1:5]) ------------------------
get_idx <- function(regex) {
  idx <- grep(regex, colnames(mat_param))
  idx[order(as.integer(gsub("\\D", "", colnames(mat_param)[idx])))]
}
idx_beta <- get_idx("^beta\\[[0-9]+\\]$")
idx_b    <- get_idx("^b\\[[0-9]+\\]$")


# ---- Build design matrices --------------------------------------------------
# You used: X1 (first 9 bases), X2 (last 4 bases).
X1 <- matrix(XG[,,1:9],   nrow = nx*ny, ncol = 9)
X2 <- matrix(XG[,,10:13], nrow = nx*ny, ncol = 4)

Elev_v    <- as.vector(Elev)
Elev2_v   <- as.vector(Elev2)
Forest_v  <- as.vector(Forest)
HumDens_v <- as.vector(HumDens)
hab_v     <- as.vector(mymask$habMat > 0)

# =============================================================================
# PART 1: Background mu for plotting (posterior means) - map only
# =============================================================================
get_coef <- function(regex, k) {
  cols <- grep(regex, colnames(mat_param))
  cols <- cols[order(as.integer(gsub("\\D", "", colnames(mat_param)[cols])))]
  cm   <- colMeans(mat_param[, cols, drop = FALSE])
  cm[1:k]
}
beta_hat <- get_coef("^beta\\[[0-9]+\\]$", 13)
b_hat    <- get_coef("^b\\[[0-9]+\\]$",     5)

lp_vec_bg  <- X1 %*% beta_hat[1:9] + X2 %*% beta_hat[10:13]
linpred_bg <- matrix(lp_vec_bg, nrow = nx, ncol = ny)

linpred_bg <- linpred_bg +
  b_hat[1]*Elev +
  b_hat[2]*Elev2 +
  b_hat[3]*Forest +
  b_hat[4]*HumDens +
  b_hat[5]*(Elev * HumDens)

lam_bg <- exp(linpred_bg)
lam_bg[!is.finite(lam_bg)] <- 1e-10
lam_bg[mymask$habMat == 0] <- NA

lam_bg_or <- orient_mat_for_raster(lam_bg, swap_axes = TRUE, flip_y = TRUE)

# >>> Build the raster from the ORIENTED matrix (match nr/nc) <<<
r_spat_bg <- make_rast_from_oriented_mat(lam_bg_or, origin = origin, pix = pix, crs_wkt = crs_wkt)
names(r_spat_bg) <- "mu"
saveRDS(r_spat_bg, file.path(out_dir, "mu_spatraster_bg.rds"))

# =============================================================================
# PART 2: DRAW-wise core detection (no posterior means)
# =============================================================================

# Helper: detect two main cores from a UD raster (cell order safe)
select_two_main_cores_from_ud <- function(r_ud, qs = c(0.50, 0.60, 0.70, 0.80, 0.90),
                                          min_sep_km = 50) {
  vals <- terra::values(r_ud, mat = FALSE)
  xy   <- terra::xyFromCell(r_ud, 1:terra::ncell(r_ud))

  hdr_cells_from_ud <- function(ud, q) {
    o  <- order(ud, decreasing = TRUE)
    cs <- cumsum(ud[o])
    idx <- o[cs <= q]
    if (sum(ud[idx], na.rm = TRUE) < q && length(idx) < length(ud)) {
      idx <- o[1:max(which(cs < q)) + 1]
    }
    sel <- logical(length(ud)); sel[idx] <- TRUE
    sel
  }

  for (q in qs) {
    sel <- hdr_cells_from_ud(vals, q)
    if (!any(sel, na.rm = TRUE)) next

    r_bin <- r_ud
    r_bin[] <- ifelse(sel, 1, NA)
    cl <- try(terra::patches(r_bin, directions = 8), silent = TRUE)
    if (inherits(cl, "try-error")) next

    labs <- cl[]
    ids <- na.omit(unique(labs)); ids <- ids[is.finite(ids)]
    if (length(ids) < 2) next

    comp <- lapply(ids, function(id) {
      cs  <- which(labs == id)
      w   <- vals[cs]
      sw  <- sum(w, na.rm = TRUE)
      if (!is.finite(sw) || sw <= 0) return(NULL)
      cx  <- sum(xy[cs,1] * w, na.rm = TRUE) / sw
      cy  <- sum(xy[cs,2] * w, na.rm = TRUE) / sw
      data.frame(comp = id, x = cx, y = cy, mass = sw)
    })
    df <- do.call(rbind, comp)
    if (is.null(df) || nrow(df) < 2) next

    d  <- as.matrix(stats::dist(df[, c("x","y")])) / 1000
    d[lower.tri(d, diag = TRUE)] <- NA

    which_ok <- which(d >= min_sep_km, arr.ind = TRUE)
    if (nrow(which_ok) == 0) next

    # Pair maximizing total mass
    score <- df$mass[which_ok[,1]] + df$mass[which_ok[,2]]
    best  <- which_ok[which.max(score), , drop = FALSE]
    idx   <- c(best[1,1], best[1,2])
    centers <- df[idx, , drop = FALSE]
    centers <- centers[order(centers$x), , drop = FALSE]  # west-east by X
    rownames(centers) <- c("west", "east")

    dist_km <- as.numeric(stats::dist(centers[, c("x","y")])) / 1000

    return(list(centers = centers, used_thr = q, dist_km = dist_km))
  }

  return(NULL)
}

# Draw control: thin to a reasonable number
n_all <- nrow(mat_param)
n_target <- 5000  # you can change if needed
sel <- if (n_all <= n_target) seq_len(n_all) else unique(round(seq(1, n_all, length.out = n_target)))

res_list <- vector("list", length(sel))
ok <- 0L
message("Evaluating ", length(sel), " draws for core detection (draw-wise).")

for (i in seq_along(sel)) {
  ii <- sel[i]
  beta_i <- as.numeric(mat_param[ii, idx_beta])
  b_i    <- as.numeric(mat_param[ii, idx_b])

  # Linear predictor (vector) and matrix
  lp_vec  <- X1 %*% beta_i[1:9] + X2 %*% beta_i[10:13]
  linpred <- matrix(lp_vec, nrow = nx, ncol = ny)

  # Add fixed effects
  linpred <- linpred +
    b_i[1]*Elev +
    b_i[2]*Elev2 +
    b_i[3]*Forest +
    b_i[4]*HumDens +
    b_i[5]*(Elev * HumDens)

  mu_mat <- exp(linpred)
  mu_mat[!is.finite(mu_mat)] <- 0
  mu_mat[mymask$habMat == 0] <- 0

  # UD mass per cell (sums to 1 over habitat)
  tot <- sum(mu_mat, na.rm = TRUE) * cell_area
  if (!is.finite(tot) || tot <= 0) next
  ud_mat <- (mu_mat * cell_area) / tot

  ud_or <- orient_mat_for_raster(ud_mat, swap_axes = TRUE, flip_y = TRUE)

  # >>> Build raster from oriented matrix (match nr/nc) <<<
  r_ud <- make_rast_from_oriented_mat(ud_or, origin = origin, pix = pix, crs_wkt = crs_wkt)

  # Find two main cores with p-isopleth fallbacks and min separation
  core_res <- select_two_main_cores_from_ud(
    r_ud,
    qs = c(0.50, 0.60, 0.70, 0.80, 0.90),
    min_sep_km = 50
  )
  if (is.null(core_res)) next

  res_list[[i]] <- data.frame(
    draw   = ii,
    p_used = core_res$used_thr,
    west_x = core_res$centers["west","x"],
    west_y = core_res$centers["west","y"],
    east_x = core_res$centers["east","x"],
    east_y = core_res$centers["east","y"],
    dist_km= core_res$dist_km,
    stringsAsFactors = FALSE
  )
  ok <- ok + 1L
}
res_list <- res_list[!vapply(res_list, is.null, logical(1))]

cores_draw <- dplyr::bind_rows(res_list)
saveRDS(cores_draw, file.path(out_dir, "cores_drawwise.rds"))
message("Draws with two cores: ", nrow(cores_draw), " of ", length(sel))

# ---- Posterior summary of centers & distance --------------------------------
qfun <- function(v) stats::quantile(v, probs = c(0.5, 0.025, 0.975), na.rm = TRUE)
summ <- data.frame(
  param = c("west_x","west_y","east_x","east_y","dist_km"),
  t(sapply(cores_draw[, c("west_x","west_y","east_x","east_y","dist_km")], qfun))
)
colnames(summ)[2:4] <- c("median","q2.5","q97.5")
saveRDS(summ, file.path(out_dir, "cores_summary.rds"))

# =============================================================================
# PART 3: Plotting - mu background + draw-wise centers cloud + medians
# =============================================================================

# Prepare centers data
west_df <- data.frame(draw = cores_draw$draw, core = "west", x = cores_draw$west_x, y = cores_draw$west_y)
east_df <- data.frame(draw = cores_draw$draw, core = "east", x = cores_draw$east_x, y = cores_draw$east_y)
centers_long <- rbind(west_df, east_df)

west_med <- data.frame(x = summ$median[summ$param=="west_x"],
                       y = summ$median[summ$param=="west_y"],
                       core = "west")
east_med <- data.frame(x = summ$median[summ$param=="east_x"],
                       y = summ$median[summ$param=="east_y"],
                       core = "east")
med_pts  <- rbind(west_med, east_med)

# Base raster to data.frame
df_m <- as.data.frame(r_spat_bg, xy = TRUE)
names(df_m) <- c("x","y","mu")

# Provinces (optional; same CRS as raster)
prov <- sf::st_read("C:/Users/Jose_/OneDrive/11 Proyecto Oso/01 data/GIS/Provincias.shp", quiet = TRUE)
prov <- sf::st_transform(prov, sf::st_crs(r_spat_bg))  # EPSG:25830


ex <- terra::ext(r_spat_bg)

p_cloud <- ggplot() +
  geom_raster(data = df_m, aes(x = x, y = y, fill = mu)) +
  scale_fill_viridis(option = "magma", direction = -1, name = expression(mu)) +
  geom_sf(data = prov, fill = NA, color = "black", linewidth = 0.4) +
  coord_sf(crs = sf::st_crs(r_spat_bg),
           xlim = c(ex[1], ex[2]), ylim = c(ex[3], ex[4]),
           expand = FALSE, datum = NA) +
  # geom_point(data = centers_long, aes(x = x, y = y, color = core),
             # alpha = 0.18, size = 0.8, show.legend = TRUE) +
  stat_ellipse(data = centers_long, aes(x = x, y = y, color = core),
               type = "norm", level = 0.95, linewidth = 0.8, show.legend = FALSE) +
  geom_point(data = med_pts, aes(x = x, y = y, color = core),
             shape = 21, fill = "white", size = 3, stroke = 0.3) +
  ggrepel::geom_label_repel(data = med_pts, aes(x = x, y = y, label = core, color = core),
                            size = 3, min.segment.length = 0, show.legend = FALSE) +
  labs(
    title = "Core centers across posterior draws (draw-wise HDR)",
    subtitle = bquote("Background = " * mu * " from posterior means (for map only); Ellipse = 95%"),
    x = "UTM X", 
    y = "UTM Y", 
    color = "Core"
  ) +
  theme_minimal(base_size = 12)

ggsave(file.path(out_dir, "mu_centers_cloud.png"), p_cloud, width = 8, height = 6, dpi = 600)

# ---- Bundle & final message -------------------------------------------------
bundle <- list(
  mu_spatraster_bg = r_spat_bg,
  cores_drawwise   = cores_draw,
  cores_summary    = summ,
  crs_wkt          = crs_wkt,
  plot_cloud       = p_cloud
)
saveRDS(bundle, file.path(out_dir, "scr_postprocess_bundle.rds"))

message("Saved to '", normalizePath(out_dir), "':",
        "\n - mu_spatraster_bg.rds",
        "\n - cores_drawwise.rds",
        "\n - cores_summary.rds",
        "\n - mu_centers_cloud.png",
        "\n - scr_postprocess_bundle.rds")
