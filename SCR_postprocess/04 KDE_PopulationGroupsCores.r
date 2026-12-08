# =============================================================================
# Kernel Density of Activity Centers by Sex × Group × Core
# =============================================================================
# Purpose:
#   Build draw-balanced kernel density estimates (KDE) of individual activity
#   centers, stratified by sex × σ group × nearest core (West/East),
#   ensuring equal posterior contribution per draw within each stratum. From the
#   KDE surface, derive 95% filled probability volumes and 50% core outlines,
#   export polygons and areas, and compose a two-panel figure (one per group).
#
#   Robustness features:
#     - Handles unbalanced alive counts across draws via per-draw weights.
#     - Loads West/East centers from multiple sources (per-draw medians,
#       cores_summary.rds, bundle) and enforces West→East ordering by x.
#     - Projects optional context layers to the mu raster CRS.
#
# Inputs expected (in environment / disk):
#   - post_by_draw : list of per-draw data.frames with at least:
#       * x_m, y_m (meters; AC coordinates), sex ∈ {female,male}, group ∈ {1,2}
#   - mu_spatraster_bg.rds (or mu_spatraster.rds): SpatRaster providing extent/CRS
#   - cores_drawwise.rds (optional): per-draw centers (west_x/y, east_x/y)
#   - cores_summary.rds or scr_postprocess_bundle.rds (fallback): centers summary
#   - Provinces shapefile (optional): path set in 'path_prov_shp' for context
#
# Outputs in 'scr_postprocess/':
#   - Figure4_plus_KDE_with_cores.png : two-panel figure (one per σ group)
#   - Figure4_plus_KDE_with_cores.rds : ggplot object of the figure
#   - Figure4_plus_KDE_polygons.gpkg  : sf polygons for 95% (filled) and 50% (outline)
#   - Figure4_plus_KDE_areas.csv      : table of polygon areas (km^2) per stratum
#   - Figure4_plus_KDE_grid.rds       : KDE evaluation grid (x,y,z, sex, group, core)
#
# Method summary:
#   1) Sample up to 'max_draws' draws; within each stratum (sex×group×core),
#      assign weights so each draw contributes equally (use_draw_weights=TRUE).
#   2) Run 2D KDE (ks::kde) on x_m/y_m with robust bandwidth and stability jitter.
#   3) Convert density to probability mass; extract HDR bands with isoband:
#        - 95% polygons filled; 50% polygons outlined.
#   4) Compute polygon areas (km^2), export polygons (GPKG) and areas (CSV).
#   5) Plot: context points (alpha), 95% fills, 50% outlines, core centers, labels.
#
# User controls:
#   - seed_kde            : RNG seed for reproducibility
#   - max_draws           : maximum posterior draws to include
#   - use_draw_weights    : equal mass per draw within stratum (recommended TRUE)
#   - gridsize_xy         : KDE grid resolution (higher → smoother but slower)
#   - min_pts_per_stratum : minimum points required to run KDE per stratum
#   - epsg_code           : target EPSG (default 25830; ETRS89 / UTM 30N)
#   - path_prov_shp       : optional provinces layer for map context (projected)
#
# Dependencies:
#   dplyr, ggplot2, terra, sf, ks, isoband, patchwork
#   # (tidyterra optional for geom_spatvector)
#
# Notes:
#   - Strata are defined post hoc by nearest core computed from West/East centers.
#   - Per-draw centers, if available, are only used here to derive robust
#     medians; plotting uses the median West/East centers across draws.
#
# Date: 2026-02-03
# José Jiménez
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(terra)
  library(sf)
  library(ks)        # KDE
  library(isoband)   # filled contour polygons
  library(patchwork) # multi-panel
  # library(tidyterra) # optional for geom_spatvector; not strictly required
})

# ---------------------------- User options -----------------------------------
in_dir              <- "scr_postprocess"
out_dir             <- "scr_postprocess"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

seed_kde            <- 123           # reproducibility
max_draws           <- 50            # how many posterior draws to sample (if available)
use_draw_weights    <- TRUE          # TRUE: equal mass per draw within each stratum
gridsize_xy         <- c(220, 220)   # KDE grid (increase for smoother; slower)
min_pts_per_stratum <- 10            # skip if fewer than this many points in a stratum
epsg_code           <- 25830         # ETRS89 / UTM 30N (Spain)
path_prov_shp       <- NULL          # e.g., "C:/.../GIS/Provincias.shp" or NULL to skip

# Labels and colors
group_names         <- c("1" = "Low σ", "2" = "High σ")
sex_colors          <- c("female" = "#1f77b4", "male" = "#d95f02")

# ------------------------------- Preconditions -------------------------------
stopifnot(exists("post_by_draw"),
          is.list(post_by_draw),
          length(post_by_draw) > 0)

# Name draws if unnamed
if (is.null(names(post_by_draw))) {
  names(post_by_draw) <- seq_along(post_by_draw)
}

# mu raster (for geometry/CRS/extent)
r_path_try <- file.path(in_dir, "mu_spatraster_bg.rds")
if (!file.exists(r_path_try)) r_path_try <- file.path(in_dir, "mu_spatraster.rds")
if (!file.exists(r_path_try)) stop("No mu raster found (mu_spatraster_bg.rds or mu_spatraster.rds).")
r_spat <- readRDS(r_path_try)
stopifnot(inherits(r_spat, "SpatRaster"))

epsg    <- epsg_code
crs_wkt <- sf::st_crs(epsg)$wkt
ex      <- terra::ext(r_spat)
xmin    <- ex[1]; xmax <- ex[2]; ymin <- ex[3]; ymax <- ex[4]

# Optional provinces layer
prov <- NULL
# Optional provinces shapefile (set to NULL to skip)
path_prov_shp <- "C:/.../GIS/Provincias.shp"
if (!is.null(path_prov_shp) && file.exists(path_prov_shp)) {
  prov <- tryCatch(terra::vect(path_prov_shp), error = function(e) NULL)
  if (!is.null(prov)) {
    prov <- tryCatch(terra::project(prov, crs_wkt), error = function(e) NULL)
  }
}

# ------------------------- Robust centers loader (West/East) ------------------
# Tries: cores_drawwise.rds  -> medians by column
#        cores_summary.rds    -> parse long table with param, median, ...
#        scr_postprocess_bundle.rds -> extract $cores_summary
load_centers_WE <- function(in_dir) {
  # 1) Per-draw centers (preferred)
  pd_path <- file.path(in_dir, "cores_drawwise.rds")
  if (file.exists(pd_path)) {
    cd <- readRDS(pd_path)
    need <- c("west_x","west_y","east_x","east_y")
    if (all(need %in% names(cd))) {
      cx_w <- stats::median(cd$west_x, na.rm = TRUE)
      cy_w <- stats::median(cd$west_y, na.rm = TRUE)
      cx_e <- stats::median(cd$east_x, na.rm = TRUE)
      cy_e <- stats::median(cd$east_y, na.rm = TRUE)
      cm <- data.frame(x = c(cx_w, cx_e), y = c(cy_w, cy_e))
      # enforce West->East by x
      ord <- order(cm$x)
      cm  <- cm[ord, , drop = FALSE]
      rownames(cm) <- c("west","east")
      return(cm)
    }
  }

  # 2) cores_summary.rds (long table with param, median, ...)
  sm_path <- file.path(in_dir, "cores_summary.rds")
  if (file.exists(sm_path)) {
    sm <- readRDS(sm_path)

    if (is.data.frame(sm) && all(c("x","y") %in% names(sm)) && nrow(sm) >= 2) {
      cm <- sm[order(sm$x), , drop = FALSE]
      cm <- cm[1:2, , drop = FALSE]
      rownames(cm) <- c("west","east")
      return(cm)
    }

    if (is.data.frame(sm) && all(c("param","median") %in% names(sm))) {
      # expected params: west_x, west_y, east_x, east_y
      get_med <- function(pat) {
        v <- sm$median[match(pat, sm$param)]
        if (length(v) == 0 || !is.finite(v)) NA_real_ else as.numeric(v)
      }
      cx_w <- get_med("west_x"); cy_w <- get_med("west_y")
      cx_e <- get_med("east_x");  cy_e <- get_med("east_y")
      if (any(!is.finite(c(cx_w, cy_w, cx_e, cy_e)))) {
        stop("cores_summary.rds found, but required params {west_x,west_y,east_x,east_y} are missing.")
      }
      cm <- data.frame(x = c(cx_w, cx_e), y = c(cy_w, cy_e))
      ord <- order(cm$x)
      cm  <- cm[ord, , drop = FALSE]
      rownames(cm) <- c("west","east")
      return(cm)
    }

    if (is.list(sm) && !is.null(sm$cores_summary)) {
      cs <- sm$cores_summary
      if (is.data.frame(cs) && all(c("param","median") %in% names(cs))) {
        cx_w <- cs$median[match("west_x", cs$param)]
        cy_w <- cs$median[match("west_y", cs$param)]
        cx_e <- cs$median[match("east_x", cs$param)]
        cy_e <- cs$median[match("east_y", cs$param)]
        if (any(!is.finite(c(cx_w, cy_w, cx_e, cy_e)))) {
          stop("scr_postprocess_bundle$cores_summary present, but missing west/east x,y.")
        }
        cm <- data.frame(x = c(cx_w, cx_e), y = c(cy_w, cy_e))
        ord <- order(cm$x)
        cm  <- cm[ord, , drop = FALSE]
        rownames(cm) <- c("west","east")
        return(cm)
      }
    }
  }

  # 3) As a last resort, try the bundle file directly
  bundle_path <- file.path(in_dir, "scr_postprocess_bundle.rds")
  if (file.exists(bundle_path)) {
    bd <- readRDS(bundle_path)
    if (is.list(bd) && !is.null(bd$cores_summary)) {
      cs <- bd$cores_summary
      if (is.data.frame(cs) && all(c("param","median") %in% names(cs))) {
        cx_w <- cs$median[match("west_x", cs$param)]
        cy_w <- cs$median[match("west_y", cs$param)]
        cx_e <- cs$median[match("east_x", cs$param)]
        cy_e <- cs$median[match("east_y", cs$param)]
        if (any(!is.finite(c(cx_w, cy_w, cx_e, cy_e)))) {
          stop("Bundle has cores_summary but missing required medians.")
        }
        cm <- data.frame(x = c(cx_w, cx_e), y = c(cy_w, cy_e))
        ord <- order(cm$x)
        cm  <- cm[ord, , drop = FALSE]
        rownames(cm) <- c("west","east")
        return(cm)
      }
    }
  }

  stop("Could not load centers: neither cores_drawwise.rds nor a parseable cores_summary.rds was found.")
}

# ---- call the loader
centers_m <- load_centers_WE(in_dir)
stopifnot(is.data.frame(centers_m), all(c("x","y") %in% names(centers_m)), nrow(centers_m) >= 2)


# --------------------------- Build a points data frame ------------------------
classify_core <- function(x, y, centers_df) {
  dW <- sqrt((x - centers_df$x[1])^2 + (y - centers_df$y[1])^2)
  dE <- sqrt((x - centers_df$x[2])^2 + (y - centers_df$y[2])^2)
  factor(ifelse(dW <= dE, "West", "East"), levels = c("West","East"))
}

# Build KDE input (draw-balanced weights per stratum) -------------------------
set.seed(seed_kde)
n_take   <- min(max_draws, length(post_by_draw))
draw_ids <- sample(names(post_by_draw), size = n_take, replace = FALSE)

kde_df <- dplyr::bind_rows(lapply(draw_ids, function(dr) {
  dd <- post_by_draw[[dr]]
  if (!is.data.frame(dd) || !all(c("sex","group","x_m","y_m") %in% names(dd))) return(NULL)

  dd <- dd |>
    dplyr::filter(is.finite(x_m), is.finite(y_m)) |>
    dplyr::mutate(
      sex   = factor(as.character(sex), levels = c("female","male")),
      group = factor(as.character(group)),
      core  = classify_core(x_m, y_m, centers_m),
      draw  = dr
    )

  if (use_draw_weights) {
    # Equal mass per draw within each stratum: w = 1 / n_points_draw_stratum
    dd <- dd |>
      dplyr::mutate(w = 1 / dplyr::n(), .by = c(draw, sex, group, core))
  } else {
    dd <- dd |>
      dplyr::mutate(w = 1.0)
  }

  dd |>
    dplyr::select(draw, sex, group, core, x_m, y_m, w)
}))

stopifnot(!is.null(kde_df), nrow(kde_df) >= 10)

# Normalize factors (unchanged)
kde_df$sex <- factor(kde_df$sex, levels = c("female","male"))
if (all(c("1","2") %in% unique(as.character(kde_df$group)))) {
  kde_df$group <- factor(as.character(kde_df$group), levels = c("1","2"))
} else {
  kde_df$group <- factor(as.character(kde_df$group), levels = unique(as.character(kde_df$group)))
}
kde_df$core <- factor(kde_df$core, levels = c("West","East"))
if (is.null(kde_df) || nrow(kde_df) < 10) {
  stop("Not enough points to compute KDE — check post_by_draw contents.")
}

# ----------------------------- Robust KDE helper ------------------------------
# ks::kde accepts weights as frequencies; we re-scale to sum == n for stability.
compute_kde <- function(df_sub, gridsize = c(200,200)) {
  XY <- as.matrix(df_sub[, c("x_m","y_m")])
  w  <- df_sub$w
  n  <- nrow(df_sub)
  if (n < min_pts_per_stratum) return(NULL)

  wsum <- sum(w)
  if (!is.finite(wsum) || wsum <= 0) return(NULL)
  w <- (w / wsum) * n  # make weights sum to n (effective frequencies)

  # Tiny jitter to avoid singular covariance if axis is nearly constant
  jitter_if_needed <- function(v) {
    sdv <- stats::sd(v, na.rm = TRUE)
    if (!is.finite(sdv) || sdv == 0) {
      rng <- diff(range(v, na.rm = TRUE))
      eps <- if (is.finite(rng) && rng > 0) rng * 1e-6 else 1e-6
      return(v + rnorm(length(v), 0, eps))
    }
    v
  }
  XY[,1] <- jitter_if_needed(XY[,1])
  XY[,2] <- jitter_if_needed(XY[,2])

  # Robust Scott bandwidth (diagonal): h ~ n^{-1/6} * scale
  rob_scale <- function(v) {
    s <- stats::IQR(v, na.rm = TRUE)
    if (!is.finite(s) || s == 0) s <- stats::sd(v, na.rm = TRUE)
    if (!is.finite(s) || s == 0) s <- 1.0
    s
  }
  n_eff <- sum(w); if (!is.finite(n_eff) || n_eff <= 1) n_eff <- n
  sx <- rob_scale(XY[,1]); sy <- rob_scale(XY[,2])
  hx <- sx * n_eff^(-1/6); hy <- sy * n_eff^(-1/6)
  hx <- max(hx, 1e-6 * max(1, abs(median(XY[,1]))))
  hy <- max(hy, 1e-6 * max(1, abs(median(XY[,2]))))
  H_use <- diag(c(hx^2, hy^2))

  kde_res <- try(ks::kde(x = XY, w = w, H = H_use, gridsize = gridsize), silent = TRUE)
  if (inherits(kde_res, "try-error")) {
    H_use2 <- H_use * 1.5
    kde_res <- try(ks::kde(x = XY, w = w, H = H_use2, gridsize = gridsize), silent = TRUE)
    if (inherits(kde_res, "try-error")) return(NULL)
  }

  xs <- kde_res$eval.points[[1]]
  ys <- kde_res$eval.points[[2]]
  est <- as.vector(kde_res$estimate)
  if (!any(is.finite(est))) return(NULL)

  expand.grid(x = xs, y = ys) |>
    dplyr::mutate(
      z     = est,
      sex   = df_sub$sex[1],
      group = df_sub$group[1],
      core  = df_sub$core[1]
    )
}

# ---------------- Convert density to probability mass & extract 95%/50% HDR ----
contours_prob <- function(df, probs = c(0.95, 0.50)) {
  xs <- sort(unique(df$x)); ys <- sort(unique(df$y))
  if (length(xs) < 3 || length(ys) < 3) return(list())

  dx <- mean(diff(xs)); dy <- mean(diff(ys))
  area_cell  <- dx * dy
  total_mass <- sum(df$z, na.rm = TRUE) * area_cell
  if (!is.finite(total_mass) || total_mass <= 0) return(list())

  df$p   <- df$z / total_mass
  df     <- df[order(df$p, decreasing = TRUE), ]
  df$cum <- cumsum(df$p * area_cell)

  # Rebuild p grid
  eg <- expand.grid(x = xs, y = ys)
  m  <- merge(eg, df[, c("x","y","p")], by = c("x","y"), all.x = TRUE)
  mat <- matrix(NA_real_, nrow = length(ys), ncol = length(xs))
  mat[cbind(match(m$y, ys), match(m$x, xs))] <- m$p

  out  <- list()
  maxp <- max(m$p, na.rm = TRUE)

  for (pr in probs) {
    thr_idx <- which.max(df$cum >= pr)
    if (!is.finite(thr_idx) || thr_idx == 0) next
    thr <- df$p[thr_idx]
    if (!is.finite(thr)) next

    bands <- isoband::isobands(xs, ys, mat, levels_low = thr, levels_high = maxp)
    if (length(bands) > 0) {
      poly <- isoband::iso_to_sfg(bands)
      out[[as.character(pr)]] <- sf::st_as_sf(sf::st_sfc(poly, crs = sf::st_crs(epsg)))
    }
  }
  out
}

# ------------------ Compute KDE by group × core × sex -------------------------
kde_list <- list()
groups_avail <- levels(kde_df$group)
cores_avail  <- levels(kde_df$core)
sex_avail    <- levels(kde_df$sex)

for (g in groups_avail) {
  for (cname in cores_avail) {
    for (s in sex_avail) {
      sub <- kde_df |> dplyr::filter(group == g, core == cname, sex == s)
      if (nrow(sub) < min_pts_per_stratum) {
        message(sprintf("Skip KDE: group=%s core=%s sex=%s; n=%d < %d",
                        as.character(g), as.character(cname), as.character(s),
                        nrow(sub), min_pts_per_stratum))
        next
      }
      df_kde <- compute_kde(sub, gridsize = gridsize_xy)
      if (is.null(df_kde)) {
        message(sprintf("KDE failed: group=%s core=%s sex=%s", as.character(g), as.character(cname), as.character(s)))
        next
      }
      kde_list[[paste0("g", g, "_c", cname, "_s", s)]] <- df_kde
      message(sprintf("KDE OK: group=%s core=%s sex=%s (n=%d)", as.character(g), as.character(cname), as.character(s), nrow(sub)))
    }
  }
}
stopifnot(length(kde_list) > 0)
kde_all <- dplyr::bind_rows(kde_list)

# ------------------------ Extract polygons and compute areas -------------------
# For each stratum, extract 95% and 50% polygons and compute area (km^2)
poly_records <- list()

for (g in groups_avail) {
  for (cname in cores_avail) {
    for (s in sex_avail) {
      d <- kde_all |> dplyr::filter(group == g, core == cname, sex == s)
      if (nrow(d) == 0) next
      pb <- contours_prob(d, probs = c(0.95, 0.50))
      p95 <- pb[["0.95"]]; p50 <- pb[["0.5"]]
      if (!is.null(p95)) {
        p95$sex   <- s; p95$group <- g; p95$core <- cname; p95$level <- "p95"
        poly_records[[length(poly_records)+1]] <- p95
      }
      if (!is.null(p50)) {
        p50$sex   <- s; p50$group <- g; p50$core <- cname; p50$level <- "p50"
        poly_records[[length(poly_records)+1]] <- p50
      }
    }
  }
}

if (length(poly_records) == 0) stop("No polygons could be produced.")
polys_sf <- do.call(rbind, poly_records)
polys_sf <- sf::st_make_valid(polys_sf)

# Areas (km^2)
polys_sf <- sf::st_make_valid(polys_sf)
if (any(sf::st_is_empty(polys_sf))) {
  polys_sf <- polys_sf[!sf::st_is_empty(polys_sf), ]
}

areas_vec_km2 <- as.numeric(sf::st_area(polys_sf)) / 1e6

areas_tbl <- polys_sf |>
  dplyr::mutate(area_km2 = areas_vec_km2) |>
  sf::st_drop_geometry() |>
  dplyr::as_tibble() |>
  dplyr::select(sex, group, core, level, area_km2)

# Save polygons and areas
sf::st_write(polys_sf, file.path(out_dir, "Figure4_KDE_polygons.gpkg"), delete_dsn = TRUE, quiet = TRUE)
write.csv(areas_tbl, file.path(out_dir, "Figure4_KDE_areas.csv"), row.names = FALSE)

# ------------------------------- Build panels ---------------------------------
theme_f <- theme_minimal(base_size = 12) +
  theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 0.4),
        strip.text    = element_text(size = 13, face = "bold"))

sex_labels  <- c("female" = "Female", "male" = "Male")
cores_df    <- data.frame(core = c("Core West","Core East"),
                          x = centers_m$x, y = centers_m$y)

plot_one_group <- function(gid) {
  d  <- kde_all |> dplyr::filter(group == gid)
  # Polygons for this group
  p95_f_W <- subset(polys_sf, group==gid & core=="West" & sex=="female" & level=="p95")
  p95_f_E <- subset(polys_sf, group==gid & core=="East" & sex=="female" & level=="p95")
  p95_m_W <- subset(polys_sf, group==gid & core=="West" & sex=="male"   & level=="p95")
  p95_m_E <- subset(polys_sf, group==gid & core=="East" & sex=="male"   & level=="p95")
  p50_f_W <- subset(polys_sf, group==gid & core=="West" & sex=="female" & level=="p50")
  p50_f_E <- subset(polys_sf, group==gid & core=="East" & sex=="female" & level=="p50")
  p50_m_W <- subset(polys_sf, group==gid & core=="West" & sex=="male"   & level=="p50")
  p50_m_E <- subset(polys_sf, group==gid & core=="East" & sex=="male"   & level=="p50")

  title_lab <- if (!is.null(group_names[as.character(gid)])) {
    group_names[as.character(gid)]
  } else paste("Group", as.character(gid))

  ggplot() +
    # context points of this group (both cores), colored by sex
    geom_point(
      data = kde_df |> dplyr::filter(group == gid),
      aes(x = x_m, y = y_m, color = sex),
      alpha = 0.05, size = 0.6
    ) +
    # optional provinces
    { if (!is.null(prov)) geom_sf(data = sf::st_as_sf(prov), color = "black", fill = NA, linewidth = 0.3, inherit.aes = FALSE) } +
    # 95% fills
    { if (nrow(p95_f_W) > 0) geom_sf(data = p95_f_W, fill = scales::alpha(sex_colors["female"], 0.13), color = NA, inherit.aes = FALSE) } +
    { if (nrow(p95_f_E) > 0) geom_sf(data = p95_f_E, fill = scales::alpha(sex_colors["female"], 0.13), color = NA, inherit.aes = FALSE) } +
    { if (nrow(p95_m_W) > 0) geom_sf(data = p95_m_W, fill = scales::alpha(sex_colors["male"],   0.13), color = NA, inherit.aes = FALSE) } +
    { if (nrow(p95_m_E) > 0) geom_sf(data = p95_m_E, fill = scales::alpha(sex_colors["male"],   0.13), color = NA, inherit.aes = FALSE) } +
    # 50% outlines
    { if (nrow(p50_f_W) > 0) geom_sf(data = p50_f_W, fill = NA, color = sex_colors["female"], linewidth = 1.0, inherit.aes = FALSE) } +
    { if (nrow(p50_f_E) > 0) geom_sf(data = p50_f_E, fill = NA, color = sex_colors["female"], linewidth = 1.0, inherit.aes = FALSE, linetype = 1) } +
    { if (nrow(p50_m_W) > 0) geom_sf(data = p50_m_W, fill = NA, color = sex_colors["male"],   linewidth = 1.0, inherit.aes = FALSE) } +
    { if (nrow(p50_m_E) > 0) geom_sf(data = p50_m_E, fill = NA, color = sex_colors["male"],   linewidth = 1.0, inherit.aes = FALSE, linetype = 1) } +
    # core centers
    geom_point(data = cores_df, aes(x = x, y = y), shape = 21, fill = "yellow", color = "black", size = 3.5, stroke = 0.6) +
    geom_text(data = cores_df, aes(x = x, y = y, label = core), nudge_y = 2000, size = 4, fontface = "bold") +
    # scales/legend
    scale_color_manual(values = sex_colors, name = "Sex", labels = c("Female","Male")) +
    guides(color = guide_legend(override.aes = list(alpha = 1, size = 2.5))) +
    coord_sf(crs = sf::st_crs(epsg), xlim = c(xmin, xmax), ylim = c(ymin, ymax), expand = FALSE) +
    labs(title = title_lab, x = "UTM X (m)", y = "UTM Y (m)") +
    theme_f +
    theme(
      legend.position      = c(0.85, 0.275),
      legend.justification = c(0, 1),
      legend.background    = element_blank(),
      legend.box.background= element_blank(),
      legend.title         = element_text(size = 11, face = "bold"),
      legend.text          = element_text(size = 10)
    ) +
    annotate("text",
             x = xmin + 0.02*(xmax-xmin), y = ymax - 0.02*(ymax-ymin),
             label = "Solid = 50%\nFill = 95%", size = 3.2, alpha = 0.9,
             hjust = 0, vjust = 1)
}

panels <- lapply(groups_avail, plot_one_group)
panels <- panels[!sapply(panels, is.null)]
stopifnot(length(panels) > 0)

figure4_plus <- if (length(panels) >= 2) panels[[1]] / panels[[2]] else panels[[1]]


library(Cairo)
cairo_pdf("figure4_plus.pdf", width = 7, height = 9)
figure4_plus <- figure4_plus +
  patchwork::plot_annotation(
    title = "Kernel density of activity centers\nby sex and σ group (per core)",
    theme = theme(plot.title = element_text(size = 14, face = "bold", hjust = 0.5))
  )
dev.off()

# Save the ggplot object and tibbles for downstream use
saveRDS(figure4_plus, file.path(out_dir, "Figure4_plus_KDE_with_cores.rds"))
saveRDS(kde_all,        file.path(out_dir, "Figure4_plus_KDE_grid.rds"))
saveRDS(areas_tbl,      file.path(out_dir, "Figure4_plus_KDE_areas_tbl.rds"))

message("Figure 4 KDE (by-draw) completed. Outputs in: ", normalizePath(out_dir))