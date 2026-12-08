# =============================================================================
# Post-processing of SCR Output (2): Nearest-core distances (by draw, aligned)
# =============================================================================
# Purpose:
#   Use per-draw core centers and SCR latents to compute distances to the nearest
#   core for alive individuals. Align per-draw centers from outNim$samples with
#   latent states from outNim$samples2 by chain and iteration.
#
# Inputs:
#   - scr_postprocess/mu_spatraster.rds or mu_spatraster_bg.rds
#   - scr_postprocess/cores_drawwise.rds
#       Fallback: scr_postprocess/cores_summary.rds
#   - outNim$samples
#   - outNim$samples2
#
# Outputs:
#   - scr_postprocess/dist_df.rds
#   - scr_postprocess/nearest_core_distances_draw_ind.rds
#   - scr_postprocess/summary_by_sx_grp.rds
#   - scr_postprocess/summary_by_sx_grp_core.rds
#   - scr_postprocess/p_Distance2Core.rds
#   - scr_postprocess/p_Distance2Core.png
#
# Date: 2026-02-01
# José Jiménez
# =============================================================================

suppressPackageStartupMessages({
  library(coda)
  library(terra)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

# -----------------------------------------------------------------------------
# I/O paths
# -----------------------------------------------------------------------------

in_dir <- "scr_postprocess"
out_dir <- "scr_postprocess"

dir.create(
  out_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

# -----------------------------------------------------------------------------
# Load reference raster
# -----------------------------------------------------------------------------

r_path_try <- file.path(
  in_dir,
  "mu_spatraster.rds"
)

if (!file.exists(r_path_try)) {
  r_path_try <- file.path(
    in_dir,
    "mu_spatraster_bg.rds"
  )
}

if (!file.exists(r_path_try)) {
  stop("No mu raster found.")
}

r_spat <- readRDS(r_path_try)

stopifnot(
  inherits(r_spat, "SpatRaster")
)

# Geometry directly from the reference raster
res_xy <- terra::res(r_spat)

pix_x <- res_xy[1]
pix_y <- res_xy[2]

ex <- terra::ext(r_spat)

origin <- c(
  ex[1],
  ex[3]
)

nr <- terra::nrow(r_spat)
nc <- terra::ncol(r_spat)

stopifnot(
  is.finite(pix_x),
  is.finite(pix_y),
  pix_x > 0,
  pix_y > 0,
  nr > 0,
  nc > 0
)

# -----------------------------------------------------------------------------
# Load core centers
# -----------------------------------------------------------------------------

cores_pd_path <- file.path(
  in_dir,
  "cores_drawwise.rds"
)

cores_sm_path <- file.path(
  in_dir,
  "cores_summary.rds"
)

use_per_draw <- file.exists(cores_pd_path)

if (use_per_draw) {
  cores_pd <- readRDS(cores_pd_path)

  stopifnot(
    all(
      c(
        "draw",
        "west_x",
        "west_y",
        "east_x",
        "east_y"
      ) %in% names(cores_pd)
    ),
    !anyDuplicated(cores_pd$draw)
  )
} else {
  if (!file.exists(cores_sm_path)) {
    stop(
      "Neither cores_drawwise.rds nor cores_summary.rds was found."
    )
  }

  tmp_core <- readRDS(cores_sm_path)

  centers_m <- if (
    is.list(tmp_core) &&
    !is.null(tmp_core$centers)
  ) {
    tmp_core$centers
  } else {
    tmp_core
  }

  rm(tmp_core)

  stopifnot(
    all(c("x", "y") %in% names(centers_m)),
    nrow(centers_m) >= 2L
  )

  # Enforce west-to-east order
  centers_m <- centers_m[
    order(centers_m$x),
    ,
    drop = FALSE
  ]

  centers_m <- centers_m[
    1:2,
    ,
    drop = FALSE
  ]
}

# -----------------------------------------------------------------------------
# Build latent-state matrix
# -----------------------------------------------------------------------------

state_mcmc <- as.mcmc.list(
  outNim$samples2
)

mat_state <- as.matrix(state_mcmc)

n_draws <- nrow(mat_state)
cn <- colnames(mat_state)

if (is.null(cn)) {
  stop("outNim$samples2 has no column names.")
}

# -----------------------------------------------------------------------------
# Identify latent-state columns
# -----------------------------------------------------------------------------

get_ordered_columns <- function(pattern, column_names) {
  columns <- grep(
    pattern,
    column_names
  )

  if (!length(columns)) {
    stop("No columns matched: ", pattern)
  }

  ids <- as.integer(
    sub(
      "^.*\\[\\s*([0-9]+).*$",
      "\\1",
      column_names[columns]
    )
  )

  columns[order(ids)]
}

cols_S1 <- get_ordered_columns(
  "^S\\[[0-9]+,\\s*1\\]$",
  cn
)

cols_S2 <- get_ordered_columns(
  "^S\\[[0-9]+,\\s*2\\]$",
  cn
)

cols_z <- get_ordered_columns(
  "^z\\[[0-9]+\\]$",
  cn
)

cols_SEX <- get_ordered_columns(
  "^SEX\\[[0-9]+\\]$",
  cn
)

cols_group <- get_ordered_columns(
  "^group\\[[0-9]+\\]$",
  cn
)

stopifnot(
  length(cols_S1) == length(cols_S2),
  length(cols_S1) == length(cols_z),
  length(cols_S1) == length(cols_SEX),
  length(cols_S1) == length(cols_group)
)

# -----------------------------------------------------------------------------
# Posterior-draw thinning
# -----------------------------------------------------------------------------

target_draws <- 50000L

sel_rows <- if (n_draws <= target_draws) {
  seq_len(n_draws)
} else {
  unique(
    round(
      seq(
        1,
        n_draws,
        length.out = target_draws
      )
    )
  )
}

# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------

reconstruct_S_by_coord <- function(
  row_vec,
  cols_S1,
  cols_S2
) {
  x <- as.numeric(
    row_vec[cols_S1]
  )

  y <- as.numeric(
    row_vec[cols_S2]
  )

  cbind(x, y)
}

S_index_to_meters <- function(
  S_idx,
  origin,
  pix_x,
  pix_y,
  center_offset = 0.5,
  swap_axes = FALSE,
  flip_y = FALSE,
  flip_x = FALSE,
  nr,
  nc
) {
  x_idx <- S_idx[, 1]
  y_idx <- S_idx[, 2]

  if (isTRUE(swap_axes)) {
    col_idx <- y_idx
    row_idx <- x_idx
  } else {
    col_idx <- x_idx
    row_idx <- y_idx
  }

  if (isTRUE(flip_x)) {
    col_idx <- (nc + 1) - col_idx
  }

  if (isTRUE(flip_y)) {
    row_idx <- (nr + 1) - row_idx
  }

  x_m <- origin[1] +
    (col_idx - center_offset) * pix_x

  y_m <- origin[2] +
    (row_idx - center_offset) * pix_y

  cbind(
    x = x_m,
    y = y_m
  )
}

# Map raw latent codes to 1/2, allowing either 0/1 or 1/2 coding
to12 <- function(v_int) {
  observed <- sort(
    unique(
      na.omit(v_int)
    )
  )

  if (all(observed %in% c(0L, 1L))) {
    v_int + 1L
  } else {
    v_int
  }
}

# Build chain, iteration, and global-row indices
index_mcmc_rows <- function(mcmc_list) {
  output <- vector(
    "list",
    length(mcmc_list)
  )

  offset <- 0L

  for (chain_index in seq_along(mcmc_list)) {
    chain_matrix <- as.matrix(
      mcmc_list[[chain_index]]
    )

    mcpar <- attr(
      mcmc_list[[chain_index]],
      "mcpar"
    )

    iterations <- seq(
      mcpar[1],
      mcpar[2],
      by = mcpar[3]
    )

    if (nrow(chain_matrix) != length(iterations)) {
      stop(
        "Inconsistent mcpar and row count in chain ",
        chain_index
      )
    }

    global_rows <- seq_len(
      nrow(chain_matrix)
    ) + offset

    output[[chain_index]] <- data.frame(
      chain = chain_index,
      iter = iterations,
      row = global_rows
    )

    offset <- offset +
      nrow(chain_matrix)
  }

  dplyr::bind_rows(output)
}

# -----------------------------------------------------------------------------
# Align parameter draws, latent-state draws, and core centers
# -----------------------------------------------------------------------------

idx_state <- index_mcmc_rows(
  state_mcmc
)

if (use_per_draw) {
  param_mcmc <- as.mcmc.list(
    outNim$samples
  )

  idx_param <- index_mcmc_rows(
    param_mcmc
  )

  # cores_drawwise$draw indexes global rows of the parameter matrix
  cores_pd2 <- cores_pd %>%
    left_join(
      idx_param,
      by = c("draw" = "row")
    )

  if (anyNA(cores_pd2$chain)) {
    stop(
      "Cannot map cores_drawwise$draw to chain and iteration ",
      "in outNim$samples."
    )
  }

  joined <- idx_state %>%
    rename(
      row_state = row
    ) %>%
    inner_join(
      cores_pd2 %>%
        select(
          chain,
          iter,
          west_x,
          west_y,
          east_x,
          east_y
        ),
      by = c(
        "chain",
        "iter"
      )
    )

  if (!nrow(joined)) {
    stop(
      "No overlapping chain-iteration combinations between ",
      "outNim$samples2 and cores_drawwise.rds."
    )
  }

  # Thin the already aligned draws only if necessary
  if (nrow(joined) > target_draws) {
    keep_joined <- unique(
    round(
      seq(
      1,
      nrow(joined),
      length.out = target_draws
      )
    )
    )

    joined <- joined[
    keep_joined,
    ,
    drop = FALSE
    ]
  }

  if (!nrow(joined)) {
    stop("No aligned draws remained.")
  }
}

# -----------------------------------------------------------------------------
# Main loop: nearest-core distances
# -----------------------------------------------------------------------------

center_offset <- 0.5

swap_axes <- FALSE
flip_y <- FALSE
flip_x <- FALSE

sex_labels <- c(
  `1` = "female",
  `2` = "male"
)

dist_list <- if (use_per_draw) {
  vector(
    "list",
    nrow(joined)
  )
} else {
  vector(
    "list",
    length(sel_rows)
  )
}

if (use_per_draw) {
  for (k in seq_len(nrow(joined))) {
    state_row <- joined$row_state[k]
    row_vec <- mat_state[state_row, ]

    S_idx <- reconstruct_S_by_coord(
      row_vec,
      cols_S1,
      cols_S2
    )

    z_vec <- as.numeric(
      row_vec[cols_z]
    )

    sex_raw <- as.integer(
      round(
        row_vec[cols_SEX]
      )
    )

    group_raw <- as.integer(
      round(
        row_vec[cols_group]
      )
    )

    sex_vec <- to12(sex_raw)
    group_vec <- to12(group_raw)

    alive <- which(z_vec == 1)

    if (!length(alive)) {
      next
    }

    S_m <- S_index_to_meters(
      S_idx[alive, , drop = FALSE],
      origin = origin,
      pix_x = pix_x,
      pix_y = pix_y,
      center_offset = center_offset,
      swap_axes = swap_axes,
      flip_y = flip_y,
      flip_x = flip_x,
      nr = nr,
      nc = nc
    )

    dW_m <- sqrt(
      (S_m[, 1] - joined$west_x[k])^2 +
      (S_m[, 2] - joined$west_y[k])^2
    )

    dE_m <- sqrt(
      (S_m[, 1] - joined$east_x[k])^2 +
      (S_m[, 2] - joined$east_y[k])^2
    )

    nearest <- ifelse(
      dW_m <= dE_m,
      "west",
      "east"
    )

    d_min_km <- pmin(
      dW_m,
      dE_m
    ) / 1000

    dist_list[[k]] <- data.frame(
      chain = joined$chain[k],
      iter = joined$iter[k],
      draw = state_row,
      id = alive,
      sex = unname(
        sex_labels[
          as.character(
            sex_vec[alive]
          )
        ]
      ),
      group = group_vec[alive],
      nearest_core = nearest,
      x_m = as.numeric(
        S_m[, 1]
      ),
      y_m = as.numeric(
        S_m[, 2]
      ),
      dist_km = as.numeric(
        d_min_km
      ),
      stringsAsFactors = FALSE
    )
  }
} else {
  west_x <- centers_m$x[1]
  west_y <- centers_m$y[1]

  east_x <- centers_m$x[2]
  east_y <- centers_m$y[2]

  for (k in seq_along(sel_rows)) {
    state_row <- sel_rows[k]
    row_vec <- mat_state[state_row, ]

    S_idx <- reconstruct_S_by_coord(
      row_vec,
      cols_S1,
      cols_S2
    )

    z_vec <- as.numeric(
      row_vec[cols_z]
    )

    sex_raw <- as.integer(
      round(
        row_vec[cols_SEX]
      )
    )

    group_raw <- as.integer(
      round(
        row_vec[cols_group]
      )
    )

    sex_vec <- to12(sex_raw)
    group_vec <- to12(group_raw)

    alive <- which(z_vec == 1)

    if (!length(alive)) {
      next
    }

    S_m <- S_index_to_meters(
      S_idx[alive, , drop = FALSE],
      origin = origin,
      pix_x = pix_x,
      pix_y = pix_y,
      center_offset = center_offset,
      swap_axes = swap_axes,
      flip_y = flip_y,
      flip_x = flip_x,
      nr = nr,
      nc = nc
    )

    dW_m <- sqrt(
      (S_m[, 1] - west_x)^2 +
      (S_m[, 2] - west_y)^2
    )

    dE_m <- sqrt(
      (S_m[, 1] - east_x)^2 +
      (S_m[, 2] - east_y)^2
    )

    nearest <- ifelse(
      dW_m <= dE_m,
      "west",
      "east"
    )

    state_index <- idx_state[
      idx_state$row == state_row,
      ,
      drop = FALSE
    ]

    if (nrow(state_index) != 1L) {
      stop(
        "Cannot identify chain and iteration for state row ",
        state_row
      )
    }

    dist_list[[k]] <- data.frame(
      chain = state_index$chain,
      iter = state_index$iter,
      draw = state_row,
      id = alive,
      sex = unname(
        sex_labels[
          as.character(
            sex_vec[alive]
          )
        ]
      ),
      group = group_vec[alive],
      nearest_core = nearest,
      x_m = as.numeric(
        S_m[, 1]
      ),
      y_m = as.numeric(
        S_m[, 2]
      ),
      dist_km = as.numeric(
        pmin(
          dW_m,
          dE_m
        ) / 1000
      ),
      stringsAsFactors = FALSE
    )
  }
}

# -----------------------------------------------------------------------------
# Assemble and validate the individual-level table
# -----------------------------------------------------------------------------

dist_df <- dplyr::bind_rows(
  dist_list
)

required_columns <- c(
  "chain",
  "iter",
  "draw",
  "id",
  "sex",
  "group",
  "nearest_core",
  "x_m",
  "y_m",
  "dist_km"
)

missing_columns <- setdiff(
  required_columns,
  names(dist_df)
)

if (length(missing_columns)) {
  stop(
    "Missing columns in dist_df: ",
    paste(
      missing_columns,
      collapse = ", "
    )
  )
}

stopifnot(
  nrow(dist_df) > 0L,
  all(is.finite(dist_df$x_m)),
  all(is.finite(dist_df$y_m)),
  all(is.finite(dist_df$dist_km)),
  all(dist_df$dist_km >= 0),
  all(
    dist_df$nearest_core %in%
      c("west", "east")
  ),
  !anyDuplicated(
    dist_df[
      c(
        "chain",
        "iter",
        "draw",
        "id"
      )
    ]
  )
)

cat(
  "\nNearest-core table created:\n",
  "Rows: ",
  nrow(dist_df),
  "\nUnique draws: ",
  length(unique(dist_df$draw)),
  "\nFinite x coordinates: ",
  sum(is.finite(dist_df$x_m)),
  "\nFinite y coordinates: ",
  sum(is.finite(dist_df$y_m)),
  "\nFinite distances: ",
  sum(is.finite(dist_df$dist_km)),
  "\nDistance range: ",
  paste(
    round(
      range(dist_df$dist_km),
      3
    ),
    collapse = " to "
  ),
  " km\n",
  sep = ""
)

# -----------------------------------------------------------------------------
# Factor levels
# -----------------------------------------------------------------------------

sex_levels <- c(
  "female",
  "male"
)

group_levels <- sort(
  unique(
    dist_df$group
  )
)

core_levels <- c(
  "west",
  "east"
)

dist_df <- dist_df %>%
  mutate(
    sex = factor(
      sex,
      levels = sex_levels
    ),
    group = factor(
      group,
      levels = group_levels
    ),
    nearest_core = factor(
      nearest_core,
      levels = core_levels
    )
  )

stopifnot(
  !anyNA(dist_df$sex),
  !anyNA(dist_df$group),
  !anyNA(dist_df$nearest_core)
)

# -----------------------------------------------------------------------------
# Summaries
# -----------------------------------------------------------------------------

summary_by_sx_grp <- dist_df %>%
  group_by(
    sex,
    group
  ) %>%
  summarise(
    n_alive_draws = n(),
    mean_km = mean(
      dist_km,
      na.rm = TRUE
    ),
    median_km = median(
      dist_km,
      na.rm = TRUE
    ),
    q05_km = quantile(
      dist_km,
      0.05,
      na.rm = TRUE
    ),
    q25_km = quantile(
      dist_km,
      0.25,
      na.rm = TRUE
    ),
    q75_km = quantile(
      dist_km,
      0.75,
      na.rm = TRUE
    ),
    q95_km = quantile(
      dist_km,
      0.95,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  arrange(
    sex,
    group
  )

summary_by_sx_grp_core <- dist_df %>%
  mutate(
    sex = as.character(sex),
    group = as.character(group),
    nearest_core = as.character(nearest_core)
  ) %>%
  group_by(
    sex,
    group,
    nearest_core
  ) %>%
  summarise(
    n_alive_draws = n(),
    mean_km = mean(
      dist_km,
      na.rm = TRUE
    ),
    median_km = median(
      dist_km,
      na.rm = TRUE
    ),
    q05_km = quantile(
      dist_km,
      0.05,
      na.rm = TRUE
    ),
    q95_km = quantile(
      dist_km,
      0.95,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  tidyr::complete(
    sex = sex_levels,
    group = as.character(group_levels),
    nearest_core = core_levels,
    fill = list(
      n_alive_draws = 0L,
      mean_km = NA_real_,
      median_km = NA_real_,
      q05_km = NA_real_,
      q95_km = NA_real_
    )
  ) %>%
  mutate(
    sex = factor(
      sex,
      levels = sex_levels
    ),
    group = factor(
      group,
      levels = as.character(group_levels)
    ),
    nearest_core = factor(
      nearest_core,
      levels = core_levels
    )
  ) %>%
  arrange(
    sex,
    group,
    nearest_core
  )
  
  
# -----------------------------------------------------------------------------
# Save individual table and summaries
# -----------------------------------------------------------------------------

saveRDS(
  dist_df,
  file.path(
    out_dir,
    "dist_df.rds"
  )
)

saveRDS(
  dist_df,
  file.path(
    out_dir,
    "nearest_core_distances_draw_ind.rds"
  )
)

saveRDS(
  summary_by_sx_grp,
  file.path(
    out_dir,
    "summary_by_sx_grp.rds"
  )
)

saveRDS(
  summary_by_sx_grp_core,
  file.path(
    out_dir,
    "summary_by_sx_grp_core.rds"
  )
)

# -----------------------------------------------------------------------------
# Prepare plotting labels
# -----------------------------------------------------------------------------

dist_df_plot <- dist_df %>%
  mutate(
    core_lbl = recode(
      as.character(nearest_core),
      "west" = "Western core",
      "east" = "Eastern core"
    ),
    core_lbl = factor(
      core_lbl,
      levels = c(
        "Western core",
        "Eastern core"
      )
    ),
    group_lbl = recode(
      as.character(group),
      "1" = "Low σ",
      "2" = "High σ"
    ),
    group_lbl = factor(
      group_lbl,
      levels = c(
        "Low σ",
        "High σ"
      )
    ),
    sex = factor(
      sex,
      levels = c(
        "female",
        "male"
      )
    )
  )

stopifnot(
  !anyNA(dist_df_plot$core_lbl),
  !anyNA(dist_df_plot$group_lbl),
  !anyNA(dist_df_plot$sex)
)

# -----------------------------------------------------------------------------
# Quick density plot
# -----------------------------------------------------------------------------

p_DistDensity <- ggplot(
  dist_df_plot,
  aes(
    x = dist_km,
    fill = sex
  )
) +
  geom_density(
    alpha = 0.4
  ) +
  facet_wrap(
    ~ group_lbl,
    scales = "free_y"
  ) +
  labs(
    x = "Distance to nearest core (km)",
    y = "Posterior density",
    title = "Nearest-core distance distributions by sex × σ group",
    fill = "Sex"
  ) +
  scale_fill_manual(
    values = c(
      female = "#1f77b4",
      male = "#e6550d"
    ),
    breaks = c(
      "female",
      "male"
    ),
    labels = c(
      "Female",
      "Male"
    )
  ) +
  theme_minimal() +
  theme(
    strip.text = element_text(
      size = 12
    )
  )

# -----------------------------------------------------------------------------
# Distance-to-core boxplot
# -----------------------------------------------------------------------------

colorJJ <- c(
  female = "#1f77b4",
  male = "#e6550d"
)

p_Distance2Core <- ggplot(
  dist_df_plot,
  aes(
    x = group_lbl,
    y = dist_km,
    fill = sex
  )
) +
  geom_boxplot(
    outlier.alpha = 0.25,
    outlier.shape = NA,
    alpha = 0.7,
    position = position_dodge2(
      width = 0.75,
      preserve = "single"
    )
  ) +
  facet_wrap(
    ~ core_lbl,
    nrow = 1
  ) +
  coord_cartesian(
    ylim = c(0, 80)
  ) +
  labs(
    x = "σ group",
    y = "Distance to nearest core (km)",
    title = "Distances to core center by σ group and sex",
    fill = "Sex"
  ) +
  scale_fill_manual(
    values = colorJJ,
    breaks = c(
      "female",
      "male"
    ),
    labels = c(
      "Female",
      "Male"
    )
  ) +
  theme_minimal(
    base_size = 12
  ) +
  theme(
    strip.text = element_text(
      size = 12,
      face = "bold"
    ),
    plot.title = element_text(
      size = 14
    ),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.1
    ),
    panel.background = element_rect(
      fill = "white",
      color = NA
    )
  )

# -----------------------------------------------------------------------------
# Save plots
# -----------------------------------------------------------------------------

saveRDS(
  p_DistDensity,
  file.path(
    out_dir,
    "p_DistDensity.rds"
  )
)

saveRDS(
  p_Distance2Core,
  file.path(
    out_dir,
    "p_Distance2Core.rds"
  )
)

ggsave(
  filename = file.path(
    out_dir,
    "p_Distance2Core.png"
  ),
  plot = p_Distance2Core,
  width = 9.55,
  height = 3.85,
  dpi = 300
)

# -----------------------------------------------------------------------------
# Proportions of latent sigma classes
# -----------------------------------------------------------------------------

prop_draw <- dist_df_plot %>%
  group_by(
    draw,
    sex,
    group
  ) %>%
  summarise(
    n = n(),
    .groups = "drop"
  ) %>%
  group_by(
    draw,
    sex
  ) %>%
  mutate(
    prop = n / sum(n)
  ) %>%
  ungroup()

prop_summary <- prop_draw %>%
  group_by(
    sex,
    group
  ) %>%
  summarise(
    mean = mean(
      prop,
      na.rm = TRUE
    ),
    lwr = quantile(
      prop,
      0.025,
      na.rm = TRUE
    ),
    upr = quantile(
      prop,
      0.975,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

diff_sex <- prop_draw %>%
  filter(
    as.character(group) == "2"
  ) %>%
  select(
    draw,
    sex,
    prop
  ) %>%
  pivot_wider(
    names_from = sex,
    values_from = prop
  ) %>%
  filter(
    is.finite(female),
    is.finite(male)
  ) %>%
  mutate(
    diff = male - female
  )

diff_sex_summary <- diff_sex %>%
  summarise(
    mean = mean(
      diff,
      na.rm = TRUE
    ),
    lwr = quantile(
      diff,
      0.025,
      na.rm = TRUE
    ),
    upr = quantile(
      diff,
      0.975,
      na.rm = TRUE
    )
  )

# -----------------------------------------------------------------------------
# Lower-sigma males minus lower-sigma females
# -----------------------------------------------------------------------------

low_sigma_sex_difference <- dist_df_plot %>%
  filter(
    group_lbl == "Low σ"
  ) %>%
  group_by(
    draw,
    sex
  ) %>%
  summarise(
    dist = median(
      dist_km,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  pivot_wider(
    names_from = sex,
    values_from = dist
  ) %>%
  filter(
    is.finite(female),
    is.finite(male)
  ) %>%
  mutate(
    diff = male - female
  ) %>%
  summarise(
    mean = mean(
      diff,
      na.rm = TRUE
    ),
    lwr = quantile(
      diff,
      0.025,
      na.rm = TRUE
    ),
    upr = quantile(
      diff,
      0.975,
      na.rm = TRUE
    ),
    p = mean(
      diff > 0,
      na.rm = TRUE
    )
  )

# -----------------------------------------------------------------------------
# Higher-sigma females minus lower-sigma females
# -----------------------------------------------------------------------------

female_sigma_distances <- dist_df_plot %>%
  filter(
    sex == "female"
  ) %>%
  group_by(
    draw,
    group_lbl
  ) %>%
  summarise(
    dist = median(
      dist_km,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

female_sigma_difference_draw <- female_sigma_distances %>%
  pivot_wider(
    names_from = group_lbl,
    values_from = dist
  ) %>%
  filter(
    is.finite(`Low σ`),
    is.finite(`High σ`)
  ) %>%
  mutate(
    diff = `High σ` - `Low σ`
  )

female_sigma_difference <- female_sigma_difference_draw %>%
  summarise(
    mean = mean(
      diff,
      na.rm = TRUE
    ),
    lwr = quantile(
      diff,
      0.025,
      na.rm = TRUE
    ),
    upr = quantile(
      diff,
      0.975,
      na.rm = TRUE
    ),
    p = mean(
      diff > 0,
      na.rm = TRUE
    )
  )

# -----------------------------------------------------------------------------
# Higher-sigma males minus higher-sigma females
# -----------------------------------------------------------------------------

high_sigma_sex_difference <- dist_df_plot %>%
  filter(
    group_lbl == "High σ"
  ) %>%
  group_by(
    draw,
    sex
  ) %>%
  summarise(
    dist = median(
      dist_km,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  pivot_wider(
    names_from = sex,
    values_from = dist
  ) %>%
  filter(
    is.finite(female),
    is.finite(male)
  ) %>%
  mutate(
    diff = male - female
  ) %>%
  summarise(
    mean = mean(
      diff,
      na.rm = TRUE
    ),
    lwr = quantile(
      diff,
      0.025,
      na.rm = TRUE
    ),
    upr = quantile(
      diff,
      0.975,
      na.rm = TRUE
    ),
    p = mean(
      diff > 0,
      na.rm = TRUE
    )
  )

# -----------------------------------------------------------------------------
# Overall western-minus-eastern difference
# -----------------------------------------------------------------------------

overall_core_difference <- dist_df_plot %>%
  group_by(
    draw,
    core_lbl
  ) %>%
  summarise(
    dist = median(
      dist_km,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  pivot_wider(
    names_from = core_lbl,
    values_from = dist
  ) %>%
  filter(
    is.finite(`Western core`),
    is.finite(`Eastern core`)
  ) %>%
  mutate(
    diff = `Western core` -
      `Eastern core`
  ) %>%
  summarise(
    mean = mean(
      diff,
      na.rm = TRUE
    ),
    lwr = quantile(
      diff,
      0.025,
      na.rm = TRUE
    ),
    upr = quantile(
      diff,
      0.975,
      na.rm = TRUE
    ),
    p = mean(
      diff > 0,
      na.rm = TRUE
    )
  )

# -----------------------------------------------------------------------------
# Western-minus-eastern difference by sigma class
# -----------------------------------------------------------------------------

core_difference_by_sigma <- dist_df_plot %>%
  group_by(
    draw,
    group_lbl,
    core_lbl
  ) %>%
  summarise(
    dist = median(
      dist_km,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  pivot_wider(
    names_from = core_lbl,
    values_from = dist
  ) %>%
  filter(
    is.finite(`Western core`),
    is.finite(`Eastern core`)
  ) %>%
  mutate(
    diff = `Western core` -
      `Eastern core`
  ) %>%
  group_by(
    group_lbl
  ) %>%
  summarise(
    mean = mean(
      diff,
      na.rm = TRUE
    ),
    lwr = quantile(
      diff,
      0.025,
      na.rm = TRUE
    ),
    upr = quantile(
      diff,
      0.975,
      na.rm = TRUE
    ),
    p = mean(
      diff > 0,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

# -----------------------------------------------------------------------------
# Western-minus-eastern difference by sex and sigma class
# -----------------------------------------------------------------------------

core_difference_by_sex_sigma <- dist_df_plot %>%
  group_by(
    draw,
    sex,
    group_lbl,
    core_lbl
  ) %>%
  summarise(
    dist = median(
      dist_km,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  pivot_wider(
    names_from = core_lbl,
    values_from = dist
  ) %>%
  filter(
    is.finite(`Western core`),
    is.finite(`Eastern core`)
  ) %>%
  mutate(
    diff = `Western core` -
      `Eastern core`
  ) %>%
  group_by(
    sex,
    group_lbl
  ) %>%
  summarise(
    mean = mean(
      diff,
      na.rm = TRUE
    ),
    lwr = quantile(
      diff,
      0.025,
      na.rm = TRUE
    ),
    upr = quantile(
      diff,
      0.975,
      na.rm = TRUE
    ),
    p = mean(
      diff > 0,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

# -----------------------------------------------------------------------------
# Western-minus-eastern difference for the higher-sigma class
# -----------------------------------------------------------------------------

high_sigma_core_difference <- dist_df_plot %>%
  filter(
    group_lbl == "High σ"
  ) %>%
  group_by(
    draw,
    sex,
    core_lbl
  ) %>%
  summarise(
    dist = median(
      dist_km,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  pivot_wider(
    names_from = core_lbl,
    values_from = dist
  ) %>%
  filter(
    is.finite(`Western core`),
    is.finite(`Eastern core`)
  ) %>%
  mutate(
    diff = `Western core` -
      `Eastern core`
  ) %>%
  group_by(
    sex
  ) %>%
  summarise(
    mean = mean(
      diff,
      na.rm = TRUE
    ),
    lwr = quantile(
      diff,
      0.025,
      na.rm = TRUE
    ),
    upr = quantile(
      diff,
      0.975,
      na.rm = TRUE
    ),
    p = mean(
      diff > 0,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

# -----------------------------------------------------------------------------
# Save derived summaries
# -----------------------------------------------------------------------------

saveRDS(
  prop_draw,
  file.path(
    out_dir,
    "prop_draw.rds"
  )
)

saveRDS(
  prop_summary,
  file.path(
    out_dir,
    "prop_summary.rds"
  )
)

saveRDS(
  diff_sex_summary,
  file.path(
    out_dir,
    "diff_sex_summary.rds"
  )
)

saveRDS(
  low_sigma_sex_difference,
  file.path(
    out_dir,
    "low_sigma_sex_difference.rds"
  )
)

saveRDS(
  female_sigma_difference,
  file.path(
    out_dir,
    "female_sigma_difference.rds"
  )
)

saveRDS(
  high_sigma_sex_difference,
  file.path(
    out_dir,
    "high_sigma_sex_difference.rds"
  )
)

saveRDS(
  overall_core_difference,
  file.path(
    out_dir,
    "overall_core_difference.rds"
  )
)

saveRDS(
  core_difference_by_sigma,
  file.path(
    out_dir,
    "core_difference_by_sigma.rds"
  )
)

saveRDS(
  core_difference_by_sex_sigma,
  file.path(
    out_dir,
    "core_difference_by_sex_sigma.rds"
  )
)

saveRDS(
  high_sigma_core_difference,
  file.path(
    out_dir,
    "high_sigma_core_difference.rds"
  )
)

# -----------------------------------------------------------------------------
# Final validation of the saved individual-level table
# -----------------------------------------------------------------------------

nearest_file <- file.path(
  out_dir,
  "nearest_core_distances_draw_ind.rds"
)

nearest_check <- readRDS(
  nearest_file
)

stopifnot(
  nrow(nearest_check) ==
    nrow(dist_df),
  all(
    required_columns %in%
      names(nearest_check)
  ),
  all(is.finite(nearest_check$x_m)),
  all(is.finite(nearest_check$y_m)),
  all(is.finite(nearest_check$dist_km))
)

cat(
  "\nSaved nearest-core table:\n",
  nearest_file,
  "\nRows: ",
  nrow(nearest_check),
  "\nFinite coordinates: ",
  sum(
    is.finite(nearest_check$x_m) &
    is.finite(nearest_check$y_m)
  ),
  "\nFinite distances: ",
  sum(is.finite(nearest_check$dist_km)),
  "\n",
  sep = ""
)

cat("\nLower-sigma males minus females:\n")
print(low_sigma_sex_difference)

cat("\nHigher-sigma females minus lower-sigma females:\n")
print(female_sigma_difference)

cat("\nHigher-sigma males minus females:\n")
print(high_sigma_sex_difference)

cat("\nHigher-sigma western minus eastern by sex:\n")
print(high_sigma_core_difference)
