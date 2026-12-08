# =============================================================================
# Post-processing 3: Elevation and Forest Cover at Activity Centers
# =============================================================================
# Purpose:
#   For each posterior draw, align latent activity centers and draw-specific
#   western/eastern core centers by chain and iteration, convert activity-center
#   indices to spatial coordinates using the same orientation as the nearest-core
#   distance analysis, and extract elevation and forest cover at the activity
#   centers of alive individuals.
#
#   Individuals are classified by sex, latent sigma class, and nearest-core
#   assignment. Forest area, expressed as hectares per raster pixel, is converted
#   to percentage cover while accounting for pixel geometry and CRS alignment.
#
#   Two types of summaries are produced for each environmental variable:
#     A) pooled summaries across all individual-by-draw records;
#     B) draw-balanced summaries, in which each posterior draw contributes
#        equally within each sex x sigma-class x core stratum.
#
# Inputs expected in the environment:
#   - outNim$samples  : mcmc.list with model parameters
#   - outNim$samples2 : mcmc.list with latent states
#                       (S[i,1:2], z[i], SEX[i], group[i])
#   - mu_spatraster_bg.rds : reference raster providing geometry and CRS
#   - cores_drawwise.rds   : western/eastern core centers by posterior draw
#   - cores_summary.rds    : fallback summary of the two core centers
#   - elevation.tif        : elevation raster
#   - forest.tif           : forest area in hectares per raster pixel
#
# Outputs in 'scr_postprocess/':
#   - elev_draw_ind.rds
#   - forest_draw_ind.rds
#   - summary_elev_by_sx_grp_core_pooled.rds
#   - summary_elev_by_sx_grp_core_bal.rds
#   - summary_forest_pooled.rds
#   - summary_forest_balanced.rds
#   - p_ElevDensity.rds
#   - p_ElevBox.rds
#   - p_ElevBox.png
#   - p_ForestDensity.rds
#   - p_ForestBox.rds
#   - p_ForestBox.png
#
# Dependencies:
#   coda, terra, sf, dplyr, tidyr, ggplot2
#
# Notes:
#   - Posterior draws are aligned by chain and iteration.
#   - Activity-center coordinates use the same orientation as the nearest-core
#     distance analysis: swap_axes = FALSE, flip_y = FALSE, flip_x = FALSE.
#   - Nearest-core assignment is calculated separately for each posterior draw
#     whenever draw-specific core centers are available.
#   - Forest values are interpreted as hectares per pixel and converted to
#     percentage cover.
#
# Date: 2026-02-03
# Jose Jimenez
# =============================================================================
rm(list = ls())

suppressPackageStartupMessages({
  library(terra)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(glmmTMB)
  library(lme4)
  library(grid)
  library(gridExtra)
})

# -----------------------------------------------------------------------------
# Paths and settings
# -----------------------------------------------------------------------------

# -----------------------------------------------------------------------------
# Locate the validated nearest-core file
# -----------------------------------------------------------------------------

project_dir <- "C:/Users/Jose_/OneDrive/11 Proyecto Oso/05 R code/scr_postprocess"

dist_candidates <- list.files(
  project_dir,
  pattern = "^nearest_core_distances_draw_ind\\.rds$",
  recursive = TRUE,
  full.names = TRUE
)

if (!length(dist_candidates)) {
  stop(
    "nearest_core_distances_draw_ind.rds was not found under:\n",
    project_dir
  )
}

cat("\nNearest-core file candidates:\n")
print(dist_candidates)

# Validate candidates and record their dimensions
dist_inventory <- lapply(dist_candidates, function(path) {
  x <- try(readRDS(path), silent = TRUE)

  if (inherits(x, "try-error") || !is.data.frame(x)) {
    return(data.frame(
      path = path,
      valid = FALSE,
      rows = NA_integer_,
      finite_xy = NA_integer_,
      finite_dist = NA_integer_,
      modified = file.info(path)$mtime,
      stringsAsFactors = FALSE
    ))
  }

  required <- c(
    "chain", "iter", "draw", "id",
    "sex", "group", "nearest_core",
    "x_m", "y_m", "dist_km"
  )

  valid <- all(required %in% names(x))

  data.frame(
    path = path,
    valid = valid,
    rows = nrow(x),
    finite_xy = if (valid) {
      sum(is.finite(x$x_m) & is.finite(x$y_m))
    } else {
      NA_integer_
    },
    finite_dist = if (valid) {
      sum(is.finite(x$dist_km))
    } else {
      NA_integer_
    },
    modified = file.info(path)$mtime,
    stringsAsFactors = FALSE
  )
})

dist_inventory <- dplyr::bind_rows(dist_inventory)

cat("\nNearest-core file inventory:\n")
print(dist_inventory, row.names = FALSE)

# Retain only complete and valid candidates
valid_candidates <- dist_inventory %>%
  filter(
    valid,
    rows > 0L,
    finite_xy == rows,
    finite_dist == rows
  )

if (!nrow(valid_candidates)) {
  stop(
    "No valid nearest-core file contains all required columns ",
    "and finite coordinates and distances."
  )
}

# Prefer the complete 1,833,622-row file
preferred_candidates <- valid_candidates %>%
  filter(rows == 1833622L)

if (nrow(preferred_candidates)) {
  selected <- preferred_candidates %>%
    arrange(desc(modified)) %>%
    slice(1)
} else {
  selected <- valid_candidates %>%
    arrange(desc(rows), desc(modified)) %>%
    slice(1)
}

dist_path <- selected$path
post_dir <- dirname(dist_path)

cat(
  "\nSelected nearest-core file:\n",
  dist_path,
  "\nOutput directory:\n",
  post_dir,
  "\n",
  sep = ""
)

analysis_df <- readRDS(dist_path)

stopifnot(
  nrow(analysis_df) == selected$rows,
  all(c(
    "chain", "iter", "draw", "id",
    "sex", "group", "nearest_core",
    "x_m", "y_m", "dist_km"
  ) %in% names(analysis_df)),
  all(is.finite(analysis_df$x_m)),
  all(is.finite(analysis_df$y_m)),
  all(is.finite(analysis_df$dist_km))
)

analysis_df$DistCore <- as.numeric(analysis_df$dist_km)

cat(
  "\nNearest-core input loaded:\n",
  "Rows: ", nrow(analysis_df), "\n",
  "Draws: ", length(unique(analysis_df$draw)), "\n",
  "Finite coordinates: ",
  sum(is.finite(analysis_df$x_m) & is.finite(analysis_df$y_m)), "\n",
  "Finite distances: ",
  sum(is.finite(analysis_df$DistCore)), "\n",
  "Distance range: ",
  paste(round(range(analysis_df$DistCore), 3), collapse = " to "),
  " km\n",
  sep = ""
)

elevation_path <- paste0(
  "C:/Users/Jose_/OneDrive/11 Proyecto Oso/",
  "01 data/GIS/elevation.tif"
)

forest_path <- paste0(
  "C:/Users/Jose_/OneDrive/11 Proyecto Oso/",
  "05 R code/GIS/forest.tif"
)

humdens_path <- paste0(
  "C:/Users/Jose_/OneDrive/11 Proyecto Oso/",
  "05 R code/GIS/dens_REG.tif"
)

# Maximum number of aligned posterior draws
n_draws_target <- 5000L

# Raster extraction block size
extract_block_size <- 100000L

# Prediction-grid resolution
prediction_step <- 0.01

# forest.tif contains hectares of forest per pixel
forest_is_ha_per_pixel <- TRUE

# Set TRUE only if dens_REG.tif is already log-transformed
human_density_is_log_transformed <- FALSE

# This must remain FALSE for the final curves
use_smooth <- FALSE

dir.create(
  post_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

stopifnot(
  file.exists(dist_path),
  file.exists(elevation_path),
  file.exists(forest_path),
  file.exists(humdens_path)
)

# -----------------------------------------------------------------------------
# Load validated nearest-core data
# -----------------------------------------------------------------------------

analysis_df <- readRDS(dist_path)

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
  names(analysis_df)
)

if (length(missing_columns)) {
  stop(
    "Missing columns in nearest-core table: ",
    paste(missing_columns, collapse = ", ")
  )
}

stopifnot(
  nrow(analysis_df) > 0L,
  all(is.finite(analysis_df$x_m)),
  all(is.finite(analysis_df$y_m)),
  all(is.finite(analysis_df$dist_km)),
  all(analysis_df$dist_km >= 0),
  !anyDuplicated(
    analysis_df[
      c("chain", "iter", "draw", "id")
    ]
  )
)

analysis_df$DistCore <- as.numeric(
  analysis_df$dist_km
)

cat(
  "\nNearest-core input:\n",
  "Rows: ", nrow(analysis_df), "\n",
  "Draws: ", length(unique(analysis_df$draw)), "\n",
  "Distance range: ",
  paste(
    round(range(analysis_df$DistCore), 3),
    collapse = " to "
  ),
  " km\n",
  sep = ""
)

# -----------------------------------------------------------------------------
# Load habitat rasters
# -----------------------------------------------------------------------------

elevation_rast <- terra::rast(elevation_path)
forest_rast <- terra::rast(forest_path)
humdens_rast <- terra::rast(humdens_path)

# Use the nearest-core coordinates directly; do not reconstruct them
xy <- cbind(
  x = as.numeric(analysis_df$x_m),
  y = as.numeric(analysis_df$y_m)
)

stopifnot(
  is.matrix(xy),
  ncol(xy) == 2L,
  nrow(xy) == nrow(analysis_df),
  all(is.finite(xy))
)

# -----------------------------------------------------------------------------
# Extract raster data in blocks
# -----------------------------------------------------------------------------

extract_blocks <- function(
  raster_object,
  coordinates,
  block_size = 100000L,
  method = "bilinear"
) {
  output <- rep(
    NA_real_,
    nrow(coordinates)
  )

  blocks <- split(
    seq_len(nrow(coordinates)),
    ceiling(
      seq_len(nrow(coordinates)) /
        block_size
    )
  )

  for (block_index in seq_along(blocks)) {
    rows <- blocks[[block_index]]

    xy_block <- data.frame(
      x = as.numeric(coordinates[rows, 1]),
      y = as.numeric(coordinates[rows, 2])
    )

    extracted <- terra::extract(
      raster_object,
      xy_block,
      method = method
    )

    extracted <- as.data.frame(
      extracted
    )

    if (
      !nrow(extracted) ||
      nrow(extracted) != length(rows)
    ) {
      stop(
        "Raster extraction failed in block ",
        block_index
      )
    }

    output[rows] <- as.numeric(
      extracted[[ncol(extracted)]]
    )

    if (
      block_index %% 5L == 0L ||
      block_index == length(blocks)
    ) {
      cat(
        "Extracted block ",
        block_index,
        " of ",
        length(blocks),
        "\n",
        sep = ""
      )
    }
  }

  output
}

cat("\nExtracting elevation...\n")

elevation_raw <- extract_blocks(
  raster_object = elevation_rast,
  coordinates = xy,
  block_size = extract_block_size,
  method = "bilinear"
)

cat("\nExtracting forest cover...\n")

forest_raw <- extract_blocks(
  raster_object = forest_rast,
  coordinates = xy,
  block_size = extract_block_size,
  method = "bilinear"
)

cat("\nExtracting human density...\n")

humdens_raw <- extract_blocks(
  raster_object = humdens_rast,
  coordinates = xy,
  block_size = extract_block_size,
  method = "bilinear"
)

stopifnot(
  length(elevation_raw) == nrow(analysis_df),
  length(forest_raw) == nrow(analysis_df),
  length(humdens_raw) == nrow(analysis_df),
  sum(is.finite(elevation_raw)) > 0L,
  sum(is.finite(forest_raw)) > 0L,
  sum(is.finite(humdens_raw)) > 0L
)

# -----------------------------------------------------------------------------
# Transform extracted covariates
# -----------------------------------------------------------------------------

analysis_df$altitude_m <- as.numeric(
  elevation_raw
)

if (forest_is_ha_per_pixel) {
  forest_pixel_ha <- prod(
    terra::res(forest_rast)
  ) / 10000

  stopifnot(
    is.finite(forest_pixel_ha),
    forest_pixel_ha > 0
  )

  analysis_df$forest_pct <- 100 *
    forest_raw /
    forest_pixel_ha
} else {
  analysis_df$forest_pct <- as.numeric(
    forest_raw
  )
}

analysis_df$forest_pct <- pmin(
  pmax(
    analysis_df$forest_pct,
    0
  ),
  100
)

if (human_density_is_log_transformed) {
  analysis_df$humdens <- as.numeric(
    humdens_raw
  )
} else {
  analysis_df$humdens <- log1p(
    pmax(
      as.numeric(humdens_raw),
      0
    )
  )
}

rm(
  elevation_raw,
  forest_raw,
  humdens_raw,
  elevation_rast,
  forest_rast,
  humdens_rast,
  xy
)

gc()

# -----------------------------------------------------------------------------
# Validate covariates
# -----------------------------------------------------------------------------

covariate_check <- data.frame(
  variable = c(
    "altitude_m",
    "forest_pct",
    "humdens"
  ),
  n_total = nrow(analysis_df),
  n_finite = c(
    sum(is.finite(analysis_df$altitude_m)),
    sum(is.finite(analysis_df$forest_pct)),
    sum(is.finite(analysis_df$humdens))
  ),
  minimum = c(
    min(analysis_df$altitude_m, na.rm = TRUE),
    min(analysis_df$forest_pct, na.rm = TRUE),
    min(analysis_df$humdens, na.rm = TRUE)
  ),
  maximum = c(
    max(analysis_df$altitude_m, na.rm = TRUE),
    max(analysis_df$forest_pct, na.rm = TRUE),
    max(analysis_df$humdens, na.rm = TRUE)
  ),
  SD = c(
    sd(analysis_df$altitude_m, na.rm = TRUE),
    sd(analysis_df$forest_pct, na.rm = TRUE),
    sd(analysis_df$humdens, na.rm = TRUE)
  )
)

cat("\nCovariate check:\n")
print(
  covariate_check,
  row.names = FALSE
)

stopifnot(
  all(covariate_check$n_finite > 0L),
  all(is.finite(covariate_check$SD)),
  all(covariate_check$SD > 0)
)

saveRDS(
  covariate_check,
  file.path(
    post_dir,
    "panelC_covariate_check.rds"
  )
)

# -----------------------------------------------------------------------------
# Retain complete cases
# -----------------------------------------------------------------------------

analysis_df <- analysis_df[
  is.finite(analysis_df$DistCore) &
    is.finite(analysis_df$altitude_m) &
    is.finite(analysis_df$forest_pct) &
    is.finite(analysis_df$humdens),
  ,
  drop = FALSE
]

if (!nrow(analysis_df)) {
  stop("No complete records remain.")
}

analysis_df$sex <- factor(
  tolower(
    as.character(analysis_df$sex)
  ),
  levels = c(
    "female",
    "male"
  )
)

analysis_df$group <- factor(
  analysis_df$group,
  levels = sort(
    unique(analysis_df$group)
  )
)

analysis_df$nearest_core <- factor(
  as.character(analysis_df$nearest_core),
  levels = c(
    "west",
    "east"
  )
)

stopifnot(
  !anyNA(analysis_df$sex),
  !anyNA(analysis_df$group),
  !anyNA(analysis_df$nearest_core)
)

# -----------------------------------------------------------------------------
# Retain the requested number of draws
# -----------------------------------------------------------------------------

draw_ids <- sort(
  unique(
    analysis_df$draw
  )
)

if (length(draw_ids) > n_draws_target) {
  selected_positions <- unique(
    round(
      seq(
        1,
        length(draw_ids),
        length.out = n_draws_target
      )
    )
  )

  draw_ids <- draw_ids[
    selected_positions
  ]
}

analysis_df <- analysis_df %>%
  filter(
    draw %in% draw_ids
  )

cat(
  "\nComplete analysis data:\n",
  "Rows: ", nrow(analysis_df), "\n",
  "Draws: ", length(unique(analysis_df$draw)), "\n",
  sep = ""
)

saveRDS(
  analysis_df,
  file.path(
    post_dir,
    "panelC_analysis_data.rds"
  )
)

# -----------------------------------------------------------------------------
# Standardize covariates within each posterior draw
# -----------------------------------------------------------------------------

safe_scale <- function(x) {
  x <- as.numeric(x)

  center <- mean(
    x,
    na.rm = TRUE
  )

  scale_value <- sd(
    x,
    na.rm = TRUE
  )

  if (
    !is.finite(scale_value) ||
    scale_value <= 0
  ) {
    return(
      rep(
        NA_real_,
        length(x)
      )
    )
  }

  (x - center) / scale_value
}

post_by_draw <- split(
  analysis_df,
  analysis_df$draw
)

post_by_draw <- lapply(
  post_by_draw,
  function(draw_data) {
    draw_data %>%
      mutate(
        CoreID = droplevels(
          factor(
            nearest_core,
            levels = c("west", "east")
          )
        ),
        Forest_z = safe_scale(
          forest_pct
        ),
        Altitude_z = safe_scale(
          altitude_m
        ),
        HumDens_z = safe_scale(
          humdens
        ),
        Altitude_z2 = Altitude_z^2,
        DistCore = pmax(
          1e-6,
          as.numeric(DistCore)
        )
      )
  }
)

valid_draw <- vapply(
  post_by_draw,
  function(draw_data) {
    nrow(draw_data) >= 4L &&
      nlevels(
        droplevels(draw_data$sex)
      ) > 1L &&
      all(
        c(
          sum(is.finite(draw_data$Forest_z)),
          sum(is.finite(draw_data$Altitude_z)),
          sum(is.finite(draw_data$HumDens_z))
        ) > 0L
      ) &&
      all(
        is.finite(
          c(
            sd(draw_data$Forest_z, na.rm = TRUE),
            sd(draw_data$Altitude_z, na.rm = TRUE),
            sd(draw_data$HumDens_z, na.rm = TRUE)
          )
        )
      )
  },
  logical(1)
)

post_by_draw <- post_by_draw[
  valid_draw
]

cat(
  "\nValid draw-specific datasets: ",
  length(post_by_draw),
  "\n",
  sep = ""
)

if (length(post_by_draw) < 5L) {
  stop("Too few valid draws for model fitting.")
}

# -----------------------------------------------------------------------------
# Model fitting
# -----------------------------------------------------------------------------

fit_one_draw <- function(draw_data) {
  draw_data$sex <- droplevels(
    factor(
      draw_data$sex,
      levels = c("female", "male")
    )
  )

  draw_data$group <- droplevels(
    factor(draw_data$group)
  )

  draw_data$CoreID <- droplevels(
    factor(
      draw_data$CoreID,
      levels = c("west", "east")
    )
  )

  fixed_terms <- c(
    "sex",
    "Forest_z",
    "Altitude_z",
    "Altitude_z2",
    "HumDens_z",
    "sex:Forest_z",
    "sex:Altitude_z",
    "sex:HumDens_z"
  )

  if (nlevels(draw_data$group) > 1L) {
    fixed_terms <- c(
      "group",
      fixed_terms
    )
  }

  fixed_rhs <- paste(
    fixed_terms,
    collapse = " + "
  )

  has_core_re <- nlevels(
    draw_data$CoreID
  ) > 1L

  gamma_formula <- as.formula(
    paste0(
      "DistCore ~ ",
      fixed_rhs,
      if (has_core_re) {
        " + (1 | CoreID)"
      } else {
        ""
      }
    )
  )

  gamma_model <- try(
    glmmTMB(
      gamma_formula,
      data = draw_data,
      family = Gamma(link = "log"),
      control = glmmTMBControl(
        optCtrl = list(
          iter.max = 5000,
          eval.max = 5000
        )
      )
    ),
    silent = TRUE
  )

  if (
    inherits(gamma_model, "glmmTMB") &&
    all(
      is.finite(
        glmmTMB::fixef(gamma_model)$cond
      )
    )
  ) {
    return(
      list(
        model = gamma_model,
        engine = "glmmTMB",
        family = "Gamma(log)",
        formula = gamma_formula
      )
    )
  }

  gaussian_formula <- as.formula(
    paste0(
      "log(DistCore) ~ ",
      fixed_rhs,
      if (has_core_re) {
        " + (1 | CoreID)"
      } else {
        ""
      }
    )
  )

  gaussian_model <- try(
    glmmTMB(
      gaussian_formula,
      data = draw_data,
      family = gaussian(),
      control = glmmTMBControl(
        optCtrl = list(
          iter.max = 5000,
          eval.max = 5000
        )
      )
    ),
    silent = TRUE
  )

  if (
    inherits(gaussian_model, "glmmTMB") &&
    all(
      is.finite(
        glmmTMB::fixef(gaussian_model)$cond
      )
    )
  ) {
    return(
      list(
        model = gaussian_model,
        engine = "glmmTMB",
        family = "Gaussian(log distance)",
        formula = gaussian_formula
      )
    )
  }

  if (has_core_re) {
    lmer_model <- try(
      suppressWarnings(
        suppressMessages(
          lme4::lmer(
            gaussian_formula,
            data = draw_data,
            REML = FALSE
          )
        )
      ),
      silent = TRUE
    )

    if (
      inherits(lmer_model, "lmerMod") &&
      all(
        is.finite(
          lme4::fixef(lmer_model)
        )
      )
    ) {
      return(
        list(
          model = lmer_model,
          engine = "lmer",
          family = "Gaussian(log distance)",
          formula = gaussian_formula
        )
      )
    }
  }

  fixed_formula <- as.formula(
    paste0(
      "log(DistCore) ~ ",
      fixed_rhs
    )
  )

  lm_model <- try(
    stats::lm(
      fixed_formula,
      data = draw_data
    ),
    silent = TRUE
  )

  if (
    inherits(lm_model, "lm") &&
    all(
      is.finite(
        stats::coef(lm_model)
      )
    )
  ) {
    return(
      list(
        model = lm_model,
        engine = "lm",
        family = "Gaussian(log distance)",
        formula = fixed_formula
      )
    )
  }

  list(
    model = NULL,
    engine = NA_character_,
    family = NA_character_,
    formula = NULL
  )
}

cat(
  "\nFitting ",
  length(post_by_draw),
  " draw-specific habitat-distance models...\n",
  sep = ""
)

fits <- vector(
  "list",
  length(post_by_draw)
)

for (index in seq_along(post_by_draw)) {
  fits[[index]] <- fit_one_draw(
    post_by_draw[[index]]
  )

  if (
    index %% 100L == 0L ||
    index == length(post_by_draw)
  ) {
    cat(
      "Completed ",
      index,
      " of ",
      length(post_by_draw),
      "\n",
      sep = ""
    )
  }
}

successful <- vapply(
  fits,
  function(fit_object) {
    !is.null(fit_object$model)
  },
  logical(1)
)

cat(
  "\nSuccessful models: ",
  sum(successful),
  " of ",
  length(fits),
  "\n",
  sep = ""
)

if (sum(successful) < 5L) {
  stop("Too few successful models.")
}

# Keep fitted models and data aligned
fits <- fits[successful]
post_by_draw <- post_by_draw[successful]

# -----------------------------------------------------------------------------
# Summarize fixed effects
# -----------------------------------------------------------------------------

extract_fixed <- function(fit_object) {
  fit <- fit_object$model

  if (is.null(fit)) {
    return(NULL)
  }

  if (fit_object$engine == "glmmTMB") {
    beta <- glmmTMB::fixef(fit)$cond
  } else if (fit_object$engine == "lmer") {
    beta <- lme4::fixef(fit)
  } else {
    beta <- stats::coef(fit)
  }

  beta
}

fixed_effects <- lapply(
  fits,
  extract_fixed
)

all_terms <- sort(
  unique(
    unlist(
      lapply(
        fixed_effects,
        names
      )
    )
  )
)

beta_matrix <- matrix(
  NA_real_,
  nrow = length(fixed_effects),
  ncol = length(all_terms),
  dimnames = list(
    NULL,
    all_terms
  )
)

for (index in seq_along(fixed_effects)) {
  beta <- fixed_effects[[index]]

  beta_matrix[
    index,
    names(beta)
  ] <- as.numeric(beta)
}

model_summary <- data.frame(
  term = all_terms,
  estimate = apply(
    beta_matrix,
    2,
    median,
    na.rm = TRUE
  ),
  lower_95 = apply(
    beta_matrix,
    2,
    quantile,
    probs = 0.025,
    na.rm = TRUE
  ),
  upper_95 = apply(
    beta_matrix,
    2,
    quantile,
    probs = 0.975,
    na.rm = TRUE
  ),
  n_draws = apply(
    beta_matrix,
    2,
    function(x) {
      sum(is.finite(x))
    }
  ),
  row.names = NULL
)

model_summary <- model_summary[
  order(
    model_summary$term != "(Intercept)",
    model_summary$term
  ),
  ,
  drop = FALSE
]

cat("\nAggregated model terms:\n")
print(
  model_summary,
  row.names = FALSE,
  digits = 4
)

saveRDS(
  model_summary,
  file.path(
    post_dir,
    "panelC_model_summary.rds"
  )
)

# -----------------------------------------------------------------------------
# Prediction grids
# -----------------------------------------------------------------------------

get_reference_levels <- function(draw_data) {
  list(
    group = levels(draw_data$group)[1],
    core = levels(draw_data$CoreID)[1]
  )
}

make_grid_forest <- function(
  draw_data,
  step = prediction_step
) {
  reference <- get_reference_levels(
    draw_data
  )

  expand.grid(
    Forest_z = seq(
      -2.5,
      2.5,
      by = step
    ),
    Altitude_z = 0,
    HumDens_z = 0,
    sex = c(
      "female",
      "male"
    ),
    group = reference$group,
    CoreID = reference$core,
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
}

make_grid_elevation <- function(
  draw_data,
  step = prediction_step
) {
  reference <- get_reference_levels(
    draw_data
  )

  expand.grid(
    Altitude_z = seq(
      -2.5,
      2.5,
      by = step
    ),
    Forest_z = 0,
    HumDens_z = 0,
    sex = c(
      "female",
      "male"
    ),
    group = reference$group,
    CoreID = reference$core,
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
}

make_grid_humdens <- function(
  draw_data,
  step = prediction_step
) {
  reference <- get_reference_levels(
    draw_data
  )

  expand.grid(
    HumDens_z = seq(
      -2.5,
      2.5,
      by = step
    ),
    Forest_z = 0,
    Altitude_z = 0,
    sex = c(
      "female",
      "male"
    ),
    group = reference$group,
    CoreID = reference$core,
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
}

# -----------------------------------------------------------------------------
# Fixed-effect predictions in kilometres
# -----------------------------------------------------------------------------

predict_one_draw <- function(
  fit_object,
  draw_data,
  grid_function,
  variable_name
) {
  if (
    is.null(fit_object$model) ||
    !variable_name %in% names(draw_data)
  ) {
    return(NULL)
  }

  newdata <- grid_function(
    draw_data
  )

  newdata$Altitude_z2 <-
    newdata$Altitude_z^2

  newdata$sex <- factor(
    newdata$sex,
    levels = levels(draw_data$sex)
  )

  newdata$group <- factor(
    newdata$group,
    levels = levels(draw_data$group)
  )

  newdata$CoreID <- factor(
    newdata$CoreID,
    levels = levels(draw_data$CoreID)
  )

  fit <- fit_object$model

  if (fit_object$engine == "glmmTMB") {
    prediction <- try(
      predict(
        fit,
        newdata = newdata,
        type = "response",
        re.form = NA,
        allow.new.levels = TRUE
      ),
      silent = TRUE
    )
  } else if (fit_object$engine == "lmer") {
    prediction_link <- try(
      predict(
        fit,
        newdata = newdata,
        re.form = NA,
        allow.new.levels = TRUE
      ),
      silent = TRUE
    )

    if (inherits(prediction_link, "try-error")) {
      return(NULL)
    }

    prediction <- exp(
      prediction_link
    )
  } else {
    prediction_link <- try(
      predict(
        fit,
        newdata = newdata
      ),
      silent = TRUE
    )

    if (inherits(prediction_link, "try-error")) {
      return(NULL)
    }

    prediction <- exp(
      prediction_link
    )
  }

  if (inherits(prediction, "try-error")) {
    return(NULL)
  }

  if (
    length(prediction) != nrow(newdata) ||
    !any(is.finite(prediction))
  ) {
    return(NULL)
  }

  cbind(
    newdata,
    fit_km = as.numeric(prediction)
  )
}

# -----------------------------------------------------------------------------
# Aggregate marginal predictions across draws
# -----------------------------------------------------------------------------

predict_marginal_effect <- function(
  fits,
  post_by_draw,
  grid_function,
  variable_name
) {
  prediction_list <- vector(
    "list",
    length(fits)
  )

  for (index in seq_along(fits)) {
    prediction_list[[index]] <- predict_one_draw(
      fit_object = fits[[index]],
      draw_data = post_by_draw[[index]],
      grid_function = grid_function,
      variable_name = variable_name
    )
  }

  keep <- !vapply(
    prediction_list,
    is.null,
    logical(1)
  )

  cat(
    variable_name,
    ": predictions obtained for ",
    sum(keep),
    " of ",
    length(fits),
    " fitted draws\n",
    sep = ""
  )

  prediction_list <- prediction_list[
    keep
  ]

  if (!length(prediction_list)) {
    return(NULL)
  }

  predictions <- dplyr::bind_rows(
    prediction_list,
    .id = "fitted_draw"
  )

  predictions %>%
    group_by(
      .data[[variable_name]],
      sex
    ) %>%
    summarise(
      fit_med = median(
        fit_km,
        na.rm = TRUE
      ),
      fit_lo = quantile(
        fit_km,
        0.025,
        na.rm = TRUE
      ),
      fit_hi = quantile(
        fit_km,
        0.975,
        na.rm = TRUE
      ),
      n_draws = sum(
        is.finite(fit_km)
      ),
      .groups = "drop"
    )
}

mfx_forest <- predict_marginal_effect(
  fits = fits,
  post_by_draw = post_by_draw,
  grid_function = make_grid_forest,
  variable_name = "Forest_z"
)

mfx_elevation <- predict_marginal_effect(
  fits = fits,
  post_by_draw = post_by_draw,
  grid_function = make_grid_elevation,
  variable_name = "Altitude_z"
)

mfx_humdens <- predict_marginal_effect(
  fits = fits,
  post_by_draw = post_by_draw,
  grid_function = make_grid_humdens,
  variable_name = "HumDens_z"
)

stopifnot(
  !is.null(mfx_forest),
  !is.null(mfx_elevation),
  !is.null(mfx_humdens),
  nrow(mfx_forest) > 0L,
  nrow(mfx_elevation) > 0L,
  nrow(mfx_humdens) > 0L
)

saveRDS(
  mfx_forest,
  file.path(
    post_dir,
    "panelC_mfx_forest.rds"
  )
)

saveRDS(
  mfx_elevation,
  file.path(
    post_dir,
    "panelC_mfx_elevation.rds"
  )
)

saveRDS(
  mfx_humdens,
  file.path(
    post_dir,
    "panelC_mfx_humdens.rds"
  )
)

# -----------------------------------------------------------------------------
# Plot marginal effects
# -----------------------------------------------------------------------------

sex_colors <- c(
  female = "#1f77b4",
  male = "#e6550d"
)

plot_marginal_effect <- function(
  data,
  x_variable,
  x_label,
  show_y_title = TRUE,
  show_legend = FALSE
) {
  plot_object <- ggplot(
    data,
    aes(
      x = .data[[x_variable]],
      y = fit_med,
      color = sex,
      fill = sex
    )
  ) +
    geom_ribbon(
      aes(
        ymin = fit_lo,
        ymax = fit_hi
      ),
      alpha = 0.25,
      color = NA
    ) +
    geom_line(
      linewidth = 1
    ) +
    scale_color_manual(
      values = sex_colors,
      breaks = c(
        "female",
        "male"
      ),
      labels = c(
        "Female",
        "Male"
      )
    ) +
    scale_fill_manual(
      values = sex_colors,
      breaks = c(
        "female",
        "male"
      ),
      labels = c(
        "Female",
        "Male"
      )
    ) +
    labs(
      x = x_label,
      y = if (show_y_title) {
        "Predicted distance to core (km)"
      } else {
        NULL
      },
      color = "Sex",
      fill = "Sex"
    ) +
    theme_minimal(
      base_size = 13
    ) +
    theme(
      panel.border = element_rect(
        color = "black",
        fill = NA,
        linewidth = 0.1
      ),
      panel.background = element_rect(
        fill = "white",
        color = NA
      ),
      legend.position = if (show_legend) {
        "right"
      } else {
        "none"
      },
      axis.title = element_text(
        size = 13
      ),
      axis.text = element_text(
        size = 11
      )
    )

  if (isTRUE(use_smooth)) {
    plot_object <- plot_object +
      geom_smooth(
        method = "loess",
        span = 0.3,
        se = FALSE,
        linewidth = 1
      )
  }

  plot_object
}

p_forest <- plot_marginal_effect(
  data = mfx_forest,
  x_variable = "Forest_z",
  x_label = "Forest (z)",
  show_y_title = TRUE,
  show_legend = FALSE
)

p_elevation <- plot_marginal_effect(
  data = mfx_elevation,
  x_variable = "Altitude_z",
  x_label = "Elevation",
  show_y_title = TRUE,
  show_legend = FALSE
)

p_humdens <- plot_marginal_effect(
  data = mfx_humdens,
  x_variable = "HumDens_z",
  x_label = "Hum. Density (z)",
  show_y_title = TRUE,
  show_legend = TRUE
)

saveRDS(
  p_forest,
  file.path(
    post_dir,
    "panelC_plot_forest.rds"
  )
)

saveRDS(
  p_elevation,
  file.path(
    post_dir,
    "panelC_plot_elevation.rds"
  )
)

saveRDS(
  p_humdens,
  file.path(
    post_dir,
    "panelC_plot_humdens.rds"
  )
)

# -----------------------------------------------------------------------------
# Combine the three plots into Panel C
# -----------------------------------------------------------------------------

panelC_title <- grid::textGrob(
  "C) Sex-specific marginal effects of habitat on distance to core",
  x = unit(0.01, "npc"),
  hjust = 0,
  gp = grid::gpar(
    fontsize = 15,
    fontface = "plain"
  )
)

panelC_plots <- gridExtra::arrangeGrob(
  grobs = list(
    p_forest,
    p_elevation,
    p_humdens
  ),
  nrow = 1,
  widths = c(
    1,
    1,
    1.18
  )
)

panelC_combined <- gridExtra::arrangeGrob(
  panelC_title,
  panelC_plots,
  ncol = 1,
  heights = unit(
    c(
      0.12,
      1
    ),
    "null"
  )
)

saveRDS(
  panelC_combined,
  file.path(
    post_dir,
    "panelC_combined.rds"
  )
)

save(
  panelC_combined,
  p_forest,
  p_elevation,
  p_humdens,
  mfx_forest,
  mfx_elevation,
  mfx_humdens,
  model_summary,
  file = file.path(
    post_dir,
    "panelC_combined.RData"
  )
)

# -----------------------------------------------------------------------------
# Save PNG and Unicode-safe PDF
# -----------------------------------------------------------------------------

ggsave(
  filename = file.path(
    post_dir,
    "panelC_combined.png"
  ),
  plot = panelC_combined,
  width = 10.5,
  height = 4.1,
  units = "in",
  dpi = 600
)

ggsave(
  filename = file.path(
    post_dir,
    "panelC_combined.pdf"
  ),
  plot = panelC_combined,
  device = cairo_pdf,
  width = 10.5,
  height = 4.1,
  units = "in"
)

# -----------------------------------------------------------------------------
# Final checks
# -----------------------------------------------------------------------------

cat("\nMarginal-prediction ranges:\n")

print(
  rbind(
    Forest = range(
      mfx_forest$fit_med,
      na.rm = TRUE
    ),
    Elevation = range(
      mfx_elevation$fit_med,
      na.rm = TRUE
    ),
    Human_density = range(
      mfx_humdens$fit_med,
      na.rm = TRUE
    )
  )
)

cat(
  "\nPanel C completed.\n",
  "Output directory: ",
  normalizePath(post_dir),
  "\n",
  sep = ""
)