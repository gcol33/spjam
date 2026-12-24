#' Prepare model data for C++ backend
#'
#' Parses formulas into design matrices, extracts locations, and generates
#' quadrature points for the LGCP sampling process.
#'
#' @keywords internal
prepare_model_data <- function(formula, data, locations, family,
                                sampling_spec) {
  # ----------------------------------------------------------------
  # 1. Extract locations
  # ----------------------------------------------------------------
  if (inherits(locations, "formula")) {
    loc_vars <- all.vars(locations)
    loc_mat <- as.matrix(data[, loc_vars, drop = FALSE])
  } else {
    loc_mat <- as.matrix(locations)
  }
  colnames(loc_mat) <- c("x", "y")
  if (!is.numeric(loc_mat) || any(!is.finite(loc_mat))) {
    stop("locations must be numeric without missing or non-finite values",
         call. = FALSE)
  }

  # ----------------------------------------------------------------
  # 2. Build ecological design matrix
  # ----------------------------------------------------------------
  eco_terms <- terms(formula$ecological, data = data)
  eco_mf <- model.frame(eco_terms, data = data, na.action = na.pass)
  X_eco <- model.matrix(eco_terms, data = eco_mf)
  if (anyNA(X_eco)) {
    stop("covariates of the ecological formula contain missing values",
         call. = FALSE)
  }

  # Response variable
  response_name <- all.vars(formula$ecological)[1]
  y <- data[[response_name]]
  n_trials <- rep(1, length(y))
  if (family$family == "binomial") {
    # cbind(success, failure), otherwise one trial per observation
    resp_expr <- formula$ecological[[2]]
    if (is.call(resp_expr) && identical(resp_expr[[1]], quote(cbind))) {
      y <- eval(resp_expr[[2]], data)
      n_trials <- y + eval(resp_expr[[3]], data)
    }
  }
  if (!is.numeric(y) || !is.numeric(n_trials)) {
    stop(sprintf("response variable '%s' must be numeric", response_name),
         call. = FALSE)
  }
  if (any(!is.finite(y)) || any(!is.finite(n_trials))) {
    stop(sprintf("response variable '%s' contains missing or non-finite values",
                 response_name), call. = FALSE)
  }
  if (any(y < 0) || any(y != round(y)) || any(n_trials != round(n_trials))) {
    stop(sprintf("response variable '%s' must contain non-negative whole numbers",
                 response_name), call. = FALSE)
  }
  if (family$family == "binomial" && any(y > n_trials)) {
    stop(sprintf(paste0("binomial response '%s' exceeds the number of trials; ",
                        "use 0/1 values or cbind(successes, failures)"),
                 response_name), call. = FALSE)
  }
  y_int <- as.integer(y)
  n_trials <- as.integer(n_trials)

  # ----------------------------------------------------------------
  # 3. Build sampling design matrix
  # ----------------------------------------------------------------
  samp_terms <- terms(formula$sampling, data = data)
  samp_mf <- model.frame(samp_terms, data = data, na.action = na.pass)
  Z_samp <- model.matrix(samp_terms, data = samp_mf)
  if (anyNA(Z_samp)) {
    stop("covariates of the sampling formula contain missing values",
         call. = FALSE)
  }

  # ----------------------------------------------------------------
  # 4. Generate quadrature points for LGCP
  # ----------------------------------------------------------------
  quad <- generate_quadrature(loc_mat, sampling_spec, Z_samp)

  list(
    y = y_int,
    n_trials = n_trials,
    X_eco = X_eco,
    Z_samp = Z_samp,
    Z_quad = quad$Z_quad,
    quad_weights = quad$weights,
    quad_locations = quad$locations,
    locations = loc_mat,
    p_eco = ncol(X_eco),
    p_samp = ncol(Z_samp)
  )
}

#' Integration region of the sampling process
#'
#' Bounding box of the locations extended by 10% on every side.
#'
#' @return \code{region_bounds()}: list with the vectors \code{lower} and
#'   \code{upper}. \code{region_corners()}: matrix of the four corners.
#' @keywords internal
region_bounds <- function(loc_mat) {
  lower <- apply(loc_mat, 2, min)
  upper <- apply(loc_mat, 2, max)
  buffer <- 0.1 * (upper - lower)
  list(lower = unname(lower - buffer), upper = unname(upper + buffer))
}

#' @rdname region_bounds
#' @keywords internal
region_corners <- function(loc_mat) {
  b <- region_bounds(loc_mat)
  cbind(c(b$lower[1], b$upper[1], b$upper[1], b$lower[1]),
        c(b$lower[2], b$lower[2], b$upper[2], b$upper[2]))
}

#' Generate quadrature points for LGCP integral
#'
#' Berman-Turner rule (Berman and Turner 1992; Baddeley and Turner 2000): the
#' region is divided into equal grid cells, the quadrature points are the
#' observations followed by the cell centres, and the area of a cell is shared
#' equally by the quadrature points in it. Every observation has a positive
#' weight, so the intensity at an observation always enters the integral and
#' the likelihood is bounded however rough the field is.
#'
#' @return List with \code{locations} (the first \code{nrow(loc_mat)} rows are
#'   the observations), \code{Z_quad} and \code{weights}.
#' @keywords internal
generate_quadrature <- function(loc_mat, sampling_spec, Z_samp) {
  n_side <- ceiling(sqrt(sampling_spec$integration_points %||% 1000L))

  region <- region_bounds(loc_mat)
  lower <- region$lower
  width <- (region$upper - lower) / n_side
  if (any(width <= 0)) {
    stop("the locations have no extent in one of the two coordinates, so ",
         "their bounding box has no area to integrate the sampling ",
         "intensity over", call. = FALSE)
  }

  centres <- as.matrix(expand.grid(
    x = lower[1] + (seq_len(n_side) - 0.5) * width[1],
    y = lower[2] + (seq_len(n_side) - 0.5) * width[2]
  ))

  # Grid cell of every observation, numbered like the rows of `centres`
  col <- floor((loc_mat[, 1] - lower[1]) / width[1])
  row <- floor((loc_mat[, 2] - lower[2]) / width[2])
  cell <- c(1 + col + n_side * row, seq_len(n_side^2))
  weights <- prod(width) / tabulate(cell, n_side^2)[cell]

  # Covariates at a cell centre are those of the nearest observation
  Z_grid <- Z_samp[nearest_row(centres, loc_mat), , drop = FALSE]

  list(
    locations = rbind(unname(loc_mat), unname(centres)),
    Z_quad = rbind(Z_samp, Z_grid),
    weights = weights
  )
}
