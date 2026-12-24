#' Prepare spatial structure for the Laplace engine
#'
#' S3 generic that dispatches on the spatial specification. Every method
#' describes one latent spatial field in the same terms, so that the engine
#' does not depend on the kind of field:
#'
#' \describe{
#'   \item{n_spatial}{Number of basis functions (locations, areas or mesh
#'     vertices).}
#'   \item{A_obs, A_quad}{Sparse projections from the basis functions to the
#'     observations and to the quadrature points, whose first rows are the
#'     observations.}
#'   \item{constraints}{Matrix with one row per linear constraint
#'     \code{constraints \%*\% field = 0}.}
#'   \item{hyper}{Data frame of the hyperparameters of one field on the
#'     optimisation scale: \code{name}, \code{init}, \code{lower},
#'     \code{upper}.}
#'   \item{precision}{Function of the named hyperparameter vector returning
#'     \code{list(Q, log_det)}: the dense prior precision and its
#'     log-determinant on the subspace that the constraints leave free, or
#'     \code{NULL} when the prior does not exist at these values.}
#'   \item{natural}{Function of the named hyperparameter vector returning the
#'     hyperparameters on their natural scale.}
#' }
#'
#' @keywords internal
prepare_spatial_structure <- function(spatial, model_data) {
  UseMethod("prepare_spatial_structure")
}

#' @exportS3Method
prepare_spatial_structure.spjam_spatial_gp <- function(spatial, model_data) {
  locs <- unique(model_data$locations)
  n <- nrow(locs)
  nu <- spatial$nu
  dist_mat <- as.matrix(dist(locs))
  max_dist <- max(dist_mat)
  A_obs <- index_projection(nearest_row(model_data$locations, locs), n)
  A_grid <- index_projection(nearest_row(grid_locations(model_data), locs), n)

  list(
    type = "gp",
    n_spatial = n,
    A_obs = A_obs,
    A_quad = rbind(A_obs, A_grid),
    constraints = matrix(0, 0, n),
    hyper = hyper_table(
      log_range = c(log(default_range(dist_mat)), log(1e-4), log(max_dist * 2)),
      log_sigma = c(0, log(1e-4), log(100))
    ),
    precision = function(theta) {
      covariance_precision(
        matern_covariance(dist_mat, exp(theta[["log_range"]]),
                          exp(theta[["log_sigma"]]), nu)
      )
    },
    natural = function(theta) {
      c(range = exp(theta[["log_range"]]), sigma = exp(theta[["log_sigma"]]))
    }
  )
}

#' @exportS3Method
prepare_spatial_structure.spjam_spatial_car <- function(spatial, model_data) {
  W <- as_adjacency_matrix(spatial$adjacency)
  n <- nrow(W)
  D <- diag(rowSums(W), n)

  if (spatial$car_type == "proper") {
    if (any(rowSums(W) == 0)) {
      stop("spatial_car(type = 'proper') requires every area to have at least ",
           "one neighbour", call. = FALSE)
    }
    constraints <- matrix(0, 0, n)
    hyper <- hyper_table(
      log_tau = c(0, log(1e-4), log(1e4)),
      logit_alpha = c(0, stats::qlogis(0.001), stats::qlogis(0.999))
    )
    # Q = tau * (D - alpha * W) is positive definite for 0 < alpha < 1
    precision <- function(theta) {
      tau <- exp(theta[["log_tau"]])
      M <- D - stats::plogis(theta[["logit_alpha"]]) * W
      list(Q = tau * M, log_det = n * log(tau) + log_determinant(M))
    }
    natural <- function(theta) {
      c(tau = exp(theta[["log_tau"]]),
        alpha = stats::plogis(theta[["logit_alpha"]]))
    }
  } else {
    # Q = tau * (D - W) leaves the level of every connected component free;
    # a sum-to-zero constraint per component identifies it
    Q_struct <- D - W
    constraints <- component_constraints(W)
    rank <- n - nrow(constraints)
    log_pdet <- log_determinant(Q_struct + crossprod(constraints)) -
      sum(log(rowSums(constraints)))
    hyper <- hyper_table(log_tau = c(0, log(1e-4), log(1e4)))
    precision <- function(theta) {
      tau <- exp(theta[["log_tau"]])
      list(Q = tau * Q_struct, log_det = rank * log(tau) + log_pdet)
    }
    natural <- function(theta) c(tau = exp(theta[["log_tau"]]))
  }

  c(
    list(type = "car", car_type = spatial$car_type, n_spatial = n),
    areal_projections(model_data, n),
    list(constraints = constraints, hyper = hyper, precision = precision,
         natural = natural)
  )
}

#' @exportS3Method
prepare_spatial_structure.spjam_spatial_bym2 <- function(spatial, model_data) {
  W <- as_adjacency_matrix(spatial$adjacency)
  n <- nrow(W)
  R_struct <- scaled_icar_covariance(W)
  I_n <- diag(n)

  c(
    list(type = "bym2", n_spatial = n),
    areal_projections(model_data, n),
    list(
      constraints = matrix(0, 0, n),
      hyper = hyper_table(
        log_sigma = c(0, log(1e-4), log(100)),
        logit_phi = c(0, stats::qlogis(0.001), stats::qlogis(0.999))
      ),
      # field = sigma * (sqrt(1 - phi) * iid + sqrt(phi) * scaled ICAR)
      precision = function(theta) {
        sigma <- exp(theta[["log_sigma"]])
        phi <- stats::plogis(theta[["logit_phi"]])
        covariance_precision(sigma^2 * ((1 - phi) * I_n + phi * R_struct))
      },
      natural = function(theta) {
        c(sigma = exp(theta[["log_sigma"]]),
          phi = stats::plogis(theta[["logit_phi"]]))
      }
    )
  )
}

#' @exportS3Method
prepare_spatial_structure.spjam_spatial_spde <- function(spatial, model_data) {
  if (!requireNamespace("fmesher", quietly = TRUE)) {
    stop("fmesher package required for spatial_spde(). Install with: ",
         "install.packages('fmesher')", call. = FALSE)
  }
  locs <- unique(model_data$locations)
  dist_mat <- as.matrix(dist(locs))
  max_dist <- max(dist_mat)

  mesh <- spatial$mesh
  if (is.null(mesh)) {
    # The mesh covers the integration region of the sampling process. Its
    # vertices do not depend on where the observations lie: a vertex at every
    # observation lets the field rise at the points alone, which reads as
    # clustering of the sampling locations.
    mesh <- fmesher::fm_mesh_2d(
      loc.domain = region_corners(model_data$locations),
      max.edge = c(0.1, 0.3) * max_dist
    )
  } else if (!inherits(mesh, "fm_mesh_2d")) {
    stop("'mesh' must be a mesh created by fmesher::fm_mesh_2d()",
         call. = FALSE)
  }
  n <- mesh$n

  A_obs <- mesh_projection(mesh, model_data$locations, "observation locations")
  A_grid <- mesh_projection(mesh, grid_locations(model_data),
                            "quadrature points of the sampling process")

  fem <- fmesher::fm_fem(mesh, order = 2)

  list(
    type = "spde",
    n_spatial = n,
    mesh = mesh,
    A_obs = A_obs,
    A_quad = rbind(A_obs, A_grid),
    constraints = matrix(0, 0, n),
    hyper = hyper_table(
      log_range = c(log(default_range(dist_mat)), log(max_dist * 1e-3),
                    log(max_dist * 2)),
      log_sigma = c(0, log(1e-4), log(100))
    ),
    precision = function(theta) {
      spde_precision(fem, exp(theta[["log_range"]]), exp(theta[["log_sigma"]]))
    },
    natural = function(theta) {
      c(range = exp(theta[["log_range"]]), sigma = exp(theta[["log_sigma"]]))
    }
  )
}

#' Hyperparameter table of one spatial field
#'
#' @param ... Named vectors \code{c(init, lower, upper)}, one per
#'   hyperparameter on the optimisation scale.
#' @keywords internal
hyper_table <- function(...) {
  spec <- list(...)
  data.frame(
    name = as.character(names(spec)),
    init = vapply(spec, `[`, numeric(1), 1L),
    lower = vapply(spec, `[`, numeric(1), 2L),
    upper = vapply(spec, `[`, numeric(1), 3L),
    row.names = NULL,
    stringsAsFactors = FALSE
  )
}

#' Starting value of a correlation range: half the median distance between
#' distinct locations
#' @keywords internal
default_range <- function(dist_mat) {
  median(dist_mat[dist_mat > 0]) * 0.5
}

#' Index of the nearest row of `targets` for every row of `points`
#' @keywords internal
nearest_row <- function(points, targets) {
  vapply(seq_len(nrow(points)), function(i) {
    which.min((targets[, 1] - points[i, 1])^2 + (targets[, 2] - points[i, 2])^2)
  }, integer(1))
}

#' Projection matrix that picks basis function `idx[i]` for row `i`
#' @keywords internal
index_projection <- function(idx, n_spatial) {
  sparseMatrix(i = seq_along(idx), j = idx, x = 1,
               dims = c(length(idx), n_spatial))
}

#' Locations of the quadrature points that are not observations
#' @keywords internal
grid_locations <- function(model_data) {
  model_data$quad_locations[-seq_len(nrow(model_data$locations)), , drop = FALSE]
}

#' Projections of an areal field
#'
#' Observation \code{i} lies in area \code{i}. A grid point of the quadrature
#' takes the area of the nearest observation.
#' @keywords internal
areal_projections <- function(model_data, n_areas) {
  A_obs <- index_projection(seq_len(nrow(model_data$locations)), n_areas)
  A_grid <- index_projection(
    nearest_row(grid_locations(model_data), model_data$locations), n_areas
  )
  list(A_obs = A_obs, A_quad = rbind(A_obs, A_grid))
}

#' Projection from mesh vertices to points, which must lie inside the mesh
#' @keywords internal
mesh_projection <- function(mesh, points, what) {
  A <- fmesher::fm_basis(mesh, loc = points)
  outside <- abs(Matrix::rowSums(A) - 1) > 1e-8
  if (any(outside)) {
    stop(sprintf(paste0("%d of the %s lie outside the mesh; the mesh must ",
                        "cover the bounding box of the locations extended by ",
                        "10%% on every side"),
                 sum(outside), what), call. = FALSE)
  }
  A
}

#' Symmetric 0/1 adjacency matrix with zero diagonal
#' @keywords internal
as_adjacency_matrix <- function(adjacency) {
  W <- (as.matrix(adjacency) != 0) * 1
  dimnames(W) <- NULL
  diag(W) <- 0
  if (!isSymmetric(W)) {
    stop("'adjacency' must be symmetric: if area i neighbours area j, ",
         "area j neighbours area i", call. = FALSE)
  }
  W
}

#' Connected component of every node of an adjacency graph
#' @keywords internal
graph_components <- function(W) {
  n <- nrow(W)
  comp <- integer(n)
  current <- 0L
  for (start in seq_len(n)) {
    if (comp[start] != 0L) next
    current <- current + 1L
    frontier <- start
    comp[start] <- current
    while (length(frontier) > 0) {
      reached <- which(colSums(W[frontier, , drop = FALSE]) > 0 & comp == 0L)
      comp[reached] <- current
      frontier <- reached
    }
  }
  comp
}

#' Sum-to-zero constraints, one row per connected component
#' @keywords internal
component_constraints <- function(W) {
  comp <- graph_components(W)
  outer(seq_len(max(comp)), comp, "==") * 1
}

#' Covariance of a scaled intrinsic CAR field
#'
#' Generalised inverse of the ICAR structure matrix \code{D - W} under a
#' sum-to-zero constraint per connected component, scaled within each
#' component so that the geometric mean of the marginal variances is one
#' (Sorbye and Rue 2014; Riebler et al. 2016). An area without neighbours gets
#' unit variance (Freni-Sterrantino et al. 2018).
#' @keywords internal
scaled_icar_covariance <- function(W) {
  n <- nrow(W)
  comp <- graph_components(W)
  R <- matrix(0, n, n)
  for (k in seq_len(max(comp))) {
    idx <- which(comp == k)
    m <- length(idx)
    if (m == 1L) {
      R[idx, idx] <- 1
      next
    }
    Wk <- W[idx, idx, drop = FALSE]
    Qk <- diag(rowSums(Wk), m) - Wk
    # (Q + 11')^{-1} equals the generalised inverse plus 11' / m^2
    G <- solve(Qk + 1) - 1 / m^2
    R[idx, idx] <- G / exp(mean(log(diag(G))))
  }
  R
}

#' Matern covariance matrix with smoothness 0.5, 1.5 or 2.5
#' @keywords internal
matern_covariance <- function(dist_mat, range, sigma, nu) {
  if (nu <= 0.75) {
    C <- exp(-dist_mat / range)
  } else if (nu <= 2.0) {
    r <- sqrt(3) * dist_mat / range
    C <- (1 + r) * exp(-r)
  } else {
    r <- sqrt(5) * dist_mat / range
    C <- (1 + r + r^2 / 3) * exp(-r)
  }
  # Small nugget for numerical stability
  sigma^2 * C + diag(1e-6, nrow(dist_mat))
}

#' Precision and its log-determinant from a covariance matrix
#'
#' Returns \code{NULL} if the covariance is not numerically positive definite.
#' @keywords internal
covariance_precision <- function(C) {
  U <- tryCatch(chol(C), error = function(e) NULL)
  if (is.null(U)) {
    return(NULL)
  }
  list(Q = chol2inv(U), log_det = -2 * sum(log(diag(U))))
}

#' Log-determinant of a symmetric positive definite matrix
#' @keywords internal
log_determinant <- function(M) {
  as.numeric(determinant(M, logarithm = TRUE)$modulus)
}

#' SPDE precision of a Matern field with smoothness 1 on a mesh
#'
#' \code{Q = tau^2 * (kappa^4 * C + 2 * kappa^2 * G1 + G2)} (Lindgren, Rue and
#' Lindstrom 2011, alpha = 2 in two dimensions), with
#' \code{kappa = sqrt(8) / range} and \code{tau} chosen so that the marginal
#' standard deviation is \code{sigma}.
#'
#' @param fem Finite element matrices from \code{fmesher::fm_fem(mesh, order = 2)}.
#' @keywords internal
spde_precision <- function(fem, range, sigma) {
  kappa <- sqrt(8) / range
  tau2 <- 1 / (4 * pi * kappa^2 * sigma^2)
  Q <- Matrix::forceSymmetric(
    tau2 * (kappa^4 * fem$c0 + 2 * kappa^2 * fem$g1 + fem$g2)
  )
  log_det <- tryCatch(
    as.numeric(Matrix::determinant(Q, logarithm = TRUE)$modulus),
    error = function(e) NA_real_
  )
  if (!is.finite(log_det)) {
    return(NULL)
  }
  list(Q = as.matrix(Q), log_det = log_det)
}

#' Compressed row storage of a sparse matrix (0-based column indices)
#' @keywords internal
sparse_rows <- function(A) {
  A <- as(as(as(A, "dMatrix"), "generalMatrix"), "RsparseMatrix")
  list(row_ptr = A@p, col_idx = A@j, vals = A@x)
}
