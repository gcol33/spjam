#' Gaussian Process Spatial Specification
#'
#' @description
#' Specifies a Gaussian process spatial effect with Matérn covariance.
#'
#' @param range_prior Prior on the practical range. See \code{\link{prior_pc_range}}.
#' @param sigma_prior Prior on the marginal standard deviation.
#' @param nu Smoothness parameter (0.5, 1.5, or 2.5). Default 1.5.
#'
#' @return A \code{spjam_spatial} object of type "gp".
#'
#' @export
spatial_gp <- function(range_prior = NULL,
                       sigma_prior = NULL,
                       nu = 1.5) {
  structure(
    list(
      type = "gp",
      range_prior = range_prior,
      sigma_prior = sigma_prior,
      nu = nu
    ),
    class = c("spjam_spatial_gp", "spjam_spatial")
  )
}

#' SPDE Spatial Approximation
#'
#' @description
#' Specifies an SPDE (stochastic partial differential equation) approximation
#' to a Gaussian process for computational efficiency with large datasets.
#' The field is a Matérn field with smoothness 1, represented on the vertices
#' of a triangular mesh (Lindgren, Rue and Lindström 2011). Requires the
#' \pkg{fmesher} package.
#'
#' @param mesh A mesh created by \code{fmesher::fm_mesh_2d()}. It must cover
#'   the bounding box of the locations extended by 10% on every side, which
#'   is the integration region of the sampling process. If \code{NULL}, a
#'   mesh of this region is built, with edges of at most a tenth of the largest
#'   distance between locations. Vertices placed at the observations
#'   (\code{loc} in \code{fmesher::fm_mesh_2d()}) are not advisable: the field
#'   can then rise at the observations alone, which inflates the variance of
#'   the sampling field.
#' @param range_prior Prior on the practical range.
#' @param sigma_prior Prior on the marginal standard deviation.
#'
#' @return A \code{spjam_spatial} object of type "spde".
#'
#' @export
spatial_spde <- function(mesh = NULL,
                         range_prior = NULL,
                         sigma_prior = NULL) {
  structure(
    list(
      type = "spde",
      mesh = mesh,
      range_prior = range_prior,
      sigma_prior = sigma_prior
    ),
    class = c("spjam_spatial_spde", "spjam_spatial")
  )
}

#' CAR Spatial Specification
#'
#' @description
#' Specifies a conditional autoregressive (CAR) spatial effect for areal data.
#' Row \code{i} of \code{data} is area \code{i} of the adjacency matrix.
#'
#' @param adjacency Adjacency matrix or neighborhood list.
#' @param type Type of CAR: "icar" (intrinsic) or "proper".
#'
#' @details
#' With \eqn{W} the adjacency matrix and \eqn{D} the diagonal matrix of the
#' numbers of neighbours, the intrinsic CAR has precision
#' \eqn{\tau (D - W)}. It leaves the level of the field free, so the field
#' sums to zero within every connected group of areas. The proper CAR has
#' precision \eqn{\tau (D - \alpha W)} with a spatial dependence parameter
#' \eqn{0 < \alpha < 1} that is estimated, and requires every area to have
#' at least one neighbour.
#'
#' @return A \code{spjam_spatial} object of type "car".
#'
#' @export
spatial_car <- function(adjacency = NULL, type = c("icar", "proper")) {
  type <- match.arg(type)
  structure(
    list(
      type = "car",
      car_type = type,
      adjacency = adjacency
    ),
    class = c("spjam_spatial_car", "spjam_spatial")
  )
}

#' BYM2 Spatial Specification
#'
#' @description
#' Specifies a BYM2 (Besag-York-Mollié 2) spatial effect combining
#' structured and unstructured components with a mixing parameter.
#' Row \code{i} of \code{data} is area \code{i} of the adjacency matrix.
#'
#' @details
#' The field is \eqn{\sigma (\sqrt{1 - \phi}\, v + \sqrt{\phi}\, u)}
#' (Riebler et al. 2016), where \eqn{v} is independent standard normal noise
#' and \eqn{u} is an intrinsic CAR field scaled so that the geometric mean of
#' its marginal variances is one within every connected group of areas.
#' \eqn{\sigma} is the marginal standard deviation and \eqn{\phi} the
#' proportion of variance that is spatially structured; both are estimated.
#'
#' @param adjacency Adjacency matrix or neighborhood list.
#' @param phi_prior Prior on the mixing parameter (proportion structured).
#'
#' @return A \code{spjam_spatial} object of type "bym2".
#'
#' @export
spatial_bym2 <- function(adjacency = NULL, phi_prior = NULL) {
  structure(
    list(
      type = "bym2",
      adjacency = adjacency,
      phi_prior = phi_prior
    ),
    class = c("spjam_spatial_bym2", "spjam_spatial")
  )
}

#' @export
print.spjam_spatial <- function(x, ...) {
  cat("spjam spatial specification:", x$type, "\n")
  invisible(x)
}
