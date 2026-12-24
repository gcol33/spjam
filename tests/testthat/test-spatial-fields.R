# Tests for the prior precision of the spatial fields

# Two chains of 4 and 3 areas and one area without neighbours
split_adjacency <- function() {
  adj <- matrix(0, 8, 8)
  adj[1:4, 1:4] <- chain_adjacency(4)
  adj[5:7, 5:7] <- chain_adjacency(3)
  adj
}

test_that("connected components of an adjacency graph are found", {
  expect_equal(graph_components(chain_adjacency(5)), rep(1L, 5))
  expect_equal(graph_components(split_adjacency()),
               c(1L, 1L, 1L, 1L, 2L, 2L, 2L, 3L))
  expect_equal(component_constraints(split_adjacency()),
               rbind(c(1, 1, 1, 1, 0, 0, 0, 0),
                     c(0, 0, 0, 0, 1, 1, 1, 0),
                     c(0, 0, 0, 0, 0, 0, 0, 1)))
})

test_that("adjacency must be symmetric", {
  adj <- chain_adjacency(4)
  adj[1, 2] <- 0
  expect_error(as_adjacency_matrix(adj), "must be symmetric")
  expect_equal(as_adjacency_matrix(2 * chain_adjacency(4) + diag(4)),
               chain_adjacency(4))
})

test_that("intrinsic CAR precision has the log-determinant of its free subspace", {
  for (adj in list(chain_adjacency(6), split_adjacency())) {
    setup <- engine_setup(spatial_car(adj), n = nrow(adj))
    prior <- setup$si$precision(c(log_tau = log(2.5)))
    eig <- eigen(prior$Q, symmetric = TRUE, only.values = TRUE)$values
    n_free <- nrow(adj) - nrow(setup$si$constraints)

    expect_equal(prior$Q, 2.5 * (diag(rowSums(adj)) - adj))
    expect_equal(prior$log_det, sum(log(eig[seq_len(n_free)])))
    expect_equal(as.vector(prior$Q %*% t(setup$si$constraints)),
                 rep(0, length(setup$si$constraints)))
  }
})

test_that("proper CAR precision is tau * (D - alpha * W)", {
  adj <- chain_adjacency(6)
  setup <- engine_setup(spatial_car(adj, type = "proper"), n = 6)
  theta <- c(log_tau = log(3), logit_alpha = qlogis(0.8))
  prior <- setup$si$precision(theta)

  expect_equal(prior$Q, 3 * (diag(rowSums(adj)) - 0.8 * adj))
  expect_equal(prior$log_det, as.numeric(determinant(prior$Q)$modulus))
  expect_equal(nrow(setup$si$constraints), 0)
  expect_equal(setup$si$natural(theta), c(tau = 3, alpha = 0.8))

  expect_error(
    engine_setup(spatial_car(split_adjacency(), type = "proper"), n = 8),
    "requires every area to have at least one neighbour"
  )
})

test_that("scaled ICAR covariance has unit geometric mean variance per component", {
  adj <- split_adjacency()
  R <- scaled_icar_covariance(adj)

  expect_equal(exp(mean(log(diag(R)[1:4]))), 1)
  expect_equal(exp(mean(log(diag(R)[5:7]))), 1)
  expect_equal(R[8, 8], 1)
  # Sum-to-zero within a component, no covariance between components
  expect_equal(rowSums(R[1:4, 1:4]), rep(0, 4))
  expect_equal(max(abs(R[1:4, 5:8])), 0)

  # Generalised inverse of the scaled structure matrix
  Q <- diag(rowSums(adj[1:4, 1:4])) - adj[1:4, 1:4]
  scale <- R[1, 1] / pseudo_inverse(Q)[1, 1]
  expect_equal(R[1:4, 1:4], scale * pseudo_inverse(Q))
})

test_that("BYM2 covariance mixes unstructured and scaled structured variance", {
  adj <- chain_adjacency(6)
  setup <- engine_setup(spatial_bym2(adj), n = 6)
  R <- scaled_icar_covariance(adj)
  theta <- c(log_sigma = log(2), logit_phi = qlogis(0.3))
  prior <- setup$si$precision(theta)
  covariance <- 4 * (0.7 * diag(6) + 0.3 * R)

  expect_equal(solve(prior$Q), covariance)
  expect_equal(prior$log_det, -as.numeric(determinant(covariance)$modulus))
  expect_equal(nrow(setup$si$constraints), 0)
  expect_equal(setup$si$natural(theta), c(sigma = 2, phi = 0.3))
})

test_that("Matern precision inverts the covariance with its nugget", {
  setup <- engine_setup(spatial_gp(nu = 0.5), n = 8)
  theta <- c(log_range = log(1.5), log_sigma = log(0.8))
  prior <- setup$si$precision(theta)
  d <- as.matrix(dist(unique(setup$md$locations)))
  covariance <- 0.64 * exp(-d / 1.5) + diag(1e-6, 8)

  expect_equal(solve(prior$Q), covariance, ignore_attr = TRUE)
  expect_equal(prior$log_det, -as.numeric(determinant(covariance)$modulus))
})

test_that("SPDE precision gives the requested marginal standard deviation", {
  skip_if_not_installed("fmesher")
  mesh <- fmesher::fm_mesh_2d(
    loc.domain = cbind(c(0, 10, 10, 0), c(0, 0, 10, 10)),
    max.edge = c(0.5, 2), offset = c(1, 5)
  )
  fem <- fmesher::fm_fem(mesh, order = 2)
  prior <- spde_precision(fem, range = 3, sigma = 1.7)
  sd_field <- sqrt(diag(solve(prior$Q)))
  inside <- mesh$loc[, 1] > 2 & mesh$loc[, 1] < 8 &
    mesh$loc[, 2] > 2 & mesh$loc[, 2] < 8

  expect_equal(median(sd_field[inside]), 1.7, tolerance = 0.05)
  expect_equal(prior$log_det, as.numeric(determinant(prior$Q)$modulus))

  # Correlation near 0.14 at a distance equal to the range (Matern, nu = 1)
  covariance <- solve(prior$Q)
  centre <- which.min((mesh$loc[, 1] - 5)^2 + (mesh$loc[, 2] - 5)^2)
  d <- sqrt((mesh$loc[, 1] - mesh$loc[centre, 1])^2 +
              (mesh$loc[, 2] - mesh$loc[centre, 2])^2)
  at_range <- which(abs(d - 3) < 0.15)
  corr <- covariance[centre, at_range] /
    sqrt(covariance[centre, centre] * diag(covariance)[at_range])
  expect_equal(mean(corr), 0.14, tolerance = 0.2)
})
