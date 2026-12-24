# Tests for the C++ Newton-Raphson engine

test_that("Newton iteration reaches a mode for ICAR with a shared field", {
  setup <- engine_setup(spatial_car(chain_adjacency(20)))
  res <- engine_fit(setup, icar_priors(setup, 2, 2, 2), beta_share = 0.5)

  expect_true(res$converged)
  expect_gt(res$n_iter, 0)
  expect_true(all(is.finite(res$mode)))
  expect_true(any(res$mode != 0))
  expect_equal(length(res$mode), 2 + 3 * 20)
})

test_that("Newton iteration reaches a mode for ICAR with independent fields", {
  setup <- engine_setup(spatial_car(chain_adjacency(20)))
  res <- engine_fit(setup, icar_priors(setup, NULL, 2, 2))

  expect_true(res$converged)
  expect_true(any(res$mode != 0))
})

test_that("Laplace marginal matches a dense reference computation", {
  n <- 12
  setup <- engine_setup(spatial_car(chain_adjacency(n)), n = n, n_quad = 49)
  md <- setup$md
  si <- setup$si
  priors <- icar_priors(setup, 3, 2, 0.5)
  beta_share <- 0.7
  tau_beta <- 1e-4
  res <- engine_fit(setup, priors, beta_share = beta_share)
  expect_true(res$converged)

  # Latent vector: beta_eco, beta_samp, S_shared, S_eco, S_samp
  A_obs <- as.matrix(si$A_obs)
  A_quad <- as.matrix(si$A_quad)
  zero <- function(A) 0 * A
  D_eco <- cbind(md$X_eco, 0, A_obs, A_obs, zero(A_obs))
  D_pts <- cbind(0, md$Z_samp, beta_share * A_obs, zero(A_obs), A_obs)
  D_quad <- cbind(0, md$Z_quad, beta_share * A_quad, zero(A_quad), A_quad)
  Q_prior <- as.matrix(Matrix::bdiag(diag(tau_beta, 2), priors$shared$Q,
                                     priors$eco$Q, priors$samp$Q))
  k <- nrow(si$constraints)
  log_norm <- 0.5 * (priors$shared$log_det + priors$eco$log_det +
                       priors$samp$log_det) -
    0.5 * 3 * (n - k) * log(2 * pi) + 0.5 * 2 * log(tau_beta / (2 * pi))

  log_joint <- function(x) {
    sum(dpois(md$y, exp(D_eco %*% x), log = TRUE)) +
      sum(D_pts %*% x) - sum(md$quad_weights * exp(D_quad %*% x)) -
      0.5 * sum(x * (Q_prior %*% x)) + log_norm
  }
  x <- res$mode
  H <- crossprod(D_eco, as.vector(exp(D_eco %*% x)) * D_eco) +
    crossprod(D_quad, as.vector(md$quad_weights * exp(D_quad %*% x)) * D_quad) +
    Q_prior
  grad <- crossprod(D_eco, md$y - exp(D_eco %*% x)) + colSums(D_pts) -
    crossprod(D_quad, md$quad_weights * exp(D_quad %*% x)) - Q_prior %*% x

  # Orthonormal basis of the fields that sum to zero
  C_full <- as.matrix(Matrix::bdiag(matrix(0, 0, 2), si$constraints,
                                    si$constraints, si$constraints))
  Z <- qr.Q(qr(t(C_full)), complete = TRUE)[, -seq_len(nrow(C_full))]

  expect_equal(as.vector(C_full %*% x), rep(0, nrow(C_full)), tolerance = 1e-10)
  expect_lt(max(abs(crossprod(Z, grad))), 1e-5)
  log_det <- as.numeric(determinant(crossprod(Z, H %*% Z))$modulus)
  expect_equal(res$log_det_H, log_det, tolerance = 1e-8)
  expect_equal(res$log_marginal,
               log_joint(x) - 0.5 * log_det + 0.5 * ncol(Z) * log(2 * pi),
               tolerance = 1e-8)
})

test_that("ICAR with a shared field is identified when the coupling is zero", {
  # At beta_share = 0 the likelihood only sees S_shared + S_eco, so without
  # constraints the levels of the two fields are free and the Hessian is
  # singular
  setup <- engine_setup(spatial_car(chain_adjacency(20)))
  at <- function(tau_shared) {
    engine_fit(setup, icar_priors(setup, tau_shared, 1, 1), beta_share = 0)
  }
  res <- at(1)
  res_near <- at(1.001)

  expect_true(res$converged)
  expect_true(res_near$converged)
  expect_lt(abs(res$log_marginal - res_near$log_marginal), 0.01)
  for (field in 0:2) {
    expect_lt(abs(sum(res$mode[2 + field * 20 + 1:20])), 1e-10)
  }
})

test_that("Newton iteration converges at extreme hyperparameters", {
  setup <- engine_setup(spatial_car(chain_adjacency(20)))
  for (beta_share in c(0.001, -0.001, 10, -10)) {
    for (tau in c(1e-4, 1e4)) {
      res <- engine_fit(setup, icar_priors(setup, tau, 1, 1),
                        beta_share = beta_share, max_iter = 100L)
      expect_true(res$converged)
      expect_true(is.finite(res$log_marginal))
    }
  }
})

test_that("a Hessian that is not positive definite is reported", {
  setup <- engine_setup(spatial_gp(), n = 10)
  indefinite <- list(Q = -diag(1e6, 10), log_det = 0)
  proper <- list(Q = diag(10), log_det = 0)
  res <- engine_fit(setup, list(eco = indefinite, samp = proper))

  expect_false(res$converged)
  expect_true(is.nan(res$log_marginal))
  expect_length(res$L_flat, 0)
})

test_that("draws satisfy the constraints of the fields", {
  setup <- engine_setup(spatial_car(chain_adjacency(20)))
  res <- engine_fit(setup, icar_priors(setup, 2, 2, 2), beta_share = 0.5)
  draws <- cpp_joint_laplace_sample(res$mode, res$perm, res$L_flat,
                                    res$constraints, res$kriging,
                                    res$n_params, 50L, 1L)

  expect_equal(dim(draws), c(50L, 62L))
  expect_lt(max(abs(draws %*% t(res$constraints))), 1e-10)
  expect_gt(min(apply(draws, 2, sd)), 0)
})

test_that("draws have the covariance of the constrained Laplace approximation", {
  n <- 6
  setup <- engine_setup(spatial_car(chain_adjacency(n)), n = n)
  res <- engine_fit(setup, icar_priors(setup, 2, 3, 4), beta_share = 0.5)
  draws <- cpp_joint_laplace_sample(res$mode, res$perm, res$L_flat,
                                    res$constraints, res$kriging,
                                    res$n_params, 40000L, 1L)

  H <- matrix(res$H_flat, res$n_params)
  Z <- qr.Q(qr(t(res$constraints)), complete = TRUE)
  Z <- Z[, -seq_len(nrow(res$constraints))]
  covariance <- Z %*% solve(crossprod(Z, H %*% Z), t(Z))
  scale <- sqrt(outer(diag(covariance), diag(covariance)))

  expect_lt(max(abs(cov(draws) - covariance) / scale), 0.03)
  expect_lt(max(abs(colMeans(draws) - res$mode) / sqrt(diag(covariance))), 0.03)
})

test_that("the factor of the Hessian reproduces it in the returned ordering", {
  setup <- engine_setup(spatial_car(chain_adjacency(20)))
  res <- engine_fit(setup, icar_priors(setup, 2, 2, 2), beta_share = 0.5)
  p <- res$n_params
  L <- matrix(res$L_flat, p, byrow = TRUE)
  P <- matrix(res$H_flat, p) + crossprod(res$constraints)
  idx <- res$perm + 1L

  expect_equal(sort(idx), seq_len(p))
  expect_equal(tcrossprod(L), P[idx, idx], tolerance = 1e-10)
})

test_that("the factor of an SPDE model stays sparse", {
  skip_if_not_installed("fmesher")
  setup <- engine_setup(spatial_spde(), n_quad = 1000)
  prior <- setup$si$precision(stats::setNames(setup$si$hyper$init,
                                              setup$si$hyper$name))
  fill <- function(priors, beta_share) {
    res <- engine_fit(setup, priors, beta_share)
    expect_true(res$converged)
    p <- res$n_params
    mean(res$L_flat != 0) * 2 * p / (p + 1)
  }

  expect_lt(fill(list(eco = prior, samp = prior), 0), 0.15)
  expect_lt(fill(list(shared = prior, eco = prior, samp = prior), 0.5), 0.3)
})
