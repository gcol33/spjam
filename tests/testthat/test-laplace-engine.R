# Tests for the C++ Newton-Raphson engine

chain_adjacency <- function(n) {
  adj <- matrix(0, n, n)
  idx <- cbind(seq_len(n - 1), seq_len(n - 1) + 1)
  adj[idx] <- 1
  adj[idx[, 2:1]] <- 1
  adj
}

icar_engine_fit <- function(latent_type) {
  set.seed(1)
  n <- 20
  dat <- data.frame(
    abundance = rpois(n, 5),
    x = runif(n, 0, 3),
    y = runif(n, 0, 3)
  )
  md <- prepare_model_data(spjam_formula(abundance ~ 1), dat, ~ x + y,
                           spjam_family("poisson"), sampling_lgcp(100))
  csr <- adjacency_to_csr(chain_adjacency(n))

  cpp_joint_laplace_fit(
    y = md$y, n_trials = md$n_trials, X_eco = md$X_eco, family = "poisson",
    phi_overdispersion = 1, Z_samp = md$Z_samp, Z_quad = md$Z_quad,
    quad_weights = md$quad_weights, quad_spatial_idx = md$quad_spatial_idx,
    spatial_type = 1L, obs_spatial_idx = md$obs_spatial_idx,
    gp_L_shared_flat = numeric(0), gp_L_eco_flat = numeric(0),
    gp_L_samp_flat = numeric(0),
    adj_row_ptr = csr$row_ptr, adj_col_idx = csr$col_idx,
    n_neighbors_vec = csr$n_neighbors,
    tau_shared = 2, tau_eco = 2, tau_samp = 2,
    spde_Q_row_ptr = integer(0), spde_Q_col_idx = integer(0),
    spde_Q_shared_vals = numeric(0), spde_Q_eco_vals = numeric(0),
    spde_Q_samp_vals = numeric(0),
    latent_type = latent_type, beta_share = 0.5,
    p_eco = 1L, p_samp = 1L, n_spatial = n,
    tau_beta = 1e-4, max_iter = 50L, tol = 1e-6
  )
}

test_that("Newton iteration reaches a mode for ICAR with a shared field", {
  res <- icar_engine_fit(latent_type = 0L)

  expect_true(res$converged)
  expect_gt(res$n_iter, 0)
  expect_true(all(is.finite(res$mode)))
  expect_true(any(res$mode != 0))
  expect_equal(length(res$mode), 2 + 3 * 20)
})

test_that("Newton iteration reaches a mode for ICAR with independent fields", {
  res <- icar_engine_fit(latent_type = 1L)

  expect_true(res$converged)
  expect_true(any(res$mode != 0))
})
