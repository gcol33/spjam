chain_adjacency <- function(n) {
  adj <- matrix(0, n, n)
  idx <- cbind(seq_len(n - 1), seq_len(n - 1) + 1)
  adj[idx] <- 1
  adj[idx[, 2:1]] <- 1
  adj
}

# Model data and spatial structure of a small Poisson example
engine_setup <- function(spatial, n = 20, seed = 1, n_quad = 100) {
  set.seed(seed)
  dat <- data.frame(
    abundance = rpois(n, 5),
    x = runif(n, 0, 3),
    y = runif(n, 0, 3)
  )
  md <- prepare_model_data(spjam_formula(abundance ~ 1), dat, ~ x + y,
                           spjam_family("poisson"), sampling_lgcp(n_quad))
  list(md = md, si = prepare_spatial_structure(spatial, md))
}

# Engine call with one prior per field, each list(Q, log_det)
engine_fit <- function(setup, priors, beta_share = 0, max_iter = 50L) {
  md <- setup$md
  si <- setup$si
  has_shared <- !is.null(priors$shared)
  shared <- priors$shared %||% list(Q = matrix(0, 0, 0), log_det = 0)

  cpp_joint_laplace_fit(
    y = md$y, n_trials = md$n_trials, X_eco = md$X_eco, family = "poisson",
    phi_overdispersion = 1, Z_samp = md$Z_samp, Z_quad = md$Z_quad,
    quad_weights = md$quad_weights,
    A_obs = sparse_rows(si$A_obs), A_quad = sparse_rows(si$A_quad),
    Q_shared = shared$Q, Q_eco = priors$eco$Q, Q_samp = priors$samp$Q,
    log_det_shared = shared$log_det, log_det_eco = priors$eco$log_det,
    log_det_samp = priors$samp$log_det,
    constraints = si$constraints, has_shared = has_shared,
    beta_share = beta_share, tau_beta = 1e-4, max_iter = max_iter, tol = 1e-6
  )
}

# ICAR priors at the given precisions, in the order shared, eco, samp
icar_priors <- function(setup, tau_shared = NULL, tau_eco = 1, tau_samp = 1) {
  prior <- function(tau) setup$si$precision(c(log_tau = log(tau)))
  out <- list(eco = prior(tau_eco), samp = prior(tau_samp))
  if (!is.null(tau_shared)) out$shared <- prior(tau_shared)
  out
}

# Moore-Penrose inverse of a symmetric matrix
pseudo_inverse <- function(Q) {
  e <- eigen(Q, symmetric = TRUE)
  keep <- e$values > 1e-10 * max(e$values)
  e$vectors[, keep] %*% (t(e$vectors[, keep]) / e$values[keep])
}
