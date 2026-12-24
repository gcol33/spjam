#' Fit joint model via Laplace approximation
#'
#' Optimizes hyperparameters via R's optim() (outer loop),
#' with C++ Newton-Raphson for the latent field (inner loop).
#'
#' @keywords internal
fit_laplace_joint <- function(model_data, spatial_info, priors, shared,
                               family, n_samples = 1000L, seed = NULL,
                               control = list(), verbose = TRUE) {
  has_shared <- (shared$type == "shared")
  hyper <- hyperparameter_table(spatial_info, has_shared, family$family)

  tau_beta <- control$tau_beta %||% 1e-4
  if (!is.numeric(tau_beta) || length(tau_beta) != 1 || !is.finite(tau_beta) ||
      tau_beta <= 0) {
    stop("control$tau_beta must be a positive number", call. = FALSE)
  }
  max_newton <- control$max_newton %||% 50L
  newton_tol <- control$newton_tol %||% 1e-6

  A_obs <- sparse_rows(spatial_info$A_obs)
  A_quad <- sparse_rows(spatial_info$A_quad)
  no_field <- matrix(0, 0, 0)

  # Laplace approximation at one hyperparameter vector; NULL if a field prior
  # does not exist there
  laplace_at <- function(theta) {
    names(theta) <- hyper$name
    hp <- unpack_hyperparams(theta, spatial_info, has_shared)
    field_priors <- lapply(hp$fields, spatial_info$precision)
    if (any(vapply(field_priors, is.null, logical(1)))) {
      return(NULL)
    }
    shared_prior <- field_priors$shared %||% list(Q = no_field, log_det = 0)

    cpp_joint_laplace_fit(
      y = model_data$y,
      n_trials = model_data$n_trials,
      X_eco = model_data$X_eco,
      family = family$family,
      phi_overdispersion = hp$phi,
      Z_samp = model_data$Z_samp,
      Z_quad = model_data$Z_quad,
      quad_weights = model_data$quad_weights,
      A_obs = A_obs,
      A_quad = A_quad,
      Q_shared = shared_prior$Q,
      Q_eco = field_priors$eco$Q,
      Q_samp = field_priors$samp$Q,
      log_det_shared = shared_prior$log_det,
      log_det_eco = field_priors$eco$log_det,
      log_det_samp = field_priors$samp$log_det,
      constraints = spatial_info$constraints,
      has_shared = has_shared,
      beta_share = hp$beta_share,
      tau_beta = tau_beta,
      max_iter = max_newton,
      tol = newton_tol
    )
  }

  # ----------------------------------------------------------------
  # Objective function (negative Laplace marginal likelihood)
  # ----------------------------------------------------------------
  eval_count <- 0L

  obj_fn <- function(theta) {
    eval_count <<- eval_count + 1L
    result <- laplace_at(theta)

    if (is.null(result) || !is.finite(result$log_marginal)) {
      if (verbose) {
        message(sprintf("  [eval %d] no Laplace approximation at these hyperparameters",
                        eval_count))
      }
      return(no_laplace_penalty)
    }
    if (!result$converged && verbose) {
      message(sprintf("  [eval %d] Newton did not converge (%d iters)",
                      eval_count, result$n_iter))
    }

    -result$log_marginal
  }

  # ----------------------------------------------------------------
  # Optimize hyperparameters
  # ----------------------------------------------------------------
  if (verbose) message("Optimizing hyperparameters...")

  opt <- stats::optim(
    par = stats::setNames(hyper$init, hyper$name),
    fn = obj_fn,
    method = "L-BFGS-B",
    lower = hyper$lower,
    upper = hyper$upper,
    control = list(
      maxit = control$max_outer_iter %||% 100L,
      trace = if (verbose) 1L else 0L
    )
  )

  if (verbose) {
    message(sprintf("Optimization %s after %d evaluations (value = %.2f)",
                    if (opt$convergence == 0) "converged" else "stopped",
                    eval_count, opt$value))
  }

  # ----------------------------------------------------------------
  # Final fit at optimal hyperparameters
  # ----------------------------------------------------------------
  final_result <- laplace_at(opt$par)
  if (is.null(final_result) || !is.finite(final_result$log_marginal)) {
    stop("the Laplace approximation does not exist at the optimised ",
         "hyperparameters: the Hessian of the latent field is not positive ",
         "definite", call. = FALSE)
  }
  if (!final_result$converged) {
    warning("the Newton iteration for the latent field did not converge at ",
            "the optimised hyperparameters; increase control$max_newton",
            call. = FALSE)
  }

  # ----------------------------------------------------------------
  # Sample from Laplace approximation
  # ----------------------------------------------------------------
  if (verbose) message("Sampling from Laplace approximation...")

  seed_val <- seed %||% sample.int(.Machine$integer.max, 1)

  samples <- cpp_joint_laplace_sample(
    mode = final_result$mode,
    perm = final_result$perm,
    L_flat = final_result$L_flat,
    constraints = final_result$constraints,
    kriging = final_result$kriging,
    n_params = final_result$n_params,
    n_samples = n_samples,
    seed = seed_val
  )
  colnames(samples) <- make_param_names(model_data, spatial_info$n_spatial,
                                        has_shared)

  list(
    draws = samples,
    mode = final_result$mode,
    hyperparams = natural_hyperparams(stats::setNames(opt$par, hyper$name),
                                      spatial_info, has_shared, family$family),
    hyperparams_raw = stats::setNames(opt$par, hyper$name),
    log_marginal = final_result$log_marginal,
    log_lik_eco = final_result$log_lik_eco,
    log_lik_samp = final_result$log_lik_samp,
    converged = final_result$converged && (opt$convergence == 0),
    n_newton_iter = final_result$n_iter,
    n_optim_evals = eval_count,
    n_params = final_result$n_params
  )
}

# Objective value where the Laplace approximation does not exist. L-BFGS-B
# needs a finite value; this one lies above any attainable negative
# log-marginal likelihood, so the line search backs out of such regions.
no_laplace_penalty <- 1e100

#' Names of the latent spatial fields, in the order of their hyperparameters
#' @keywords internal
field_names <- function(has_shared) {
  c("eco", "samp", if (has_shared) "shared")
}

#' Hyperparameters of the joint model on the optimisation scale
#'
#' The hyperparameters of one spatial field, repeated for every field with the
#' field name as suffix, then the coupling \code{beta_share} and the
#' overdispersion \code{log_phi} where the model has them.
#'
#' @return Data frame with columns \code{name}, \code{init}, \code{lower},
#'   \code{upper}.
#' @keywords internal
hyperparameter_table <- function(spatial_info, has_shared, family) {
  per_field <- lapply(field_names(has_shared), function(field) {
    out <- spatial_info$hyper
    out$name <- paste0(out$name, "_", field)
    out
  })
  extra <- list()
  if (has_shared) {
    extra$beta_share <- c(0, -10, 10)
  }
  if (family == "negbin") {
    extra$log_phi <- c(0, log(0.01), log(1000))
  }
  do.call(rbind, c(per_field, list(do.call(hyper_table, extra))))
}

#' Split the hyperparameter vector into its parts
#'
#' @return List with \code{fields} (per field, the hyperparameter vector named
#'   as in \code{spatial_info$hyper}), \code{beta_share} (0 without a shared
#'   field) and \code{phi} (1 without overdispersion).
#' @keywords internal
unpack_hyperparams <- function(theta, spatial_info, has_shared) {
  fields <- field_names(has_shared)
  base_names <- spatial_info$hyper$name
  list(
    fields = stats::setNames(lapply(fields, function(field) {
      stats::setNames(theta[paste0(base_names, "_", field)], base_names)
    }), fields),
    beta_share = if ("beta_share" %in% names(theta)) theta[["beta_share"]] else 0,
    phi = if ("log_phi" %in% names(theta)) exp(theta[["log_phi"]]) else 1
  )
}

#' Hyperparameters on their natural scale
#'
#' @return Named list, e.g. \code{range_eco}, \code{sigma_eco}, ...,
#'   \code{beta_share}, \code{phi}.
#' @keywords internal
natural_hyperparams <- function(theta, spatial_info, has_shared, family) {
  hp <- unpack_hyperparams(theta, spatial_info, has_shared)
  out <- list()
  for (field in names(hp$fields)) {
    values <- spatial_info$natural(hp$fields[[field]])
    out[paste0(names(values), "_", field)] <- as.list(unname(values))
  }
  if (has_shared) {
    out$beta_share <- hp$beta_share
  }
  if (family == "negbin") {
    out$phi <- hp$phi
  }
  out
}

#' Generate parameter column names
#' @keywords internal
make_param_names <- function(model_data, n_spatial, has_shared) {
  eco_names <- paste0("beta_eco_", colnames(model_data$X_eco))
  samp_names <- paste0("beta_samp_", colnames(model_data$Z_samp))

  fields <- c(if (has_shared) "shared", "eco", "samp")
  spatial_names <- unlist(lapply(fields, function(field) {
    paste0("S_", field, "_", seq_len(n_spatial))
  }))

  c(eco_names, samp_names, spatial_names)
}
