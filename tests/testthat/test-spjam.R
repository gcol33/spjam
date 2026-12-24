test_that("spjam() fits a basic Poisson GP model", {
  set.seed(123)
  n <- 30
  dat <- data.frame(
    abundance = rpois(n, exp(1.5 + 0.3 * rnorm(n))),
    elevation = rnorm(n),
    x = runif(n, 0, 5),
    y = runif(n, 0, 5)
  )

  fit <- spjam(
    abundance ~ elevation,
    data = dat,
    locations = ~ x + y,
    family = spjam_family("poisson"),
    spatial = spatial_gp(nu = 1.5),
    shared = latent_shared(),
    backend = "laplace",
    control = list(
      max_newton = 50,
      max_outer_iter = 100,
      n_samples = 100,
      verbose = FALSE
    )
  )

  expect_s3_class(fit, "spjam_fit")
  expect_equal(fit$backend, "laplace")
  expect_equal(fit$n_obs, n)
  expect_equal(nrow(fit$draws), 100)
  expect_true(fit$n_params > 0)
  # Check draws have finite values
  expect_true(all(is.finite(fit$draws[, seq_len(fit$p_eco)])))
})

test_that("spjam() works with latent_independent()", {
  set.seed(456)
  n <- 20
  dat <- data.frame(
    abundance = rpois(n, 5),
    x = runif(n, 0, 3),
    y = runif(n, 0, 3)
  )

  fit <- spjam(
    abundance ~ 1,
    data = dat,
    locations = ~ x + y,
    shared = latent_independent(),
    backend = "laplace",
    control = list(
      max_newton = 15,
      max_outer_iter = 10,
      n_samples = 50,
      verbose = FALSE
    )
  )

  expect_s3_class(fit, "spjam_fit")
  # Independent model has fewer parameters (no shared field)
  expect_equal(fit$shared$type, "independent")
})

test_that("spjam() rejects HMC backend", {
  dat <- data.frame(abundance = rpois(10, 5), x = 1:10, y = 1:10)
  expect_error(
    spjam(abundance ~ 1, data = dat, locations = ~ x + y, backend = "hmc"),
    "HMC backend not yet implemented"
  )
})

test_that("spjam() validates inputs", {
  expect_error(
    spjam(abundance ~ 1, data = "not a data frame", locations = ~ x + y),
    "must be a data.frame"
  )

  dat <- data.frame(abundance = 1:5, x = 1:5, y = 1:5)
  expect_error(
    spjam(abundance ~ missing_var, data = dat, locations = ~ x + y),
    "not found in data"
  )
})

test_that("print and summary methods work", {
  set.seed(789)
  n <- 20
  dat <- data.frame(
    abundance = rpois(n, 5),
    x = runif(n, 0, 3),
    y = runif(n, 0, 3)
  )

  fit <- spjam(
    abundance ~ 1,
    data = dat,
    locations = ~ x + y,
    backend = "laplace",
    control = list(max_outer_iter = 5, n_samples = 50, verbose = FALSE)
  )

  expect_output(print(fit), "spjam model fit")
  expect_output(summary(fit), "Ecological process")
})

test_that("coef and logLik methods work", {
  set.seed(101)
  n <- 20
  dat <- data.frame(
    abundance = rpois(n, 5),
    elevation = rnorm(n),
    x = runif(n, 0, 3),
    y = runif(n, 0, 3)
  )

  fit <- spjam(
    abundance ~ elevation,
    data = dat,
    locations = ~ x + y,
    backend = "laplace",
    control = list(max_outer_iter = 5, n_samples = 50, verbose = FALSE)
  )

  eco_coefs <- coef(fit, type = "ecological")
  expect_named(eco_coefs, c("(Intercept)", "elevation"))
  expect_true(all(is.finite(eco_coefs)))

  ll <- logLik(fit)
  expect_true(is.finite(as.numeric(ll)))
})

small_data <- function(n = 20, seed = 11) {
  set.seed(seed)
  data.frame(
    abundance = rpois(n, 5),
    z = rnorm(n),
    x = runif(n, 0, 3),
    y = runif(n, 0, 3)
  )
}

fast_control <- list(max_outer_iter = 3, n_samples = 20, verbose = FALSE)

test_that("spjam() accepts a sampling specification object", {
  dat <- small_data()
  fit <- spjam(
    abundance ~ 1,
    sampling = sampling_lgcp(integration_points = 100),
    data = dat,
    locations = ~ x + y,
    control = fast_control
  )

  expect_s3_class(fit, "spjam_fit")
  expect_equal(deparse(fit$formula$sampling), "~1")
  expect_equal(length(fit$.internal$model_data$quad_weights), 100 + nrow(dat))
})

test_that("spjam() rejects sampling specifications the quadrature does not cover", {
  dat <- small_data()
  expect_error(
    spjam(abundance ~ 1, sampling = sampling_point(~ z), data = dat,
          locations = ~ x + y, control = fast_control),
    "sampling process 'point' is not yet implemented"
  )
  expect_error(
    spjam(abundance ~ 1, sampling = sampling_binomial(effort = "z"),
          data = dat, locations = ~ x + y, control = fast_control),
    "sampling process 'binomial' is not yet implemented"
  )
  expect_error(
    spjam(abundance ~ 1, sampling = sampling_lgcp(boundary = "region"),
          data = dat, locations = ~ x + y, control = fast_control),
    "'boundary' for sampling_lgcp\\(\\) is not yet implemented"
  )
})

test_that("spjam() rejects families, links and latent types without a likelihood", {
  dat <- small_data()
  for (fam in c("tweedie", "zi_poisson", "zi_negbin")) {
    expect_error(
      spjam(abundance ~ 1, data = dat, locations = ~ x + y,
            family = spjam_family(fam), control = fast_control),
      "not yet implemented"
    )
  }
  dat$presence <- as.integer(dat$abundance > 5)
  expect_error(
    spjam(presence ~ 1, data = dat, locations = ~ x + y,
          family = spjam_family("binomial", link = "probit"),
          control = fast_control),
    "link 'probit' is not yet implemented"
  )
  expect_error(
    spjam(abundance ~ 1, data = dat, locations = ~ x + y,
          shared = latent_correlated(), control = fast_control),
    "latent structure 'correlated' is not yet implemented"
  )
})

test_that("spjam() rejects responses that cannot be counts", {
  dat <- small_data()

  bad <- dat
  bad$abundance[3] <- NA
  expect_error(
    spjam(abundance ~ 1, data = bad, locations = ~ x + y,
          control = fast_control),
    "missing or non-finite"
  )

  bad <- dat
  bad$abundance <- bad$abundance + 0.7
  expect_error(
    spjam(abundance ~ 1, data = bad, locations = ~ x + y,
          control = fast_control),
    "non-negative whole numbers"
  )

  bad <- dat
  bad$abundance[1] <- -1
  expect_error(
    spjam(abundance ~ 1, data = bad, locations = ~ x + y,
          control = fast_control),
    "non-negative whole numbers"
  )

  expect_error(
    spjam(abundance ~ 1, data = dat, locations = ~ x + y,
          family = spjam_family("binomial"), control = fast_control),
    "exceeds the number of trials"
  )
})

test_that("spjam() rejects missing covariates and locations", {
  dat <- small_data()

  bad <- dat
  bad$z[2] <- NA
  expect_error(
    spjam(abundance ~ z, data = bad, locations = ~ x + y,
          control = fast_control),
    "ecological formula contain missing values"
  )
  expect_error(
    spjam(abundance ~ 1, sampling = ~ z, data = bad, locations = ~ x + y,
          control = fast_control),
    "sampling formula contain missing values"
  )

  bad <- dat
  bad$x[4] <- NA
  expect_error(
    spjam(abundance ~ 1, data = bad, locations = ~ x + y,
          control = fast_control),
    "locations must be numeric"
  )
})

test_that("binomial responses given as cbind() set the number of trials", {
  dat <- small_data()
  dat$fail <- 3L
  md <- prepare_model_data(
    spjam_formula(cbind(abundance, fail) ~ 1), dat, ~ x + y,
    spjam_family("binomial"), sampling_lgcp(100)
  )

  expect_identical(md$y, as.integer(dat$abundance))
  expect_identical(md$n_trials, as.integer(dat$abundance + 3L))
})

test_that("quadrature design matrix follows a sampling formula without intercept", {
  dat <- small_data()
  md <- prepare_model_data(
    spjam_formula(abundance ~ 1, sampling = ~ 0 + z), dat, ~ x + y,
    spjam_family("poisson"), sampling_lgcp(100)
  )

  expect_equal(colnames(md$Z_samp), "z")
  expect_true(all(md$Z_quad[, 1] %in% dat$z))

  md <- prepare_model_data(
    spjam_formula(abundance ~ 1, sampling = ~ z), dat, ~ x + y,
    spjam_family("poisson"), sampling_lgcp(100)
  )
  expect_true(all(md$Z_quad[, 1] == 1))
  expect_true(all(md$Z_quad[, 2] %in% dat$z))
})

test_that("logLik df counts the estimated hyperparameters", {
  dat <- small_data()
  fit <- spjam(
    abundance ~ 1,
    data = dat,
    locations = ~ x + y,
    shared = latent_independent(),
    control = fast_control
  )
  # range and sigma for the ecological and the sampling field
  expect_equal(attr(logLik(fit), "df"), 4)

  fit <- spjam(
    abundance ~ 1,
    data = dat,
    locations = ~ x + y,
    family = spjam_family("negbin"),
    control = fast_control
  )
  # three fields with range and sigma, beta_share, overdispersion
  expect_equal(attr(logLik(fit), "df"), 8)
})

test_that("areal models map observation i to area i", {
  dat <- small_data()
  # Two areas share a centroid
  dat$x[2] <- dat$x[1]
  dat$y[2] <- dat$y[1]
  n <- nrow(dat)
  adj <- matrix(0, n, n)
  idx <- cbind(seq_len(n - 1), seq_len(n - 1) + 1)
  adj[idx] <- 1
  adj[idx[, 2:1]] <- 1

  fit <- spjam(
    abundance ~ 1,
    data = dat,
    locations = ~ x + y,
    spatial = spatial_car(adj),
    shared = latent_independent(),
    control = fast_control
  )
  si <- fit$.internal$spatial_info

  expect_equal(as.matrix(si$A_obs), diag(n), ignore_attr = TRUE)
  # Every quadrature point lies in one area. No grid point falls to the second
  # of two areas with the same centroid, only its own observation
  expect_true(all(Matrix::rowSums(si$A_quad) == 1))
  expect_equal(sum(si$A_quad[, 2]), 1)
})

test_that("quadrature weights cover the region and every observation", {
  set.seed(3)
  n <- 40
  dat <- data.frame(abundance = 1L, z = rnorm(n),
                    x = c(rnorm(30, 1, 0.02), runif(10, 0, 3)),
                    y = c(rnorm(30, 1, 0.02), runif(10, 0, 2)))
  md <- prepare_model_data(
    spjam_formula(abundance ~ 1, sampling = ~ z), dat, ~ x + y,
    spjam_family("poisson"), sampling_lgcp(400)
  )
  area <- 1.2^2 * diff(range(dat$x)) * diff(range(dat$y))

  expect_length(md$quad_weights, n + 400)
  expect_equal(sum(md$quad_weights), area)
  expect_true(all(md$quad_weights > 0))
  expect_equal(md$quad_locations[seq_len(n), ], md$locations,
               ignore_attr = TRUE)
  expect_equal(md$Z_quad[seq_len(n), 2], dat$z, ignore_attr = TRUE)

  # The rule integrates a smooth intensity
  f <- function(p) exp(0.5 * p[, 1] - 0.3 * p[, 2])
  lo <- region_bounds(md$locations)$lower
  hi <- region_bounds(md$locations)$upper
  exact <- (exp(0.5 * hi[1]) - exp(0.5 * lo[1])) / 0.5 *
    (exp(-0.3 * lo[2]) - exp(-0.3 * hi[2])) / 0.3
  expect_equal(sum(md$quad_weights * f(md$quad_locations)), exact,
               tolerance = 1e-3)

  dat$y <- 1
  expect_error(
    prepare_model_data(spjam_formula(abundance ~ 1), dat, ~ x + y,
                       spjam_family("poisson"), sampling_lgcp(400)),
    "no extent in one of the two coordinates"
  )
})

test_that("clustered locations do not make the sampling field diverge", {
  set.seed(3)
  n <- 60
  dat <- data.frame(abundance = rpois(n, 5),
                    x = c(rnorm(40, 1, 0.05), runif(20, 0, 3)),
                    y = c(rnorm(40, 1, 0.05), runif(20, 0, 3)))
  fit <- spjam(abundance ~ 1, data = dat, locations = ~ x + y,
               shared = latent_independent(),
               control = list(n_samples = 5, verbose = FALSE), seed = 1)

  # Without the observations in the quadrature sigma_samp ends at its upper
  # bound of 100
  expect_lt(fit$hyperparams$sigma_samp, 10)
})

test_that("spatial_spde() without a mesh fits evenly sampled data", {
  skip_if_not_installed("fmesher")
  skip_on_cran()
  set.seed(3)
  n <- 60
  dat <- data.frame(abundance = rpois(n, 5), x = runif(n, 0, 3),
                    y = runif(n, 0, 3))
  fit <- spjam(abundance ~ 1, data = dat, locations = ~ x + y,
               spatial = spatial_spde(), shared = latent_independent(),
               control = list(n_samples = 5, verbose = FALSE), seed = 1)

  expect_true(fit$converged)
  expect_true(all(is.finite(fit$draws)))
  # The locations are uniform, so the sampling field has little variance
  expect_lt(fit$hyperparams$sigma_samp, 1.5)
})

test_that("an intrinsic CAR model with a shared field is fitted", {
  dat <- small_data()
  n <- nrow(dat)
  fit <- spjam(
    abundance ~ 1,
    data = dat,
    locations = ~ x + y,
    spatial = spatial_car(chain_adjacency(n)),
    shared = latent_shared(),
    control = list(max_outer_iter = 20, n_samples = 50, verbose = FALSE),
    seed = 1
  )

  expect_true(is.finite(fit$log_marginal))
  expect_true(all(is.finite(fit$draws)))
  expect_named(fit$hyperparams,
               c("tau_eco", "tau_samp", "tau_shared", "beta_share"))
  for (field in c("S_shared_", "S_eco_", "S_samp_")) {
    cols <- startsWith(colnames(fit$draws), field)
    expect_lt(max(abs(rowSums(fit$draws[, cols]))), 1e-8)
  }
  expect_output(print(fit), "tau \\(shared\\):")
})

test_that("BYM2 and proper CAR models estimate their own hyperparameters", {
  dat <- small_data()
  adj <- chain_adjacency(nrow(dat))
  fit_with <- function(spatial) {
    spjam(abundance ~ 1, data = dat, locations = ~ x + y, spatial = spatial,
          shared = latent_independent(), control = fast_control, seed = 1)
  }

  bym2 <- fit_with(spatial_bym2(adj))
  expect_named(bym2$hyperparams,
               c("sigma_eco", "phi_eco", "sigma_samp", "phi_samp"))
  expect_true(all(unlist(bym2$hyperparams[c("phi_eco", "phi_samp")]) > 0 &
                    unlist(bym2$hyperparams[c("phi_eco", "phi_samp")]) < 1))
  expect_equal(attr(logLik(bym2), "df"), 4)

  proper <- fit_with(spatial_car(adj, type = "proper"))
  expect_named(proper$hyperparams,
               c("tau_eco", "alpha_eco", "tau_samp", "alpha_samp"))

  icar <- fit_with(spatial_car(adj))
  expect_named(icar$hyperparams, c("tau_eco", "tau_samp"))
  expect_false(isTRUE(all.equal(bym2$log_marginal, icar$log_marginal)))
  expect_false(isTRUE(all.equal(proper$log_marginal, icar$log_marginal)))
})

test_that("an SPDE model is fitted on the vertices of the mesh", {
  skip_if_not_installed("fmesher")
  dat <- small_data()
  mesh <- fmesher::fm_mesh_2d(
    loc.domain = cbind(c(-1, 4, 4, -1), c(-1, -1, 4, 4)),
    max.edge = 1.5
  )
  fit <- spjam(
    abundance ~ 1,
    data = dat,
    locations = ~ x + y,
    spatial = spatial_spde(mesh = mesh),
    sampling = sampling_lgcp(integration_points = 100),
    control = fast_control,
    seed = 1
  )

  expect_equal(fit$n_spatial, mesh$n)
  expect_equal(fit$n_params, 2 + 3 * mesh$n)
  expect_true(is.finite(fit$log_marginal))
  expect_true(all(is.finite(fit$draws)))
  expect_named(fit$hyperparams,
               c("range_eco", "sigma_eco", "range_samp", "sigma_samp",
                 "range_shared", "sigma_shared", "beta_share"))
  expect_equal(dim(fit$.internal$spatial_info$A_obs), c(nrow(dat), mesh$n))
})

test_that("an SPDE mesh must cover the integration region", {
  skip_if_not_installed("fmesher")
  dat <- small_data()
  mesh <- fmesher::fm_mesh_2d(
    loc.domain = cbind(c(1, 2, 2, 1), c(1, 1, 2, 2)),
    max.edge = 1, offset = 0.01
  )
  expect_error(
    spjam(abundance ~ 1, data = dat, locations = ~ x + y,
          spatial = spatial_spde(mesh = mesh), control = fast_control),
    "lie outside the mesh"
  )
  expect_error(
    spjam(abundance ~ 1, data = dat, locations = ~ x + y,
          spatial = spatial_spde(mesh = "not a mesh"), control = fast_control),
    "must be a mesh created by fmesher::fm_mesh_2d"
  )
})

test_that("areal models reject an adjacency matrix smaller than the data", {
  dat <- small_data()
  adj <- matrix(0, 5, 5)
  adj[cbind(1:4, 2:5)] <- 1
  adj[cbind(2:5, 1:4)] <- 1

  expect_error(
    spjam(abundance ~ 1, data = dat, locations = ~ x + y,
          spatial = spatial_car(adj), control = fast_control),
    "adjacency matrix has 5 rows but data has 20 rows"
  )
  expect_error(
    spjam(abundance ~ 1, data = dat, locations = ~ x + y,
          spatial = spatial_car(adj[, 1:4]), control = fast_control),
    "must be a square matrix"
  )
})
