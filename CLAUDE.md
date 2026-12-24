# spjam Development Guide

## Package Overview

Joint spatial modelling of ecological processes under preferential sampling.
Bayesian hierarchical model with Laplace approximation backend, C++ engine adapted from numdenom.

## numdenom Dependency Tracking

**Baseline version:** numdenom v1.3.0 (audited 2026-02-25)

C++ code adapted from numdenom into spjam:

| spjam file | numdenom source | What was adapted |
|---|---|---|
| `src/likelihood.h` | `src/laplace_core.cpp` lines 24-106 | Poisson, negbin, binomial log-lik + grad + neg_hess |
| `src/linalg_utils.h` | `src/linalg_fast.h` subset | safe_exp, dot_product, envelope Cholesky and triangular solves |
| `src/laplace_joint.h` | `src/laplace_core.h` + `src/hmc_sampler.h` (inspired) | JointModelData struct, param layout |
| `src/laplace_joint.cpp` | `src/laplace_core.cpp` Newton-Raphson sections | Extended to joint model (2 predictors, 3 fields) |

The spatial priors (Matérn GP, ICAR, proper CAR, BYM2, SPDE) are built in R
(`R/prepare_spatial.R`) and reach the engine as dense precision matrices.

When numdenom updates beyond v1.3.0, audit the files above for:
- Bug fixes in likelihood functions
- Performance improvements in Laplace engine
- New spatial prior implementations
- Changes to NNGP or BYM2 scaling

## Build Commands

```r
Rcpp::compileAttributes()
devtools::document()
devtools::load_all()
devtools::test()
devtools::check()
```

## Architecture

```
User API: spjam() → validate → prepare_data → prepare_spatial → backend_laplace → C++ engine → spjam_fit
```

**Spatial structure (R):** `prepare_spatial_structure()` has one method per
`spatial_*()` specification. Each returns the same description of one latent
field: projections `A_obs`/`A_quad` from basis functions to observations and
quadrature points, linear `constraints`, a `hyper` table (name, init, bounds),
`precision(theta)` giving the dense prior precision and its log-determinant,
and `natural(theta)`. Backend and engine use only this description, so a new
kind of field is a new method and nothing else.

**Outer loop (R):** Hyperparameter optimization via `optim(method="L-BFGS-B")`
- Hyperparameters: those of the spatial field (per field), β_share, overdispersion

**Inner loop (C++):** Newton-Raphson with backtracking line search for the
latent field mode given hyperparameters, on the subspace of the constraints
- Latent vector: [β_eco | β_samp | S_shared | S_eco_only | S_samp_only]
- The Hessian is stored dense and factorized over its envelope in a reverse
  Cuthill-McKee ordering (`src/ordering.h`), so sparse priors (SPDE) stay cheap
- A Hessian that is not positive definite is reported (log-marginal `NaN`),
  never repaired; the objective then returns a finite penalty

## Naming Conventions

- R functions: camelCase for exported (`spjam`, `spjamFormula`), snake_case for internal (`prepare_model_data`)
- C++ functions: snake_case (`joint_laplace_mode`)
- C++ structs: PascalCase (`JointModelData`)
- C++ constants: kPascalCase (`kMaxNewtonIter`)
