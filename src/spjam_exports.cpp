// spjam_exports.cpp
// Rcpp export wrappers for joint Laplace functions

#include "laplace_joint.h"
#include "linalg_utils.h"
#include <Rcpp.h>
#include <random>

using namespace Rcpp;

namespace {

std::vector<double> row_major(const NumericMatrix& M) {
  int n_row = M.nrow();
  int n_col = M.ncol();
  std::vector<double> flat(static_cast<size_t>(n_row) * n_col);
  for (int i = 0; i < n_row; i++) {
    for (int j = 0; j < n_col; j++) {
      flat[static_cast<size_t>(i) * n_col + j] = M(i, j);
    }
  }
  return flat;
}

NumericMatrix as_matrix(const std::vector<double>& flat, int n_row, int n_col) {
  NumericMatrix M(n_row, n_col);
  for (int i = 0; i < n_row; i++) {
    for (int j = 0; j < n_col; j++) {
      M(i, j) = flat[static_cast<size_t>(i) * n_col + j];
    }
  }
  return M;
}

// Compressed row storage from list(row_ptr, col_idx, vals), checked against
// the expected dimensions
spjam::SparseRows as_sparse_rows(const List& csr, int n_rows, int n_cols,
                                 const char* what) {
  spjam::SparseRows A;
  A.row_ptr = as<std::vector<int>>(csr["row_ptr"]);
  A.col_idx = as<std::vector<int>>(csr["col_idx"]);
  A.vals = as<std::vector<double>>(csr["vals"]);

  if (A.row_ptr.empty() || A.n_rows() != n_rows || A.col_idx.size() != A.vals.size() ||
      A.row_ptr.front() != 0 ||
      A.row_ptr.back() != static_cast<int>(A.col_idx.size())) {
    stop("%s does not have %d rows in compressed row storage", what, n_rows);
  }
  for (int i = 0; i < n_rows; i++) {
    if (A.row_ptr[i] > A.row_ptr[i + 1]) {
      stop("%s has decreasing row pointers", what);
    }
  }
  for (int j : A.col_idx) {
    if (j < 0 || j >= n_cols) {
      stop("%s refers to a column outside 1..%d", what, n_cols);
    }
  }
  return A;
}

spjam::FieldPrior as_field_prior(const NumericMatrix& Q, double log_det,
                                 int n_spatial, const char* what) {
  if (Q.nrow() != n_spatial || Q.ncol() != n_spatial) {
    stop("%s must be a %d x %d matrix", what, n_spatial, n_spatial);
  }
  spjam::FieldPrior prior;
  prior.Q = row_major(Q);
  prior.log_det = log_det;
  return prior;
}

} // namespace

// [[Rcpp::export]]
Rcpp::List cpp_joint_laplace_fit(
    Rcpp::IntegerVector y,
    Rcpp::IntegerVector n_trials,
    Rcpp::NumericMatrix X_eco,
    std::string family,
    double phi_overdispersion,
    Rcpp::NumericMatrix Z_samp,
    Rcpp::NumericMatrix Z_quad,
    Rcpp::NumericVector quad_weights,
    Rcpp::List A_obs,
    Rcpp::List A_quad,
    Rcpp::NumericMatrix Q_shared,
    Rcpp::NumericMatrix Q_eco,
    Rcpp::NumericMatrix Q_samp,
    double log_det_shared,
    double log_det_eco,
    double log_det_samp,
    Rcpp::NumericMatrix constraints,
    bool has_shared,
    double beta_share,
    double tau_beta,
    int max_iter,
    double tol
) {
  int N = y.size();
  int N_quad = quad_weights.size();
  int n_spatial = Q_eco.nrow();

  if (n_trials.size() != N || X_eco.nrow() != N || Z_samp.nrow() != N) {
    stop("y, n_trials, X_eco and Z_samp must have one entry per observation");
  }
  if (Z_quad.nrow() != N_quad || Z_quad.ncol() != Z_samp.ncol()) {
    stop("Z_quad must have one row per quadrature point and the columns of Z_samp");
  }
  if (constraints.nrow() > 0 && constraints.ncol() != n_spatial) {
    stop("constraints must have %d columns", n_spatial);
  }

  spjam::JointModelData data;
  data.y = as<std::vector<int>>(y);
  data.n_trials = as<std::vector<int>>(n_trials);
  data.X_eco_flat = row_major(X_eco);
  data.family = family;
  data.phi_overdispersion = phi_overdispersion;
  data.Z_samp_flat = row_major(Z_samp);
  data.Z_quad_flat = row_major(Z_quad);
  data.quad_weights = as<std::vector<double>>(quad_weights);
  data.A_obs = as_sparse_rows(A_obs, N, n_spatial, "A_obs");
  data.A_quad = as_sparse_rows(A_quad, N_quad, n_spatial, "A_quad");
  if (has_shared) {
    data.prior_shared = as_field_prior(Q_shared, log_det_shared, n_spatial,
                                       "Q_shared");
  }
  data.prior_eco = as_field_prior(Q_eco, log_det_eco, n_spatial, "Q_eco");
  data.prior_samp = as_field_prior(Q_samp, log_det_samp, n_spatial, "Q_samp");
  data.n_constraints = constraints.nrow();
  data.constraints = row_major(constraints);
  data.beta_share = beta_share;
  data.tau_beta = tau_beta;
  data.layout = spjam::make_layout(X_eco.ncol(), Z_samp.ncol(), n_spatial,
                                   has_shared);

  spjam::JointLaplaceResult res =
    spjam::joint_laplace_mode(data, max_iter, tol);

  int n = data.layout.total_params;
  int K = res.n_constraints_total;
  bool factorized = !res.L_flat.empty();

  return Rcpp::List::create(
    Named("mode") = NumericVector(res.mode.begin(), res.mode.end()),
    Named("H_flat") = NumericVector(res.H_flat.begin(), res.H_flat.end()),
    Named("perm") = IntegerVector(res.perm.begin(), res.perm.end()),
    Named("L_flat") = NumericVector(res.L_flat.begin(), res.L_flat.end()),
    Named("constraints") = as_matrix(res.C_flat, K, n),
    Named("kriging") = factorized ? as_matrix(res.kriging_flat, n, K)
                                  : NumericMatrix(n, 0),
    Named("log_det_H") = res.log_det_H,
    Named("log_marginal") = res.log_marginal,
    Named("log_lik_eco") = res.log_lik_eco,
    Named("log_lik_samp") = res.log_lik_samp,
    Named("n_iter") = res.n_iter,
    Named("converged") = res.converged,
    Named("n_params") = n
  );
}

// [[Rcpp::export]]
Rcpp::NumericMatrix cpp_joint_laplace_sample(
    Rcpp::NumericVector mode,
    Rcpp::IntegerVector perm,
    std::vector<double> L_flat,
    Rcpp::NumericMatrix constraints,
    Rcpp::NumericMatrix kriging,
    int n_params,
    int n_samples,
    int seed
) {
  int n = n_params;
  int K = constraints.nrow();
  if (mode.size() != n || perm.size() != n ||
      L_flat.size() != static_cast<size_t>(n) * n ||
      (K > 0 && (constraints.ncol() != n || kriging.nrow() != n ||
                 kriging.ncol() != K))) {
    stop("mode, perm, L_flat, constraints and kriging do not match n_params");
  }
  for (int a = 0; a < n; a++) {
    if (perm[a] < 0 || perm[a] >= n) {
      stop("perm refers to a parameter outside 1..%d", n);
    }
  }
  NumericMatrix samples(n_samples, n);

  std::mt19937 rng(seed);
  std::normal_distribution<double> std_normal(0.0, 1.0);

  std::vector<double> z(n), wp(n), w(n), t(K);
  for (int s = 0; s < n_samples; s++) {
    for (int j = 0; j < n; j++) {
      z[j] = std_normal(rng);
    }

    // L is the Cholesky factor of the precision P in the ordering perm, so
    // L'^{-1} z ~ N(0, P^{-1}) in that ordering
    spjam_linalg::solve_upper_dense(L_flat, z, wp, n);
    for (int a = 0; a < n; a++) {
      w[perm[a]] = wp[a];
    }

    // Conditioning by kriging: w - kriging * (constraints * w) satisfies the
    // constraints and has the distribution of w given constraints * w = 0
    for (int r = 0; r < K; r++) {
      double sum = 0.0;
      for (int j = 0; j < n; j++) {
        sum += constraints(r, j) * w[j];
      }
      t[r] = sum;
    }
    for (int j = 0; j < n; j++) {
      double corr = 0.0;
      for (int r = 0; r < K; r++) {
        corr += kriging(j, r) * t[r];
      }
      samples(s, j) = mode[j] + w[j] - corr;
    }
  }

  return samples;
}
