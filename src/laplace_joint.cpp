// laplace_joint.cpp
// Joint Laplace approximation engine for preferential sampling models

#include "laplace_joint.h"
#include "likelihood.h"
#include "linalg_utils.h"
#include "ordering.h"
#include <Rcpp.h>
#include <cmath>
#include <algorithm>
#include <limits>
#include <vector>

namespace spjam {

JointParamLayout make_layout(int p_eco, int p_samp, int n_spatial,
                             bool has_shared) {
  JointParamLayout layout;
  layout.p_eco = p_eco;
  layout.p_samp = p_samp;
  layout.n_spatial = n_spatial;
  layout.beta_eco_start = 0;
  layout.beta_samp_start = p_eco;

  int next = p_eco + p_samp;
  layout.s_shared_start = -1;
  if (has_shared) {
    layout.s_shared_start = next;
    next += n_spatial;
  }
  layout.s_eco_start = next;
  next += n_spatial;
  layout.s_samp_start = next;
  next += n_spatial;
  layout.total_params = next;
  return layout;
}

namespace {

const double kLog2Pi = std::log(2.0 * M_PI);

// Sufficient-increase constant of the Armijo condition
const double kArmijo = 1e-4;

// Step lengths down to 2^-kMaxHalvings are tried before the search gives up
const int kMaxHalvings = 40;

// Rows of a linear predictor  eta = D x  over the whole latent vector:
// fixed effects F beta, plus the projection A of the term's own field, plus
// shared_coef times the projection of the shared field.
SparseRows build_design(const std::vector<double>& F_flat, int p,
                        int beta_start, const SparseRows& A,
                        int shared_start, double shared_coef, int own_start) {
  int n_rows = A.n_rows();
  bool use_shared = (shared_start >= 0 && shared_coef != 0.0);

  SparseRows D;
  D.row_ptr.reserve(n_rows + 1);
  D.row_ptr.push_back(0);
  for (int i = 0; i < n_rows; i++) {
    for (int j = 0; j < p; j++) {
      D.col_idx.push_back(beta_start + j);
      D.vals.push_back(F_flat[i * p + j]);
    }
    for (int k = A.row_ptr[i]; k < A.row_ptr[i + 1]; k++) {
      if (use_shared) {
        D.col_idx.push_back(shared_start + A.col_idx[k]);
        D.vals.push_back(shared_coef * A.vals[k]);
      }
      D.col_idx.push_back(own_start + A.col_idx[k]);
      D.vals.push_back(A.vals[k]);
    }
    D.row_ptr.push_back(static_cast<int>(D.col_idx.size()));
  }
  return D;
}

inline double row_dot(const SparseRows& D, int i,
                      const std::vector<double>& x) {
  double sum = 0.0;
  for (int k = D.row_ptr[i]; k < D.row_ptr[i + 1]; k++) {
    sum += D.vals[k] * x[D.col_idx[k]];
  }
  return sum;
}

// grad += w * D[i, ]'
inline void add_row(const SparseRows& D, int i, double w,
                    std::vector<double>& grad) {
  for (int k = D.row_ptr[i]; k < D.row_ptr[i + 1]; k++) {
    grad[D.col_idx[k]] += w * D.vals[k];
  }
}

// H += w * D[i, ]' D[i, ]
inline void add_outer(const SparseRows& D, int i, double w,
                      std::vector<double>& H, int n) {
  for (int a = D.row_ptr[i]; a < D.row_ptr[i + 1]; a++) {
    double wa = w * D.vals[a];
    double* H_row = &H[static_cast<size_t>(D.col_idx[a]) * n];
    for (int b = D.row_ptr[i]; b < D.row_ptr[i + 1]; b++) {
      H_row[D.col_idx[b]] += wa * D.vals[b];
    }
  }
}

struct FieldBlock {
  const FieldPrior* prior;
  int start;
};

// Joint density of data and latent vector for fixed hyperparameters
class JointModel {
 public:
  explicit JointModel(const JointModelData& data) : d_(data) {
    const JointParamLayout& lay = d_.layout;
    eco_ = build_design(d_.X_eco_flat, lay.p_eco, lay.beta_eco_start,
                        d_.A_obs, lay.s_shared_start, 1.0, lay.s_eco_start);
    points_ = build_design(d_.Z_samp_flat, lay.p_samp, lay.beta_samp_start,
                           d_.A_obs, lay.s_shared_start, d_.beta_share,
                           lay.s_samp_start);
    quad_ = build_design(d_.Z_quad_flat, lay.p_samp, lay.beta_samp_start,
                         d_.A_quad, lay.s_shared_start, d_.beta_share,
                         lay.s_samp_start);

    if (lay.has_shared()) {
      fields_.push_back({&d_.prior_shared, lay.s_shared_start});
    }
    fields_.push_back({&d_.prior_eco, lay.s_eco_start});
    fields_.push_back({&d_.prior_samp, lay.s_samp_start});
  }

  int n_params() const { return d_.layout.total_params; }
  int n_fixed() const { return d_.layout.p_eco + d_.layout.p_samp; }
  const std::vector<FieldBlock>& fields() const { return fields_; }

  // log p(y, points, x | hyperparameters), with the two log-likelihoods
  // returned separately
  double log_joint(const std::vector<double>& x,
                   double& log_lik_eco, double& log_lik_samp) const {
    log_lik_eco = 0.0;
    for (int i = 0; i < eco_.n_rows(); i++) {
      log_lik_eco += compute_log_lik(d_.family, d_.y[i], d_.n_trials[i],
                                     row_dot(eco_, i, x),
                                     d_.phi_overdispersion);
    }

    // Log-Gaussian Cox process: sum of log-intensities at the points minus
    // the integrated intensity
    log_lik_samp = 0.0;
    for (int i = 0; i < points_.n_rows(); i++) {
      log_lik_samp += row_dot(points_, i, x);
    }
    for (int q = 0; q < quad_.n_rows(); q++) {
      log_lik_samp -= d_.quad_weights[q] *
                      spjam_linalg::safe_exp(row_dot(quad_, q, x));
    }

    return log_lik_eco + log_lik_samp + log_prior(x);
  }

  // Gradient of the log joint density and Hessian of its negative
  void derivatives(const std::vector<double>& x, std::vector<double>& grad,
                   std::vector<double>& H) const {
    int n = n_params();
    std::fill(grad.begin(), grad.end(), 0.0);
    std::fill(H.begin(), H.end(), 0.0);

    for (int i = 0; i < eco_.n_rows(); i++) {
      double eta = row_dot(eco_, i, x);
      add_row(eco_, i,
              compute_grad(d_.family, d_.y[i], d_.n_trials[i], eta,
                           d_.phi_overdispersion),
              grad);
      add_outer(eco_, i,
                compute_neg_hess(d_.family, d_.y[i], d_.n_trials[i], eta,
                                 d_.phi_overdispersion),
                H, n);
    }

    // The log-intensity at the points is linear in x: gradient only
    for (int i = 0; i < points_.n_rows(); i++) {
      add_row(points_, i, 1.0, grad);
    }
    for (int q = 0; q < quad_.n_rows(); q++) {
      double wlam = d_.quad_weights[q] *
                    spjam_linalg::safe_exp(row_dot(quad_, q, x));
      add_row(quad_, q, -wlam, grad);
      add_outer(quad_, q, wlam, H, n);
    }

    int n_sp = d_.layout.n_spatial;
    for (const FieldBlock& f : fields_) {
      const double* Q = f.prior->Q.data();
      for (int i = 0; i < n_sp; i++) {
        const double* Q_row = &Q[static_cast<size_t>(i) * n_sp];
        double* H_row = &H[static_cast<size_t>(f.start + i) * n + f.start];
        grad[f.start + i] -=
          spjam_linalg::dot_product(Q_row, &x[f.start], n_sp);
        for (int j = 0; j < n_sp; j++) {
          H_row[j] += Q_row[j];
        }
      }
    }

    for (int j = 0; j < n_fixed(); j++) {
      grad[j] -= d_.tau_beta * x[j];
      H[static_cast<size_t>(j) * n + j] += d_.tau_beta;
    }
  }

 private:
  double log_prior(const std::vector<double>& x) const {
    int n_sp = d_.layout.n_spatial;
    int rank = n_sp - d_.n_constraints;
    double lp = 0.0;

    for (const FieldBlock& f : fields_) {
      const double* Q = f.prior->Q.data();
      double qf = 0.0;
      for (int i = 0; i < n_sp; i++) {
        qf += x[f.start + i] *
              spjam_linalg::dot_product(&Q[static_cast<size_t>(i) * n_sp],
                                        &x[f.start], n_sp);
      }
      lp += -0.5 * qf + 0.5 * f.prior->log_det - 0.5 * rank * kLog2Pi;
    }

    double beta_ss = 0.0;
    for (int j = 0; j < n_fixed(); j++) {
      beta_ss += x[j] * x[j];
    }
    lp += -0.5 * d_.tau_beta * beta_ss +
          0.5 * n_fixed() * (std::log(d_.tau_beta) - kLog2Pi);
    return lp;
  }

  const JointModelData& d_;
  SparseRows eco_;
  SparseRows points_;
  SparseRows quad_;
  std::vector<FieldBlock> fields_;
};

// Linear constraints C x = 0 on the whole latent vector: the per-field
// constraints repeated for every field
struct ConstraintSystem {
  int K;
  int n;
  std::vector<double> C;    // [K x n] row-major
  double log_det_CCt;

  const double* row(int r) const { return &C[static_cast<size_t>(r) * n]; }
};

bool build_constraints(const JointModelData& d,
                       const std::vector<FieldBlock>& fields,
                       ConstraintSystem& cs) {
  int k = d.n_constraints;
  int n_sp = d.layout.n_spatial;
  cs.n = d.layout.total_params;
  cs.K = k * static_cast<int>(fields.size());
  cs.C.assign(static_cast<size_t>(cs.K) * cs.n, 0.0);
  cs.log_det_CCt = 0.0;
  if (cs.K == 0) return true;

  int r = 0;
  for (const FieldBlock& f : fields) {
    for (int c = 0; c < k; c++, r++) {
      std::copy(&d.constraints[static_cast<size_t>(c) * n_sp],
                &d.constraints[static_cast<size_t>(c + 1) * n_sp],
                &cs.C[static_cast<size_t>(r) * cs.n + f.start]);
    }
  }

  std::vector<double> CCt(static_cast<size_t>(cs.K) * cs.K);
  for (int a = 0; a < cs.K; a++) {
    for (int b = 0; b < cs.K; b++) {
      CCt[a * cs.K + b] = spjam_linalg::dot_product(cs.row(a), cs.row(b), cs.n);
    }
  }
  std::vector<double> L;
  return spjam_linalg::cholesky_envelope(CCt, L, cs.log_det_CCt, cs.K);
}

// Factorization of the Hessian H restricted to the subspace C x = 0.
//
// H + C'C equals H on the subspace and is positive definite whenever H is
// positive definite there, so it is factorized in place of H. Solutions and
// samples are brought back to the subspace by conditioning by kriging
// (Rue & Held 2005, Gaussian Markov Random Fields, section 2.3.3).
//
// The factorization uses a bandwidth-reducing ordering of the latent vector,
// found from the first matrix that is factorized. L is in this ordering;
// everything else is in the original one.
struct ConstrainedFactor {
  int n_fixed;              // Number of fixed effects at the start of x
  std::vector<int> perm;    // Ordering: position -> index in x
  std::vector<double> L;    // Cholesky factor of (H + C'C)[perm, perm]
  std::vector<double> W;    // (H + C'C)^{-1} C', [n x K] row-major
  std::vector<double> L_S;  // Cholesky factor of S = C W
  double log_det;           // log|Z' H Z| for an orthonormal basis Z of the
                            // subspace: log|H + C'C| + log|S| - log|C C'|

  explicit ConstrainedFactor(int n_fixed_) : n_fixed(n_fixed_) {}

  bool factorize(const std::vector<double>& H, const ConstraintSystem& cs) {
    int n = cs.n;
    int K = cs.K;

    std::vector<double> Ht(H);
    for (int r = 0; r < K; r++) {
      const double* c = cs.row(r);
      for (int i = 0; i < n; i++) {
        if (c[i] == 0.0) continue;
        double* Ht_row = &Ht[static_cast<size_t>(i) * n];
        for (int j = 0; j < n; j++) {
          Ht_row[j] += c[i] * c[j];
        }
      }
    }

    if (perm.empty()) {
      perm = spjam_linalg::bandwidth_ordering(Ht, n, n_fixed);
    }
    std::vector<double> Hp(Ht.size());
    for (int a = 0; a < n; a++) {
      const double* Ht_row = &Ht[static_cast<size_t>(perm[a]) * n];
      double* Hp_row = &Hp[static_cast<size_t>(a) * n];
      for (int b = 0; b < n; b++) {
        Hp_row[b] = Ht_row[perm[b]];
      }
    }

    if (!spjam_linalg::cholesky_envelope(Hp, L, log_det, n)) return false;
    if (K == 0) return true;

    W.assign(static_cast<size_t>(n) * K, 0.0);
    std::vector<double> rhs(n), col(n);
    for (int r = 0; r < K; r++) {
      std::copy(cs.row(r), cs.row(r) + n, rhs.begin());
      solve(rhs, col);
      for (int i = 0; i < n; i++) {
        W[static_cast<size_t>(i) * K + r] = col[i];
      }
    }

    std::vector<double> S(static_cast<size_t>(K) * K, 0.0);
    for (int a = 0; a < K; a++) {
      const double* c = cs.row(a);
      for (int i = 0; i < n; i++) {
        if (c[i] == 0.0) continue;
        for (int b = 0; b < K; b++) {
          S[a * K + b] += c[i] * W[static_cast<size_t>(i) * K + b];
        }
      }
    }
    double log_det_S;
    if (!spjam_linalg::cholesky_envelope(S, L_S, log_det_S, K)) return false;

    log_det += log_det_S - cs.log_det_CCt;
    return true;
  }

  // x = (H + C'C)^{-1} b
  void solve(const std::vector<double>& b, std::vector<double>& x) const {
    int n = static_cast<int>(perm.size());
    std::vector<double> bp(n), xp(n);
    for (int a = 0; a < n; a++) bp[a] = b[perm[a]];
    spjam_linalg::solve_cholesky(L, bp, xp, n);
    for (int a = 0; a < n; a++) x[perm[a]] = xp[a];
  }

  // v <- v - W S^{-1} C v
  void project(std::vector<double>& v, const ConstraintSystem& cs) const {
    int K = cs.K;
    if (K == 0) return;
    std::vector<double> t(K), u(K);
    for (int r = 0; r < K; r++) {
      t[r] = spjam_linalg::dot_product(cs.row(r), v.data(), cs.n);
    }
    spjam_linalg::solve_cholesky(L_S, t, u, K);
    for (int i = 0; i < cs.n; i++) {
      v[i] -= spjam_linalg::dot_product(&W[static_cast<size_t>(i) * K],
                                        u.data(), K);
    }
  }

  // W S^{-1}, [n x K] row-major
  std::vector<double> kriging_matrix(const ConstraintSystem& cs) const {
    int K = cs.K;
    std::vector<double> out(static_cast<size_t>(cs.n) * K);
    std::vector<double> w(K), u(K);
    for (int i = 0; i < cs.n; i++) {
      std::copy(&W[static_cast<size_t>(i) * K],
                &W[static_cast<size_t>(i) * K] + K, w.begin());
      spjam_linalg::solve_cholesky(L_S, w, u, K);
      std::copy(u.begin(), u.end(), &out[static_cast<size_t>(i) * K]);
    }
    return out;
  }
};

} // namespace

JointLaplaceResult joint_laplace_mode(const JointModelData& data,
                                      int max_iter, double tol) {
  JointModel model(data);
  int n = model.n_params();

  JointLaplaceResult result;
  result.converged = false;
  result.n_iter = 0;
  result.n_constraints_total = 0;
  result.log_det_H = std::numeric_limits<double>::quiet_NaN();
  result.log_marginal = std::numeric_limits<double>::quiet_NaN();
  result.log_lik_eco = std::numeric_limits<double>::quiet_NaN();
  result.log_lik_samp = std::numeric_limits<double>::quiet_NaN();

  // The zero vector satisfies the constraints; every step stays on them
  std::vector<double> x(n, 0.0);
  result.mode = x;

  ConstraintSystem cs;
  if (!build_constraints(data, model.fields(), cs)) return result;
  result.n_constraints_total = cs.K;
  result.C_flat = cs.C;

  std::vector<double> grad(n);
  std::vector<double> H(static_cast<size_t>(n) * n);
  std::vector<double> delta(n), x_new(n);
  ConstrainedFactor factor(model.n_fixed());

  double ll_eco, ll_samp;
  double f = model.log_joint(x, ll_eco, ll_samp);
  if (!std::isfinite(f)) return result;

  // ------------------------------------------------------------------
  // Newton-Raphson ascent on the log joint density
  // ------------------------------------------------------------------
  for (int iter = 0; iter < max_iter; iter++) {
    model.derivatives(x, grad, H);
    if (!factor.factorize(H, cs)) break;

    factor.solve(grad, delta);
    factor.project(delta, cs);

    double slope = spjam_linalg::dot_product(grad.data(), delta.data(), n);
    double max_delta = 0.0;
    for (int j = 0; j < n; j++) {
      max_delta = std::max(max_delta, std::abs(delta[j]));
    }
    if (!std::isfinite(slope) || !std::isfinite(max_delta)) break;

    // Backtracking line search: halve the step until the log joint density
    // increases by a fraction of what the gradient predicts. Rounding in
    // the density can hide the increase of a step below the tolerance, so
    // such a step is taken at full length.
    double step = 1.0;
    double f_new = f;
    bool accepted = false;
    for (int h = 0; h <= kMaxHalvings; h++) {
      for (int j = 0; j < n; j++) {
        x_new[j] = x[j] + step * delta[j];
      }
      f_new = model.log_joint(x_new, ll_eco, ll_samp);
      if (std::isfinite(f_new) &&
          (max_delta < tol || f_new >= f + kArmijo * step * slope)) {
        accepted = true;
        break;
      }
      step *= 0.5;
    }
    if (!accepted) break;

    x.swap(x_new);
    f = f_new;
    result.n_iter = iter + 1;

    if (max_delta < tol) {
      result.converged = true;
      break;
    }
  }

  // ------------------------------------------------------------------
  // Laplace approximation at the last iterate
  // ------------------------------------------------------------------
  result.mode = x;
  model.derivatives(x, grad, H);
  result.H_flat = H;

  if (!factor.factorize(H, cs)) {
    result.converged = false;
    return result;
  }

  f = model.log_joint(x, ll_eco, ll_samp);
  result.log_lik_eco = ll_eco;
  result.log_lik_samp = ll_samp;
  result.perm = factor.perm;
  result.L_flat = factor.L;
  result.kriging_flat = factor.kriging_matrix(cs);
  result.log_det_H = factor.log_det;

  // log p(y | theta) ~ log p(y, x* | theta) - 0.5 log|H| + d/2 log(2 pi),
  // with d the dimension of the constrained subspace
  result.log_marginal = f - 0.5 * factor.log_det + 0.5 * (n - cs.K) * kLog2Pi;

  return result;
}

} // namespace spjam
