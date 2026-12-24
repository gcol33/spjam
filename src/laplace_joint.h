// laplace_joint.h
// Joint Laplace approximation for preferential sampling models
// Core data structures and function declarations

#ifndef SPJAM_LAPLACE_JOINT_H
#define SPJAM_LAPLACE_JOINT_H

#include <Rcpp.h>
#include <vector>
#include <string>

namespace spjam {

// Sparse matrix in compressed row storage (0-based column indices)
struct SparseRows {
  std::vector<int> row_ptr;
  std::vector<int> col_idx;
  std::vector<double> vals;

  int n_rows() const { return static_cast<int>(row_ptr.size()) - 1; }
};

// Zero-mean Gaussian prior of one latent spatial field
struct FieldPrior {
  std::vector<double> Q;  // Precision, [n_spatial x n_spatial] row-major
  double log_det;         // log-determinant of Q on the subspace that the
                          // linear constraints leave free
};

// Layout of the latent parameter vector x
// With a shared field: x = [beta_eco | beta_samp | S_shared | S_eco | S_samp]
// Without:             x = [beta_eco | beta_samp | S_eco | S_samp]
struct JointParamLayout {
  int p_eco;           // Number of ecological fixed effects (incl. intercept)
  int p_samp;          // Number of sampling fixed effects (incl. intercept)
  int n_spatial;       // Number of basis functions of one spatial field

  int beta_eco_start;
  int beta_samp_start;
  int s_shared_start;   // -1 without a shared field
  int s_eco_start;
  int s_samp_start;
  int total_params;

  bool has_shared() const { return s_shared_start >= 0; }
};

JointParamLayout make_layout(int p_eco, int p_samp, int n_spatial,
                             bool has_shared);

// Data and hyperparameter-dependent quantities of one joint model
//
// Linear predictors, with A the projection from the basis functions of a
// spatial field to locations:
//   eta_eco  = X_eco  beta_eco  + A_obs  (S_shared + S_eco)
//   eta_samp = Z_samp beta_samp + A_obs  (beta_share S_shared + S_samp)
//   eta_quad = Z_quad beta_samp + A_quad (beta_share S_shared + S_samp)
struct JointModelData {
  // Ecological observations
  std::vector<int> y;
  std::vector<int> n_trials;
  std::vector<double> X_eco_flat;    // [N x p_eco] row-major
  std::string family;
  double phi_overdispersion;

  // Sampling process (log-Gaussian Cox process on quadrature points)
  std::vector<double> Z_samp_flat;   // [N x p_samp] row-major
  std::vector<double> Z_quad_flat;   // [N_quad x p_samp] row-major
  std::vector<double> quad_weights;

  // Projections of the spatial fields
  SparseRows A_obs;                  // [N x n_spatial]
  SparseRows A_quad;                 // [N_quad x n_spatial]

  // Priors of the spatial fields (prior_shared unused without a shared field)
  FieldPrior prior_shared;
  FieldPrior prior_eco;
  FieldPrior prior_samp;

  // Linear constraints  constraints * S = 0  that hold for every field,
  // [n_constraints x n_spatial] row-major
  std::vector<double> constraints;
  int n_constraints;

  double beta_share;
  double tau_beta;                   // Prior precision of the fixed effects

  JointParamLayout layout;
};

// Result of joint Laplace mode finding
struct JointLaplaceResult {
  std::vector<double> mode;         // Mode of the latent vector
  std::vector<double> H_flat;       // Hessian of the negative log joint density
                                    // at the mode, row-major
  std::vector<int> perm;            // Ordering of the latent vector used for
                                    // the factorization: position -> index
  std::vector<double> L_flat;       // Cholesky factor of (H + C'C)[perm, perm],
                                    // with C the constraints on the whole
                                    // latent vector
  std::vector<double> C_flat;       // C, [n_constraints_total x n] row-major
  std::vector<double> kriging_flat; // (H + C'C)^{-1} C' (C (H + C'C)^{-1} C')^{-1},
                                    // [n x n_constraints_total] row-major
  int n_constraints_total;
  double log_det_H;                 // log-determinant of H on the constrained
                                    // subspace
  double log_marginal;              // Laplace marginal likelihood, NaN when the
                                    // Hessian could not be factorized
  double log_lik_eco;               // Ecological log-likelihood at mode
  double log_lik_samp;              // Sampling log-likelihood at mode
  int n_iter;
  bool converged;
};

// Joint Laplace mode finding for the coupled preferential sampling model
//
// Given the hyperparameters (through the field priors, beta_share and
// phi_overdispersion), find the mode of the latent vector
// x = [betas | spatial fields] by Newton-Raphson with backtracking line
// search, subject to the linear constraints on the fields.
//
// Returns the mode, Hessian, and Laplace marginal likelihood.
JointLaplaceResult joint_laplace_mode(const JointModelData& data,
                                      int max_iter, double tol);

} // namespace spjam

#endif // SPJAM_LAPLACE_JOINT_H
