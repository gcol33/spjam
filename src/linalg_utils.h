// linalg_utils.h
// Linear algebra utilities for spjam Laplace engine
// Adapted from numdenom v1.3.0 linalg_fast.h

#ifndef SPJAM_LINALG_UTILS_H
#define SPJAM_LINALG_UTILS_H

#include <vector>
#include <cmath>
#include <cstring>
#include <algorithm>

namespace spjam_linalg {

// Numerically safe exp (clamp to prevent overflow)
inline double safe_exp(double x) {
  if (x > 500.0) return std::exp(500.0);
  if (x < -500.0) return 0.0;
  return std::exp(x);
}

// Dot product with loop unrolling
inline double dot_product(const double* x, const double* y, int n) {
  double sum = 0.0;
  int i = 0;
  for (; i + 3 < n; i += 4) {
    sum += x[i] * y[i] + x[i+1] * y[i+1] +
           x[i+2] * y[i+2] + x[i+3] * y[i+3];
  }
  for (; i < n; i++) {
    sum += x[i] * y[i];
  }
  return sum;
}

// Vector sum
inline double vector_sum(const double* x, int n) {
  double sum = 0.0;
  int i = 0;
  for (; i + 3 < n; i += 4) {
    sum += x[i] + x[i+1] + x[i+2] + x[i+3];
  }
  for (; i < n; i++) {
    sum += x[i];
  }
  return sum;
}

// axpy: y = a*x + y
inline void axpy(double a, const double* x, double* y, int n) {
  int i = 0;
  for (; i + 3 < n; i += 4) {
    y[i] += a * x[i];
    y[i+1] += a * x[i+1];
    y[i+2] += a * x[i+2];
    y[i+3] += a * x[i+3];
  }
  for (; i < n; i++) {
    y[i] += a * x[i];
  }
}

// Matrix-vector multiply: y = X * beta
// X is N x p stored row-major
inline void matvec(const double* X_flat, const double* beta,
                   double* y, int N, int p) {
  for (int i = 0; i < N; i++) {
    y[i] = dot_product(&X_flat[i * p], beta, p);
  }
}

// Transpose matrix-vector: y = X' * z (accumulate)
// X is N x p row-major, z is N-vector, y is p-vector
inline void matvec_transpose_add(const double* X_flat, const double* z,
                                  double* y, int N, int p) {
  for (int i = 0; i < N; i++) {
    for (int j = 0; j < p; j++) {
      y[j] += z[i] * X_flat[i * p + j];
    }
  }
}

// Envelope Cholesky factorization (lower triangular)
// H is n x n stored as flat row-major, L is output (same layout). Row i of L
// is zero left of the first nonzero of row i of H, so the work is limited to
// the envelope of H: all of it for a dense matrix, a narrow band for a sparse
// matrix in a bandwidth-reducing ordering.
// Returns true and sets log_det = log|H| if H is numerically positive
// definite. Returns false at the first pivot that is not positive and finite;
// L and log_det are then undefined.
inline bool cholesky_envelope(const std::vector<double>& H,
                              std::vector<double>& L,
                              double& log_det, int n) {
  L.assign(static_cast<size_t>(n) * n, 0.0);
  log_det = 0.0;

  std::vector<int> first(n);
  for (int i = 0; i < n; i++) {
    const double* H_row = &H[static_cast<size_t>(i) * n];
    double* L_i = &L[static_cast<size_t>(i) * n];
    int f = 0;
    while (f < i && H_row[f] == 0.0) f++;
    first[i] = f;

    for (int j = f; j < i; j++) {
      const double* L_j = &L[static_cast<size_t>(j) * n];
      int k = std::max(f, first[j]);
      double sum = H_row[j];
      if (k < j) sum -= dot_product(L_i + k, L_j + k, j - k);
      L_i[j] = sum / L_j[j];
    }

    double pivot = H_row[i] - dot_product(L_i + f, L_i + f, i - f);
    if (!(pivot > 0.0) || !std::isfinite(pivot)) {
      return false;
    }
    L_i[i] = std::sqrt(pivot);
    log_det += std::log(L_i[i]);
  }

  log_det *= 2.0;  // log|H| = 2 * sum(log(diag(L)))
  return true;
}

// Solve L * z = b (lower triangular, dense, row-major)
inline void solve_lower_dense(const std::vector<double>& L,
                               const std::vector<double>& b,
                               std::vector<double>& z, int n) {
  z = b;
  for (int i = 0; i < n; i++) {
    const double* L_i = &L[static_cast<size_t>(i) * n];
    z[i] = (z[i] - dot_product(L_i, z.data(), i)) / L_i[i];
  }
}

// Solve L' * x = z (upper triangular from Cholesky, dense, row-major)
inline void solve_upper_dense(const std::vector<double>& L,
                               const std::vector<double>& z,
                               std::vector<double>& x, int n) {
  x = z;
  for (int j = n - 1; j >= 0; j--) {
    const double* L_j = &L[static_cast<size_t>(j) * n];
    x[j] /= L_j[j];
    axpy(-x[j], L_j, x.data(), j);
  }
}

// Solve H * x = b via Cholesky (H = L L')
inline void solve_cholesky(const std::vector<double>& L,
                            const std::vector<double>& b,
                            std::vector<double>& x, int n) {
  std::vector<double> z(n);
  solve_lower_dense(L, b, z, n);
  solve_upper_dense(L, z, x, n);
}

} // namespace spjam_linalg

#endif // SPJAM_LINALG_UTILS_H
