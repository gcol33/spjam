// ordering.h
// Bandwidth-reducing ordering of a sparse symmetric matrix

#ifndef SPJAM_ORDERING_H
#define SPJAM_ORDERING_H

#include <vector>
#include <algorithm>

namespace spjam_linalg {

// Reverse Cuthill-McKee ordering of the nonzero pattern of H
//
// H is n x n row-major and symmetric. The first n_dense variables couple to
// almost all others (fixed effects); they are left out of the graph and placed
// last, where their rows cause no fill in the rest of the factor.
//
// Returns perm with perm[new position] = old index.
inline std::vector<int> bandwidth_ordering(const std::vector<double>& H, int n,
                                           int n_dense) {
  std::vector<std::vector<int>> neighbours(n);
  for (int i = n_dense; i < n; i++) {
    const double* row = &H[static_cast<size_t>(i) * n];
    for (int j = n_dense; j < n; j++) {
      if (j != i && row[j] != 0.0) neighbours[i].push_back(j);
    }
  }
  auto by_degree = [&](int a, int b) {
    if (neighbours[a].size() != neighbours[b].size()) {
      return neighbours[a].size() < neighbours[b].size();
    }
    return a < b;
  };
  for (int i = n_dense; i < n; i++) {
    std::sort(neighbours[i].begin(), neighbours[i].end(), by_degree);
  }

  // Appends the breadth-first traversal of the component of start to order
  std::vector<int> visited(n, -1);
  int sweep = 0;
  auto traverse = [&](int start, std::vector<int>& order) {
    size_t head = order.size();
    order.push_back(start);
    visited[start] = sweep;
    for (; head < order.size(); head++) {
      int i = order[head];
      for (int j : neighbours[i]) {
        if (visited[j] != sweep) {
          visited[j] = sweep;
          order.push_back(j);
        }
      }
    }
    sweep++;
  };

  std::vector<int> perm;
  perm.reserve(n);
  std::vector<int> far;
  for (int i = n_dense; i < n; i++) {
    if (visited[i] >= 0) continue;
    // Two sweeps move the start to the periphery of the component, which
    // keeps the levels of the final traversal narrow
    int start = i;
    for (int s = 0; s < 2; s++) {
      far.clear();
      traverse(start, far);
      start = far.back();
    }
    traverse(start, perm);
  }
  std::reverse(perm.begin(), perm.end());

  for (int j = 0; j < n_dense; j++) perm.push_back(j);
  return perm;
}

} // namespace spjam_linalg

#endif // SPJAM_ORDERING_H
