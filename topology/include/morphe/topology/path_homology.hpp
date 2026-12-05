// GLMY Directed Path Homology of directed graphs / causal event networks
// (Grigor'yan, Lin, Muranov and Yau 2012, "Homologies of path complexes and
// digraphs", arXiv:1207.2834; Grigor'yan, Jimenez, Muranov and Yau 2018;
// Chowdhury and Memoli 2018, "Persistent path homology of directed networks").
//
// Unlike undirected simplicial complexes (which discard causal orientation u -> v),
// GLMY path homology preserves directed causal structure exactly:
//   - Elementary regular p-paths e_{i_0 ... i_p} have i_k != i_{k+1}.
//   - Allowed p-paths A_p(G) satisfy (i_k -> i_{k+1}) in E(G) for all k = 0..p-1.
//   - The boundary operator is
//       partial_p(e_{i_0 ... i_p}) = sum_{k=0}^p (-1)^k e_{i_0 ... hat{i_k} ... i_p}
//     (with any non-regular term containing adjacent equal vertices set to 0).
//   - The partial-invariant chain space is
//       Omega_p(G) = { w in A_p(G) : partial_p(w) in A_{p-1}(G) },
//     which forms a genuine chain complex (partial_{p-1} o partial_p = 0 on Omega_*).
//   - H_p^path(G; Q) = ker(partial_p | Omega_p) / im(partial_{p+1} | Omega_{p+1}).
//
// Key causal distinctions captured directly:
//   - Directed 3-cycle (0->1->2->0):         beta_1 = 1 (irreducible causal feedback loop).
//   - Directed transitive triangle (0->1, 1->2, 0->2): beta_1 = 0 (filled causal 2-cell).
//   - Directed causal diamond (0->1->3, 0->2->3):      beta_1 = 0 (Omega_2 contains e_{013} - e_{023}!).
//   - Bidirected 2-cycle (0->1, 1->0):        beta_1 = 0 (filled via e_{010} in A_2!).
//   - Directed suspension of 4-cycle (octahedron):     beta_2 = 1 (causal 2D cavity!).
#pragma once

#include <morphe/algebra/field_matrix.hpp>
#include <morphe/arithmetic/rational.hpp>

#include <algorithm>
#include <cstddef>
#include <map>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>

namespace morphe::topology {

using DirPath = std::vector<std::size_t>;

struct DirectedGraph {
  std::size_t vertices = 0;
  std::vector<std::pair<std::size_t, std::size_t>> edges;  // directed u -> v (u != v)

  static DirectedGraph from_edges(std::size_t n_vertices,
                                  std::vector<std::pair<std::size_t, std::size_t>> raw_edges) {
    DirectedGraph G;
    G.vertices = n_vertices;
    std::set<std::pair<std::size_t, std::size_t>> uniq;
    for (const auto& [u, v] : raw_edges) {
      if (u >= n_vertices || v >= n_vertices) {
        throw std::invalid_argument("morphe::topology::DirectedGraph: edge endpoint out of range");
      }
      if (u == v) continue;  // Regular path homology excludes self-loops.
      uniq.emplace(u, v);
    }
    G.edges.assign(uniq.begin(), uniq.end());
    return G;
  }
};

struct PathHomologyResult {
  std::size_t max_dim = 0;
  std::vector<std::size_t> allowed_dims;  // dim A_p(G) for p = 0 .. max_dim + 1
  std::vector<std::size_t> omega_dims;    // dim Omega_p(G) for p = 0 .. max_dim + 1
  std::vector<std::size_t> betti;         // beta_p^path(G; Q) for p = 0 .. max_dim
};

namespace glmy_detail {

using Rat = arithmetic::Rational;
using RMat = algebra::FieldMatrix<Rat>;

// Exact nullspace of RMat (m x n) returned as a matrix N whose columns form a basis of ker(A).
inline RMat nullspace_columns(RMat A) {
  const std::size_t m = A.rows;
  const std::size_t n = A.cols;
  std::vector<std::size_t> pivot_col;
  std::size_t r = 0;
  for (std::size_t c = 0; c < n && r < m; ++c) {
    std::size_t piv = r;
    while (piv < m && A(piv, c).is_zero()) ++piv;
    if (piv == m) continue;
    if (piv != r) {
      for (std::size_t j = c; j < n; ++j) std::swap(A(piv, j), A(r, j));
    }
    const Rat inv = Rat(1) / A(r, c);
    for (std::size_t j = c; j < n; ++j) A(r, j) *= inv;
    for (std::size_t i = 0; i < m; ++i) {
      if (i == r || A(i, c).is_zero()) continue;
      const Rat f = A(i, c);
      for (std::size_t j = c; j < n; ++j) A(i, j) -= f * A(r, j);
    }
    pivot_col.push_back(c);
    ++r;
  }
  std::vector<bool> is_piv(n, false);
  for (std::size_t c : pivot_col) is_piv[c] = true;
  std::vector<std::size_t> free_cols;
  for (std::size_t c = 0; c < n; ++c) {
    if (!is_piv[c]) free_cols.push_back(c);
  }
  RMat N(n, free_cols.size());
  for (std::size_t k = 0; k < free_cols.size(); ++k) {
    const std::size_t fc = free_cols[k];
    N(fc, k) = Rat(1);
    for (std::size_t i = 0; i < pivot_col.size(); ++i) {
      N(pivot_col[i], k) = -A(i, fc);
    }
  }
  return N;
}

inline bool is_regular_path(const DirPath& p) {
  for (std::size_t i = 0; i + 1 < p.size(); ++i) {
    if (p[i] == p[i + 1]) return false;
  }
  return true;
}

}  // namespace glmy_detail

// Compute exact GLMY directed path homology over Q up to dimension `max_dim`.
inline PathHomologyResult path_homology(const DirectedGraph& G, std::size_t max_dim = 2) {
  PathHomologyResult out;
  out.max_dim = max_dim;
  const std::size_t top = max_dim + 1;

  // Build adjacency lists.
  std::vector<std::vector<std::size_t>> adj(G.vertices);
  for (const auto& [u, v] : G.edges) adj[u].push_back(v);

  // Enumerate allowed p-paths A_p(G) for p = 0 .. max_dim + 1.
  std::vector<std::vector<DirPath>> allowed(top + 1);
  std::vector<std::map<DirPath, std::size_t>> allowed_idx(top + 1);

  for (std::size_t v = 0; v < G.vertices; ++v) {
    DirPath p{v};
    allowed_idx[0][p] = allowed[0].size();
    allowed[0].push_back(std::move(p));
  }
  for (std::size_t d = 1; d <= top; ++d) {
    for (const DirPath& prev : allowed[d - 1]) {
      const std::size_t last = prev.back();
      for (std::size_t nxt : adj[last]) {
        if (nxt == last) continue;
        DirPath np = prev;
        np.push_back(nxt);
        allowed_idx[d][np] = allowed[d].size();
        allowed[d].push_back(std::move(np));
      }
    }
  }

  out.allowed_dims.resize(top + 1, 0);
  out.omega_dims.resize(top + 1, 0);
  for (std::size_t d = 0; d <= top; ++d) out.allowed_dims[d] = allowed[d].size();

  // Compute Omega_d basis (columns in A_d coordinates) and allowed boundary partial_d|Omega_d -> A_{d-1}.
  // Omega_0 = A_0, Omega_1 = A_1 (since boundary of any allowed edge u->v is v - u in A_0).
  std::vector<glmy_detail::RMat> omega_basis(top + 1);
  std::vector<glmy_detail::RMat> d_on_omega(top + 1);  // maps Omega_d -> A_{d-1}

  omega_basis[0] = glmy_detail::RMat::identity(allowed[0].size());
  out.omega_dims[0] = allowed[0].size();

  for (std::size_t d = 1; d <= top; ++d) {
    const std::size_t na = allowed[d].size();
    const std::size_t na_prev = allowed[d - 1].size();
    if (na == 0) {
      omega_basis[d] = glmy_detail::RMat(0, 0);
      d_on_omega[d] = glmy_detail::RMat(na_prev, 0);
      out.omega_dims[d] = 0;
      continue;
    }

    // Collect all non-allowed regular (d-1)-paths appearing in partial_d(A_d).
    std::map<DirPath, std::size_t> non_allowed_idx;
    std::vector<std::vector<std::pair<std::size_t, int>>> allowed_terms(na);
    std::vector<std::vector<std::pair<std::size_t, int>>> bad_terms(na);

    for (std::size_t col = 0; col < na; ++col) {
      const DirPath& path = allowed[d][col];
      for (std::size_t drop = 0; drop < path.size(); ++drop) {
        DirPath face;
        face.reserve(path.size() - 1);
        for (std::size_t j = 0; j < path.size(); ++j) {
          if (j != drop) face.push_back(path[j]);
        }
        if (!glmy_detail::is_regular_path(face)) continue;
        const int sgn = (drop % 2 == 0) ? 1 : -1;
        const auto it = allowed_idx[d - 1].find(face);
        if (it != allowed_idx[d - 1].end()) {
          allowed_terms[col].emplace_back(it->second, sgn);
        } else {
          auto [bit, inserted] = non_allowed_idx.emplace(std::move(face), non_allowed_idx.size());
          (void)inserted;
          bad_terms[col].emplace_back(bit->second, sgn);
        }
      }
    }

    // Omega_d = ker(projection of partial_d onto non-allowed regular (d-1)-paths).
    if (non_allowed_idx.empty()) {
      omega_basis[d] = glmy_detail::RMat::identity(na);
    } else {
      glmy_detail::RMat P_bad(non_allowed_idx.size(), na);
      for (std::size_t col = 0; col < na; ++col) {
        for (const auto& [row, sgn] : bad_terms[col]) {
          P_bad(row, col) += glmy_detail::Rat(sgn);
        }
      }
      omega_basis[d] = glmy_detail::nullspace_columns(std::move(P_bad));
    }
    out.omega_dims[d] = omega_basis[d].cols;

    // Boundary matrix partial_d : A_d -> A_{d-1}, restricted to Omega_d.
    glmy_detail::RMat D_all(na_prev, na);
    for (std::size_t col = 0; col < na; ++col) {
      for (const auto& [row, sgn] : allowed_terms[col]) {
        D_all(row, col) += glmy_detail::Rat(sgn);
      }
    }
    d_on_omega[d] = (omega_basis[d].cols > 0) ? (D_all * omega_basis[d])
                                              : glmy_detail::RMat(na_prev, 0);
  }

  // Exact Betti numbers beta_p = dim(Omega_p) - rank(partial_p | Omega_p) - rank(partial_{p+1} | Omega_{p+1}).
  std::vector<std::size_t> ranks(top + 1, 0);
  for (std::size_t d = 1; d <= top; ++d) {
    ranks[d] = (d_on_omega[d].rows > 0 && d_on_omega[d].cols > 0) ? d_on_omega[d].rank() : 0;
  }

  out.betti.resize(max_dim + 1, 0);
  for (std::size_t p = 0; p <= max_dim; ++p) {
    const std::size_t ker_dim = out.omega_dims[p] - ranks[p];
    const std::size_t im_dim = (p + 1 <= top) ? ranks[p + 1] : 0;
    out.betti[p] = (ker_dim >= im_dim) ? (ker_dim - im_dim) : 0;
  }
  return out;
}

}  // namespace morphe::topology
