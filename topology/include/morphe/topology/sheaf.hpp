// Cellular Sheaf Cohomology and Hodge Sheaf Laplacians over exact Q (Hansen and
// Ghrist 2019, "Toward a spectral theory of cellular sheaves", J. Appl. Comput.
// Topology 3, 315-358; Curry 2014, Sheaves, Cosheaves and Applications).
//
// A cellular sheaf F on a 2-complex (vertices V, oriented edges E = (u -> v),
// optional 2-faces F_2 bounded by signed edge cycles) assigns:
//   - a vector space stalk F(v) = Q^{d_v} to each vertex v,
//   - a stalk F(e) = Q^{d_e} to each edge e = (u -> v) with linear restriction
//     maps F_{u <| e} : F(u) -> F(e) and F_{v <| e} : F(v) -> F(e),
//   - optionally a stalk F(f) = Q^{d_f} to each 2-cell f with signed edge
//     restriction maps F_{e <| f} : F(e) -> F(f).
// The 0-coboundary is (delta^0 x)_e = F_{v <| e} x_v - F_{u <| e} x_u.
//   - H^0(X; F) = ker(delta^0): global coherent sections (consensus states).
//   - H^1(X; F) = ker(delta^1) / im(delta^0): irreducible frustration obstructions
//     (cyclic relational inconsistencies that no global state assignment resolves).
//   - L_0 = (delta^0)^T delta^0: Hodge 0-sheaf Laplacian with exact Dirichlet
//     frustration energy E_F(x) = ||delta^0 x||_2^2 = x^T L_0 x.
#pragma once

#include <morphe/algebra/field_matrix.hpp>
#include <morphe/arithmetic/rational.hpp>

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

namespace morphe::topology {

using Rational = arithmetic::Rational;
using RatMatrix = algebra::FieldMatrix<Rational>;

struct SheafEdge {
  std::size_t tail = 0;     // vertex u
  std::size_t head = 0;     // vertex v
  std::size_t stalk_dim = 1;
  RatMatrix res_tail;       // F_{u <| e}: stalk_dim x d_u
  RatMatrix res_head;       // F_{v <| e}: stalk_dim x d_v
};

struct SheafFace {
  std::size_t stalk_dim = 1;
  // Each entry: (edge_index, signed restriction map sgn * F_{e <| f} of shape stalk_dim x d_e)
  std::vector<std::pair<std::size_t, RatMatrix>> edge_maps;
};

struct CellularSheaf {
  std::vector<std::size_t> vertex_dims;
  std::vector<SheafEdge> edges;
  std::vector<SheafFace> faces;

  std::size_t total_c0() const {
    std::size_t s = 0;
    for (std::size_t d : vertex_dims) s += d;
    return s;
  }
  std::size_t total_c1() const {
    std::size_t s = 0;
    for (const auto& e : edges) s += e.stalk_dim;
    return s;
  }
  std::size_t total_c2() const {
    std::size_t s = 0;
    for (const auto& f : faces) s += f.stalk_dim;
    return s;
  }

  // Build exact coboundary matrix delta^0 : C^0(X; F) -> C^1(X; F).
  RatMatrix coboundary0() const {
    std::vector<std::size_t> v_off(vertex_dims.size(), 0);
    std::size_t cur = 0;
    for (std::size_t v = 0; v < vertex_dims.size(); ++v) {
      v_off[v] = cur;
      cur += vertex_dims[v];
    }
    const std::size_t c0 = cur;
    const std::size_t c1 = total_c1();
    RatMatrix D0(c1, c0);
    std::size_t e_off = 0;
    for (const auto& e : edges) {
      if (e.tail >= vertex_dims.size() || e.head >= vertex_dims.size()) {
        throw std::invalid_argument("morphe::topology::CellularSheaf: edge vertex out of range");
      }
      if (e.res_tail.rows != e.stalk_dim || e.res_tail.cols != vertex_dims[e.tail] ||
          e.res_head.rows != e.stalk_dim || e.res_head.cols != vertex_dims[e.head]) {
        throw std::invalid_argument("morphe::topology::CellularSheaf: edge restriction map shape mismatch");
      }
      for (std::size_t r = 0; r < e.stalk_dim; ++r) {
        for (std::size_t c = 0; c < vertex_dims[e.head]; ++c) {
          D0(e_off + r, v_off[e.head] + c) += e.res_head(r, c);
        }
        for (std::size_t c = 0; c < vertex_dims[e.tail]; ++c) {
          D0(e_off + r, v_off[e.tail] + c) -= e.res_tail(r, c);
        }
      }
      e_off += e.stalk_dim;
    }
    return D0;
  }

  // Build exact coboundary matrix delta^1 : C^1(X; F) -> C^2(X; F).
  RatMatrix coboundary1() const {
    std::vector<std::size_t> e_off(edges.size(), 0);
    std::size_t cur = 0;
    for (std::size_t ei = 0; ei < edges.size(); ++ei) {
      e_off[ei] = cur;
      cur += edges[ei].stalk_dim;
    }
    const std::size_t c1 = cur;
    const std::size_t c2 = total_c2();
    RatMatrix D1(c2, c1);
    std::size_t f_off = 0;
    for (const auto& f : faces) {
      for (const auto& [ei, M] : f.edge_maps) {
        if (ei >= edges.size()) {
          throw std::invalid_argument("morphe::topology::CellularSheaf: face edge index out of range");
        }
        if (M.rows != f.stalk_dim || M.cols != edges[ei].stalk_dim) {
          throw std::invalid_argument("morphe::topology::CellularSheaf: face restriction map shape mismatch");
        }
        for (std::size_t r = 0; r < f.stalk_dim; ++r) {
          for (std::size_t c = 0; c < edges[ei].stalk_dim; ++c) {
            D1(f_off + r, e_off[ei] + c) += M(r, c);
          }
        }
      }
      f_off += f.stalk_dim;
    }
    return D1;
  }

  // Exact cochain check: delta^1 * delta^0 == 0.
  bool validate_cochain() const {
    if (faces.empty()) return true;
    const RatMatrix D0 = coboundary0();
    const RatMatrix D1 = coboundary1();
    return (D1 * D0).is_zero();
  }
};

namespace sheaf_detail {

// Exact rational nullspace basis of matrix A (rows x cols) via Gauss-Jordan RREF.
inline std::vector<std::vector<Rational>> rational_nullspace(RatMatrix A) {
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
    const Rational inv = Rational(1) / A(r, c);
    for (std::size_t j = c; j < n; ++j) A(r, j) *= inv;
    for (std::size_t i = 0; i < m; ++i) {
      if (i == r || A(i, c).is_zero()) continue;
      const Rational f = A(i, c);
      for (std::size_t j = c; j < n; ++j) A(i, j) -= f * A(r, j);
    }
    pivot_col.push_back(c);
    ++r;
  }
  std::vector<bool> is_piv(n, false);
  for (std::size_t c : pivot_col) is_piv[c] = true;
  std::vector<std::vector<Rational>> basis;
  for (std::size_t fc = 0; fc < n; ++fc) {
    if (is_piv[fc]) continue;
    std::vector<Rational> v(n, Rational(0));
    v[fc] = Rational(1);
    for (std::size_t i = 0; i < pivot_col.size(); ++i) {
      v[pivot_col[i]] = -A(i, fc);
    }
    basis.push_back(std::move(v));
  }
  return basis;
}

inline double rat_to_double(const Rational& r) {
  return std::stod(r.numerator().str()) / std::stod(r.denominator().str());
}

}  // namespace sheaf_detail

struct SheafCohomology {
  std::size_t dim_h0 = 0;
  std::size_t dim_h1 = 0;
  std::size_t dim_h2 = 0;
  std::size_t rank_d0 = 0;
  std::size_t rank_d1 = 0;
  std::vector<std::vector<Rational>> h0_basis;  // Global coherent sections ker(delta^0)
};

// Compute exact rational cellular sheaf cohomology H^0, H^1, H^2 and explicit H^0 basis.
inline SheafCohomology sheaf_cohomology(const CellularSheaf& F) {
  if (!F.validate_cochain()) {
    throw std::invalid_argument("morphe::topology::sheaf_cohomology: delta^1 * delta^0 != 0");
  }
  SheafCohomology out;
  const std::size_t c0 = F.total_c0();
  const std::size_t c1 = F.total_c1();
  const std::size_t c2 = F.total_c2();

  const RatMatrix D0 = F.coboundary0();
  out.h0_basis = sheaf_detail::rational_nullspace(D0);
  out.dim_h0 = out.h0_basis.size();
  out.rank_d0 = c0 - out.dim_h0;

  if (c2 == 0) {
    out.rank_d1 = 0;
    out.dim_h1 = c1 - out.rank_d0;
    out.dim_h2 = 0;
  } else {
    const RatMatrix D1 = F.coboundary1();
    out.rank_d1 = D1.rank();
    out.dim_h1 = (c1 - out.rank_d1) - out.rank_d0;
    out.dim_h2 = c2 - out.rank_d1;
  }
  return out;
}

// Exact Hodge 0-sheaf Laplacian L_0 = (delta^0)^T delta^0 over Q.
inline RatMatrix sheaf_laplacian0(const CellularSheaf& F) {
  const RatMatrix D0 = F.coboundary0();
  return D0.transpose() * D0;
}

// Exact Hodge 1-sheaf Laplacian L_1 = delta^0 (delta^0)^T + (delta^1)^T delta^1 over Q.
inline RatMatrix sheaf_laplacian1(const CellularSheaf& F) {
  const RatMatrix D0 = F.coboundary0();
  RatMatrix L1 = D0 * D0.transpose();
  if (F.total_c2() > 0) {
    const RatMatrix D1 = F.coboundary1();
    L1 = L1 + (D1.transpose() * D1);
  }
  return L1;
}

// Numeric Dirichlet sheaf frustration energy E_F(x) = ||delta^0 x||_2^2 for a real 0-cochain x.
inline double sheaf_dirichlet_energy(const CellularSheaf& F, const std::vector<double>& x) {
  const RatMatrix D0 = F.coboundary0();
  if (x.size() != D0.cols) {
    throw std::invalid_argument("morphe::topology::sheaf_dirichlet_energy: cochain dimension mismatch");
  }
  double energy = 0.0;
  for (std::size_t r = 0; r < D0.rows; ++r) {
    double y = 0.0;
    for (std::size_t c = 0; c < D0.cols; ++c) {
      if (!D0(r, c).is_zero()) y += sheaf_detail::rat_to_double(D0(r, c)) * x[c];
    }
    energy += y * y;
  }
  return energy;
}

// Explicit Euler sheaf heat-flow diffusion x_{k+1} = x_k - step * L_0 x_k driving x toward H^0.
inline std::vector<double> sheaf_heat_flow(const CellularSheaf& F,
                                           std::vector<double> x,
                                           double step,
                                           std::size_t n_steps) {
  const RatMatrix L0 = sheaf_laplacian0(F);
  const std::size_t n = L0.rows;
  if (x.size() != n) {
    throw std::invalid_argument("morphe::topology::sheaf_heat_flow: state dimension mismatch");
  }
  std::vector<double> L0d(n * n, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = 0; j < n; ++j) {
      if (!L0(i, j).is_zero()) L0d[i * n + j] = sheaf_detail::rat_to_double(L0(i, j));
    }
  }
  std::vector<double> next(n, 0.0);
  for (std::size_t s = 0; s < n_steps; ++s) {
    for (std::size_t i = 0; i < n; ++i) {
      double acc = 0.0;
      for (std::size_t j = 0; j < n; ++j) acc += L0d[i * n + j] * x[j];
      next[i] = x[i] - step * acc;
    }
    x.swap(next);
  }
  return x;
}

}  // namespace morphe::topology
