// Simplicial cohomology, the Alexander-Whitney cup product, cap product, and
// cohomological pairing matrices over Z and F_p (Hatcher 2002, §3.1-§3.2;
// Munkres 1984, §42, §48, §66).
//
// For an abstract simplicial complex K whose k-simplices are oriented in strictly
// increasing vertex order [v_0 < v_1 < ... < v_k]:
//   - A k-cochain is a dense integer vector alpha in Z^{n_k}.
//   - The coboundary delta^k : C^k(K) -> C^{k+1}(K) is the transpose of the
//     simplicial boundary partial_{k+1}, satisfying delta^{k+1} o delta^k = 0.
//   - The Alexander-Whitney cup product alpha cup beta in C^{p+q}(K) evaluates on
//     each (p+q)-simplex [v_0, ..., v_{p+q}] as:
//         (alpha cup beta)([v_0, ..., v_{p+q}]) = alpha([v_0, ..., v_p]) * beta([v_p, ..., v_{p+q}]).
//     It satisfies the exact graded Leibniz rule:
//         delta(alpha cup beta) = (delta alpha) cup beta + (-1)^p alpha cup (delta beta),
//     is strictly associative on cochains, and induces a graded-commutative ring
//     structure on H^*(K; Z) and H^*(K; F_p).
//   - The cap product sigma cap alpha in C_{k-p}(K) pairs a k-chain sigma with a
//     p-cochain alpha via:
//         [v_0, ..., v_k] cap alpha = alpha([v_0, ..., v_p]) * [v_p, ..., v_k].
#pragma once

#include <morphe/algebra/chain_complex.hpp>
#include <morphe/algebra/field_matrix.hpp>
#include <morphe/algebra/smith.hpp>
#include <morphe/arithmetic/integer.hpp>
#include <morphe/arithmetic/modular.hpp>
#include <morphe/arithmetic/rational.hpp>
#include <morphe/topology/simplicial.hpp>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace morphe::topology {

using Cochain = std::vector<arithmetic::Integer>;

inline Cochain zero_cochain(const SimplicialComplex& K, std::size_t degree) {
  return Cochain(K.count(degree), arithmetic::Integer(0));
}

inline Cochain cochain_add(const Cochain& a, const Cochain& b) {
  if (a.size() != b.size()) throw std::invalid_argument("morphe::topology::cochain_add: length mismatch");
  Cochain out(a.size());
  for (std::size_t i = 0; i < a.size(); ++i) out[i] = a[i] + b[i];
  return out;
}

inline Cochain cochain_sub(const Cochain& a, const Cochain& b) {
  if (a.size() != b.size()) throw std::invalid_argument("morphe::topology::cochain_sub: length mismatch");
  Cochain out(a.size());
  for (std::size_t i = 0; i < a.size(); ++i) out[i] = a[i] - b[i];
  return out;
}

inline Cochain cochain_scale(const arithmetic::Integer& c, const Cochain& a) {
  Cochain out(a.size());
  for (std::size_t i = 0; i < a.size(); ++i) out[i] = c * a[i];
  return out;
}

inline Cochain cochain_mod(const Cochain& a, std::int64_t p) {
  if (p < 2) throw std::invalid_argument("morphe::topology::cochain_mod: modulus must be >= 2");
  Cochain out(a.size());
  const arithmetic::Integer P(p);
  for (std::size_t i = 0; i < a.size(); ++i) {
    arithmetic::Integer r = a[i] % P;
    if (r.sign() < 0) r = r + P;
    out[i] = r;
  }
  return out;
}

inline bool cochain_is_zero(const Cochain& a) {
  for (const auto& v : a) {
    if (!v.is_zero()) return false;
  }
  return true;
}

// Simplicial coboundary delta^k : C^k(K; Z) -> C^{k+1}(K; Z).
inline Cochain coboundary(const SimplicialComplex& K, std::size_t degree, const Cochain& alpha) {
  if (alpha.size() != K.count(degree)) {
    throw std::invalid_argument("morphe::topology::coboundary: cochain size does not match C^k(K)");
  }
  if (degree + 1 >= K.simplices.size()) return {};
  const auto& next_simplices = K.simplices[degree + 1];
  Cochain out(next_simplices.size(), arithmetic::Integer(0));
  for (std::size_t idx = 0; idx < next_simplices.size(); ++idx) {
    const Simplex& s = next_simplices[idx];
    arithmetic::Integer sum(0);
    for (std::size_t drop = 0; drop < s.size(); ++drop) {
      Simplex face;
      face.reserve(s.size() - 1);
      for (std::size_t j = 0; j < s.size(); ++j) {
        if (j != drop) face.push_back(s[j]);
      }
      const std::size_t fidx = K.find(face);
      if (fidx != SIZE_MAX) {
        if (drop % 2 == 0) sum = sum + alpha[fidx];
        else sum = sum - alpha[fidx];
      }
    }
    out[idx] = sum;
  }
  return out;
}

inline bool is_cocycle(const SimplicialComplex& K, std::size_t degree, const Cochain& alpha,
                       std::int64_t modulus = 0) {
  Cochain d = coboundary(K, degree, alpha);
  if (modulus >= 2) d = cochain_mod(d, modulus);
  return cochain_is_zero(d);
}

// Alexander-Whitney cup product alpha (degree p) cup beta (degree q) -> C^{p+q}(K; Z).
inline Cochain cup_product(const SimplicialComplex& K,
                           std::size_t p, const Cochain& alpha,
                           std::size_t q, const Cochain& beta) {
  if (alpha.size() != K.count(p) || beta.size() != K.count(q)) {
    throw std::invalid_argument("morphe::topology::cup_product: cochain length mismatch");
  }
  const std::size_t deg = p + q;
  if (deg >= K.simplices.size()) return {};
  const auto& target = K.simplices[deg];
  Cochain out(target.size(), arithmetic::Integer(0));
  for (std::size_t idx = 0; idx < target.size(); ++idx) {
    const Simplex& s = target[idx];
    Simplex front(s.begin(), s.begin() + static_cast<std::ptrdiff_t>(p + 1));
    Simplex back(s.begin() + static_cast<std::ptrdiff_t>(p), s.end());
    const std::size_t fi = K.find(front);
    const std::size_t bi = K.find(back);
    if (fi != SIZE_MAX && bi != SIZE_MAX) {
      out[idx] = alpha[fi] * beta[bi];
    }
  }
  return out;
}

// Cap product: k-chain sigma (dense vector in Z^{n_k}) cap p-cochain alpha -> (k-p)-chain.
inline Cochain cap_product(const SimplicialComplex& K,
                           std::size_t k, const Cochain& sigma,
                           std::size_t p, const Cochain& alpha) {
  if (p > k) throw std::invalid_argument("morphe::topology::cap_product: cochain degree p exceeds chain degree k");
  if (sigma.size() != K.count(k) || alpha.size() != K.count(p)) {
    throw std::invalid_argument("morphe::topology::cap_product: length mismatch");
  }
  const std::size_t rem = k - p;
  Cochain out(K.count(rem), arithmetic::Integer(0));
  const auto& k_simplices = K.simplices[k];
  for (std::size_t idx = 0; idx < k_simplices.size(); ++idx) {
    if (sigma[idx].is_zero()) continue;
    const Simplex& s = k_simplices[idx];
    Simplex front(s.begin(), s.begin() + static_cast<std::ptrdiff_t>(p + 1));
    Simplex back(s.begin() + static_cast<std::ptrdiff_t>(p), s.end());
    const std::size_t fi = K.find(front);
    const std::size_t bi = K.find(back);
    if (fi != SIZE_MAX && bi != SIZE_MAX) {
      out[bi] = out[bi] + sigma[idx] * alpha[fi];
    }
  }
  return out;
}

// Evaluate a k-cochain alpha on a k-chain sigma: <alpha, sigma> = sum_i alpha_i * sigma_i.
inline arithmetic::Integer cochain_eval(const Cochain& alpha, const Cochain& sigma) {
  if (alpha.size() != sigma.size()) {
    throw std::invalid_argument("morphe::topology::cochain_eval: length mismatch");
  }
  arithmetic::Integer s(0);
  for (std::size_t i = 0; i < alpha.size(); ++i) s = s + alpha[i] * sigma[i];
  return s;
}

// Build dense integer coboundary matrix delta^k : C^k -> C^{k+1} (shape n_{k+1} x n_k).
inline algebra::Matrix coboundary_matrix(const SimplicialComplex& K, std::size_t k) {
  const std::size_t cols = K.count(k);
  const std::size_t rows = K.count(k + 1);
  algebra::Matrix D(rows, cols);
  if (rows == 0 || cols == 0) return D;
  const auto& next_s = K.simplices[k + 1];
  for (std::size_t r = 0; r < rows; ++r) {
    const Simplex& s = next_s[r];
    for (std::size_t drop = 0; drop < s.size(); ++drop) {
      Simplex face;
      face.reserve(s.size() - 1);
      for (std::size_t j = 0; j < s.size(); ++j) {
        if (j != drop) face.push_back(s[j]);
      }
      const std::size_t c = K.find(face);
      if (c != SIZE_MAX) {
        D(r, c) = arithmetic::Integer(drop % 2 == 0 ? 1 : -1);
      }
    }
  }
  return D;
}

// Exact F_p cohomology representatives and coboundary membership test (prime p >= 2).
struct CohomologyBasisModP {
  std::size_t degree = 0;
  std::int64_t prime = 2;
  std::size_t betti = 0;
  std::vector<Cochain> cocycle_representatives;  // Basis of H^k(K; F_p), entries in [0, p-1]
  std::vector<Cochain> coboundary_basis;         // Row-echelon basis of B^k(K; F_p)
};

namespace coh_detail {

inline std::int64_t mod_pos(std::int64_t a, std::int64_t p) {
  std::int64_t r = a % p;
  return r < 0 ? r + p : r;
}

inline std::int64_t mod_inv(std::int64_t a, std::int64_t p) {
  a = mod_pos(a, p);
  std::int64_t t = 0, newt = 1;
  std::int64_t r = p, newr = a;
  while (newr != 0) {
    const std::int64_t q = r / newr;
    const std::int64_t tmp_t = t - q * newt;
    t = newt;
    newt = tmp_t;
    const std::int64_t tmp_r = r - q * newr;
    r = newr;
    newr = tmp_r;
  }
  return t < 0 ? t + p : t;
}

// Nullspace basis of m x n matrix A over F_p (returns vectors in F_p^n).
inline std::vector<std::vector<std::int64_t>> nullspace_mod_p(
    std::vector<std::vector<std::int64_t>> A, std::size_t n, std::int64_t p) {
  const std::size_t m = A.size();
  std::vector<std::size_t> pivot_col;
  std::size_t r = 0;
  for (std::size_t c = 0; c < n && r < m; ++c) {
    std::size_t piv = r;
    while (piv < m && mod_pos(A[piv][c], p) == 0) ++piv;
    if (piv == m) continue;
    std::swap(A[piv], A[r]);
    const std::int64_t inv = mod_inv(A[r][c], p);
    for (std::size_t j = c; j < n; ++j) A[r][j] = mod_pos(A[r][j] * inv, p);
    for (std::size_t i = 0; i < m; ++i) {
      if (i == r) continue;
      const std::int64_t f = mod_pos(A[i][c], p);
      if (f == 0) continue;
      for (std::size_t j = c; j < n; ++j) {
        A[i][j] = mod_pos(A[i][j] - f * A[r][j], p);
      }
    }
    pivot_col.push_back(c);
    ++r;
  }
  std::vector<bool> is_piv(n, false);
  for (std::size_t c : pivot_col) is_piv[c] = true;
  std::vector<std::vector<std::int64_t>> basis;
  for (std::size_t free_c = 0; free_c < n; ++free_c) {
    if (is_piv[free_c]) continue;
    std::vector<std::int64_t> v(n, 0);
    v[free_c] = 1;
    for (std::size_t i = 0; i < pivot_col.size(); ++i) {
      v[pivot_col[i]] = mod_pos(-A[i][free_c], p);
    }
    basis.push_back(std::move(v));
  }
  return basis;
}

// Reduce vector v modulo a row-echelon subspace basis (pivot col per row) over F_p.
inline bool in_span_mod_p(std::vector<std::int64_t> v,
                          const std::vector<std::pair<std::size_t, std::vector<std::int64_t>>>& echelon,
                          std::int64_t p) {
  for (const auto& [pc, row] : echelon) {
    const std::int64_t f = mod_pos(v[pc], p);
    if (f == 0) continue;
    for (std::size_t j = pc; j < v.size(); ++j) {
      v[j] = mod_pos(v[j] - f * row[j], p);
    }
  }
  for (std::int64_t x : v) {
    if (mod_pos(x, p) != 0) return false;
  }
  return true;
}

inline void insert_echelon_mod_p(
    std::vector<std::int64_t> v,
    std::vector<std::pair<std::size_t, std::vector<std::int64_t>>>& echelon,
    std::int64_t p) {
  for (const auto& [pc, row] : echelon) {
    const std::int64_t f = mod_pos(v[pc], p);
    if (f == 0) continue;
    for (std::size_t j = pc; j < v.size(); ++j) {
      v[j] = mod_pos(v[j] - f * row[j], p);
    }
  }
  std::size_t pc = 0;
  while (pc < v.size() && mod_pos(v[pc], p) == 0) ++pc;
  if (pc == v.size()) return;
  const std::int64_t inv = mod_inv(v[pc], p);
  for (std::size_t j = pc; j < v.size(); ++j) v[j] = mod_pos(v[j] * inv, p);
  echelon.emplace_back(pc, std::move(v));
}

}  // namespace coh_detail

// Compute explicit cocycle representatives of H^k(K; F_p) and coboundary space B^k(K; F_p).
inline CohomologyBasisModP cohomology_mod_p(const SimplicialComplex& K, std::size_t k,
                                            std::int64_t prime = 2) {
  if (prime < 2) throw std::invalid_argument("morphe::topology::cohomology_mod_p: prime must be >= 2");
  CohomologyBasisModP out;
  out.degree = k;
  out.prime = prime;
  const std::size_t nk = K.count(k);
  if (nk == 0) return out;

  // Z^k = ker(delta^k)
  const algebra::Matrix Dk = coboundary_matrix(K, k);
  std::vector<std::vector<std::int64_t>> A(Dk.rows, std::vector<std::int64_t>(nk, 0));
  for (std::size_t r = 0; r < Dk.rows; ++r) {
    for (std::size_t c = 0; c < nk; ++c) {
      A[r][c] = coh_detail::mod_pos(static_cast<std::int64_t>(Dk(r, c).sign()), prime);
    }
  }
  const auto zk = coh_detail::nullspace_mod_p(std::move(A), nk, prime);

  // B^k = im(delta^{k-1}) (columns of delta^{k-1})
  std::vector<std::pair<std::size_t, std::vector<std::int64_t>>> bk_ech;
  if (k > 0) {
    const algebra::Matrix Dm = coboundary_matrix(K, k - 1);
    for (std::size_t c = 0; c < Dm.cols; ++c) {
      std::vector<std::int64_t> col(nk, 0);
      for (std::size_t r = 0; r < nk; ++r) {
        col[r] = coh_detail::mod_pos(static_cast<std::int64_t>(Dm(r, c).sign()), prime);
      }
      coh_detail::insert_echelon_mod_p(std::move(col), bk_ech, prime);
    }
  }
  for (const auto& [pc, row] : bk_ech) {
    (void)pc;
    Cochain c(nk);
    for (std::size_t i = 0; i < nk; ++i) c[i] = arithmetic::Integer(row[i]);
    out.coboundary_basis.push_back(std::move(c));
  }

  // Quotient Z^k / B^k
  auto span = bk_ech;
  for (const auto& z : zk) {
    if (!coh_detail::in_span_mod_p(z, span, prime)) {
      Cochain rep(nk);
      for (std::size_t i = 0; i < nk; ++i) rep[i] = arithmetic::Integer(z[i]);
      out.cocycle_representatives.push_back(std::move(rep));
      coh_detail::insert_echelon_mod_p(z, span, prime);
    }
  }
  out.betti = out.cocycle_representatives.size();
  return out;
}

// Check whether a k-cocycle alpha is a coboundary (trivial in H^k(K; F_p)).
inline bool is_coboundary_mod_p(const CohomologyBasisModP& basis, const Cochain& alpha) {
  std::vector<std::pair<std::size_t, std::vector<std::int64_t>>> ech;
  for (const auto& row : basis.coboundary_basis) {
    std::vector<std::int64_t> v(row.size(), 0);
    for (std::size_t i = 0; i < row.size(); ++i) {
      v[i] = coh_detail::mod_pos(row[i].to_int64(), basis.prime);
    }
    coh_detail::insert_echelon_mod_p(std::move(v), ech, basis.prime);
  }
  std::vector<std::int64_t> av(alpha.size(), 0);
  for (std::size_t i = 0; i < alpha.size(); ++i) {
    av[i] = coh_detail::mod_pos(alpha[i].to_int64(), basis.prime);
  }
  return coh_detail::in_span_mod_p(std::move(av), ech, basis.prime);
}

// Cup-product pairing matrix M_{ij} = <[e_i] cup [e_j], [K]> mod p for a closed
// d-manifold fundamental cycle [K] (d = p_deg + q_deg).
inline std::vector<std::vector<std::int64_t>> cup_pairing_matrix_mod_p(
    const SimplicialComplex& K,
    std::size_t p_deg, const std::vector<Cochain>& p_basis,
    std::size_t q_deg, const std::vector<Cochain>& q_basis,
    const Cochain& fundamental_cycle,
    std::int64_t prime = 2) {
  std::vector<std::vector<std::int64_t>> M(
      p_basis.size(), std::vector<std::int64_t>(q_basis.size(), 0));
  for (std::size_t i = 0; i < p_basis.size(); ++i) {
    for (std::size_t j = 0; j < q_basis.size(); ++j) {
      const Cochain prod = cup_product(K, p_deg, p_basis[i], q_deg, q_basis[j]);
      const arithmetic::Integer val = cochain_eval(prod, fundamental_cycle);
      M[i][j] = coh_detail::mod_pos(val.to_int64(), prime);
    }
  }
  return M;
}

}  // namespace morphe::topology
