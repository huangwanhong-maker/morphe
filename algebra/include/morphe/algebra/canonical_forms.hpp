// Similarity, cyclic vectors, primary projectors and the additive
// Jordan-Chevalley decomposition over Q. No roots or factoring required.
#pragma once
#include "polynomial_matrix.hpp"
#include <optional>

namespace morphe::algebra::polynomial_matrix {
namespace detail {
inline size_t order(const Matrix& a) {
  if (!valid(a, a.rows, a.rows)) throw std::invalid_argument("expected square matrix of order at most 128");
  return a.rows;
}
inline Poly substitute(const Poly& f, const Poly& y, const Poly& modulus) {
  Poly out;
  for (auto c = f.coefficients().rbegin(); c != f.coefficients().rend(); ++c)
    out = (out * y + Poly(*c)) % modulus;
  return out;
}
} // namespace detail
inline Matrix evaluate(const Poly& f, const Matrix& a) {
  const auto n = detail::order(a);
  Matrix out(n, n);
  for (auto c = f.coefficients().rbegin(); c != f.coefficients().rend(); ++c) {
    out = a * out;
    for (size_t i = 0; i < n; ++i)
      out(i, i) += *c;
  }
  return out;
}
inline Matrix companions(const std::vector<Poly>& factors) {
  size_t n = 0;
  for (const auto& f : factors) {
    if (f.degree() <= 0 || f.leading() != Q(1)) throw std::invalid_argument("expected positive-degree monic factors");
    n += static_cast<size_t>(f.degree());
    if (n > 128) throw std::length_error("companion order exceeds 128");
  }
  Matrix out(n, n);
  size_t start = 0;
  for (const auto& f : factors) {
    const auto degree = static_cast<size_t>(f.degree());
    for (size_t j = 1; j < degree; ++j)
      out(start + j, start + j - 1) = 1;
    for (size_t j = 0; j < degree; ++j)
      out(start + j, start + degree - 1) = -f.coefficient(j);
    start += degree;
  }
  return out;
}
struct Frobenius {
  std::vector<Poly> factors; // nonunit invariant factors in divisibility order
  Matrix basis, inverse;
  Poly minimal() const { return factors.empty() ? Poly(1) : factors.back(); }
  Poly characteristic() const {
    Poly out = 1;
    for (const auto& f : factors)
      out *= f;
    return out;
  }
  Matrix canonical() const { return companions(factors); }
};
// Verification takes place entirely in the original coefficient field.
inline bool verify(const Matrix& a, const Frobenius& f) {
  const auto n = a.rows;
  if (!detail::valid(a, n, n) || !detail::valid(f.basis, n, n) || !detail::valid(f.inverse, n, n)) return false;
  size_t total = 0;
  for (size_t j = 0; j < f.factors.size(); ++j) {
    const auto& p = f.factors[j];
    if (p.degree() < 1 || p.leading() != Q(1) || (j && !(p % f.factors[j - 1]).is_zero())) return false;
    total += static_cast<size_t>(p.degree());
    if (total > n) return false;
  }
  return total == n && f.basis * f.inverse == Matrix::identity(n) && a * f.basis == f.basis * f.canonical();
}
inline Frobenius frobenius(const Matrix& a) {
  const auto n = detail::order(a);
  PolynomialMatrix pencil(n, n);
  for (size_t i = 0; i < n; ++i)
    for (size_t j = 0; j < n; ++j)
      pencil(i, j) = i == j ? Poly::x() - Poly(a(i, j)) : -Poly(a(i, j));
  const auto s = smith(std::move(pencil));
  if (s.rank != n) throw std::logic_error("singular characteristic pencil");
  Frobenius f{{}, Matrix(n, n), {}};
  size_t at = 0;
  for (size_t j = 0; j < n; ++j) {
    const auto& p = s.diagonal(j, j);
    if (p.degree() == 0) continue;
    f.factors.push_back(p);
    // U(xI-A)V=D. The j-th cyclic generator is the image of U^-1 e_j
    // under the map sum x^k v_k -> sum A^k v_k in the original basis.
    int degree = -1;
    for (size_t i = 0; i < n; ++i)
      degree = std::max(degree, s.left_inverse(i, j).degree());
    Matrix v(n, 1);
    for (int k = degree; k >= 0; --k) {
      v = a * v;
      for (size_t i = 0; i < n; ++i)
        v(i, 0) += s.left_inverse(i, j).coefficient(static_cast<size_t>(k));
    }
    for (int k = 0; k < p.degree(); ++k) {
      if (at >= n) throw std::logic_error("invalid cyclic lengths");
      for (size_t i = 0; i < n; ++i)
        f.basis(i, at) = v(i, 0);
      ++at;
      v = a * v;
    }
  }
  f.inverse = f.basis.inverse();
  if (!verify(a, f)) throw std::logic_error("failed rational similarity certificate");
  return f;
}
// Return a witness S satisfying A*S=S*B when A and B are similar.
inline std::optional<Matrix> similarity(const Matrix& a, const Matrix& b) {
  if (detail::order(a) != detail::order(b)) return {};
  auto x = frobenius(a), y = frobenius(b);
  if (x.factors != y.factors) return {};
  return x.basis * y.inverse;
}

struct Decomposition {
  Matrix semisimple, nilpotent;
  Poly square_free_annihilator;
};
inline bool verify(const Matrix& a, const Decomposition& d) {
  const auto n = a.rows;
  auto& s = d.semisimple;
  auto& b = d.nilpotent;
  auto& f = d.square_free_annihilator;
  if (!detail::valid(a, n, n) || !detail::valid(s, n, n) || !detail::valid(b, n, n) || f.is_zero()) return false;
  if (gcd(f, f.derivative()) != Poly(1) || s + b != a || b * s != s * b || !evaluate(f, s).is_zero()) return false;
  // A nilpotent n-by-n matrix has nilpotency index at most n.
  Matrix power = b;
  for (size_t k = 1; k < n && !power.is_zero(); k *= 2)
    power = power * power;
  return power.is_zero();
}
inline Decomposition jordan_chevalley(const Matrix& a, const Frobenius& form) {
  if (!verify(a, form)) throw std::invalid_argument("wrong rational canonical certificate");
  if (!a.rows) return {a, a, 1};
  const auto m = form.minimal(), g = exact_quotient(m, gcd(m, m.derivative()));
  auto u = Poly::x() % m;
  // In the quotient by m, each correction doubles the order of vanishing
  // of g(u) at all geometric roots. The derivative is a unit there.
  for (int multiplicity = 1;; multiplicity *= 2) {
    const auto residual = detail::substitute(g, u, m);
    if (residual.is_zero()) break;
    if (multiplicity >= m.degree()) throw std::logic_error("unresolved square-free lift");
    const auto derivative = detail::substitute(g.derivative(), u, m);
    const auto inv = extended_gcd(derivative, m);
    if (inv.gcd != Poly(1)) throw std::logic_error("noninvertible derivative");
    u = (u - inv.left * residual) % m;
  }
  Matrix s = evaluate(u, a);
  Decomposition out{s, a - s, g};
  if (!verify(a, out)) throw std::logic_error("invalid additive decomposition");
  return out;
}
inline Decomposition jordan_chevalley(const Matrix& a) { return jordan_chevalley(a, frobenius(a)); }

// Project onto ker f(A) along ker g(A). Coprimality and f(A)g(A)=0
// suffice. Neither factor is required to be irreducible.
inline Matrix projector(const Matrix& a, const Poly& f, const Poly& g) {
  if (f.is_zero() || g.is_zero()) throw std::invalid_argument("projector requires two nonzero factors");
  auto witness = extended_gcd(f, g);
  if (witness.gcd != Poly(1)) throw std::invalid_argument("coprime factors required");
  const auto left = evaluate(f, a), right = evaluate(g, a);
  if (!(left * right).is_zero()) throw std::invalid_argument("product does not annihilate matrix");
  auto projection = evaluate(witness.right, a) * right;
  if (!(left * projection).is_zero() || right * projection != right) throw std::logic_error("primary projector failed");
  return projection;
}
} // namespace morphe::algebra::polynomial_matrix
