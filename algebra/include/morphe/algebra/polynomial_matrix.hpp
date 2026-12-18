// Dense rational univariate polynomials and Smith form over Q[x].
#pragma once
#include "field_matrix.hpp"
#include <morphe/arithmetic/rational.hpp>
#include <limits>
#include <stdexcept>

namespace morphe::algebra::polynomial_matrix {
using Q = arithmetic::Rational;
using Matrix = FieldMatrix<Q>;

class Poly {
  std::vector<Q> coeff_;
  void normalize() {
    while (!coeff_.empty() && coeff_.back().is_zero())
      coeff_.pop_back();
    if (coeff_.size() > 4097) throw std::length_error("polynomial degree exceeds 4096");
  }

public:
  Poly() = default;
  Poly(int n) : Poly(Q(n)) {}
  Poly(Q c) {
    if (!c.is_zero()) coeff_.push_back(std::move(c));
  }
  explicit Poly(std::vector<Q> c) : coeff_(std::move(c)) { normalize(); }
  static Poly x() { return Poly(std::vector<Q>{0, 1}); }
  const auto& coefficients() const { return coeff_; }
  bool is_zero() const { return coeff_.empty(); }
  int degree() const { return static_cast<int>(coeff_.size()) - 1; }
  Q coefficient(size_t i) const { return i < coeff_.size() ? coeff_[i] : Q(0); }
  Q leading() const {
    if (is_zero()) throw std::domain_error("zero polynomial has no leading coefficient");
    return coeff_.back();
  }
  friend bool operator==(const Poly&, const Poly&) = default;
  Poly operator-() const {
    auto c = coeff_;
    for (auto& x : c)
      x = -x;
    return Poly(std::move(c));
  }
  Poly& operator+=(const Poly& b) {
    coeff_.resize(std::max(coeff_.size(), b.coeff_.size()));
    for (size_t i = 0; i < b.coeff_.size(); ++i)
      coeff_[i] += b.coeff_[i];
    normalize();
    return *this;
  }
  Poly& operator-=(const Poly& b) { return *this += -b; }
  friend Poly operator+(Poly a, const Poly& b) { return a += b; }
  friend Poly operator-(Poly a, const Poly& b) { return a -= b; }
  friend Poly operator*(const Poly& a, const Poly& b) {
    if (a.is_zero() || b.is_zero()) return {};
    if (a.degree() + b.degree() > 4096) throw std::length_error("polynomial product exceeds degree limit");
    std::vector<Q> c(a.coeff_.size() + b.coeff_.size() - 1);
    for (size_t i = 0; i < a.coeff_.size(); ++i)
      if (!a.coeff_[i].is_zero())
        for (size_t j = 0; j < b.coeff_.size(); ++j)
          if (!b.coeff_[j].is_zero()) c[i + j] += a.coeff_[i] * b.coeff_[j];
    return Poly(std::move(c));
  }
  Poly& operator*=(const Poly& b) { return *this = *this * b; }
  Q at(const Q& x) const {
    Q value;
    for (auto i = coeff_.rbegin(); i != coeff_.rend(); ++i)
      value = value * x + *i;
    return value;
  }
  Poly derivative() const {
    if (degree() <= 0) return {};
    std::vector<Q> d(coeff_.size() - 1);
    for (size_t i = 1; i < coeff_.size(); ++i)
      d[i - 1] = coeff_[i] * Q(static_cast<int>(i));
    return Poly(std::move(d));
  }
  Poly monic() const { return Poly(Q(1) / leading()) * (*this); }
  friend std::pair<Poly, Poly> divide(Poly a, const Poly& b) {
    if (b.is_zero()) throw std::domain_error("polynomial division by zero");
    if (a.degree() < b.degree()) return {Poly{}, std::move(a)};
    std::vector<Q> q(static_cast<size_t>(a.degree() - b.degree() + 1));
    while (a.degree() >= b.degree()) {
      auto shift = static_cast<size_t>(a.degree() - b.degree());
      q[shift] = a.leading() / b.leading();
      for (size_t k = 0; k < b.coeff_.size(); ++k)
        a.coeff_[shift + k] -= q[shift] * b.coeff_[k];
      a.normalize();
    }
    return {Poly(std::move(q)), std::move(a)};
  }
  friend Poly operator%(const Poly& a, const Poly& b) { return divide(a, b).second; }
};
inline Poly exact_quotient(const Poly& a, const Poly& b) {
  auto [q, r] = divide(a, b);
  if (!r.is_zero()) throw std::domain_error("nonzero polynomial remainder");
  return q;
}
struct Bezout {
  Poly gcd, left, right;
};
inline Bezout extended_gcd(Poly a, Poly b) {
  Poly x = 1, y = 0, u = 0, v = 1;
  while (!b.is_zero()) {
    auto [q, r] = divide(a, b);
    auto j = x - q * u, k = y - q * v;
    a = std::move(b);
    b = std::move(r);
    x = std::move(u);
    y = std::move(v);
    u = std::move(j);
    v = std::move(k);
  }
  if (a.is_zero()) return {};
  const Poly inv = Q(1) / a.leading();
  return {inv * a, inv * x, inv * y};
}
inline Poly gcd(Poly a, Poly b) {
  while (!b.is_zero()) {
    auto r = a % b;
    a = std::move(b);
    b = std::move(r);
  }
  return a.is_zero() ? Poly{} : a.monic();
}
// Yun's decomposition: omit units, return monic factors with exponents.
inline std::vector<std::pair<Poly, int>> square_free(const Poly& f) {
  if (f.is_zero()) throw std::domain_error("zero polynomial has no square-free decomposition");
  auto p = f.monic();
  auto repeated = gcd(p, p.derivative()), w = exact_quotient(p, repeated);
  std::vector<std::pair<Poly, int>> out;
  for (int k = 1; w.degree() > 0; ++k) {
    auto common = gcd(w, repeated), factor = exact_quotient(w, common);
    if (factor.degree() > 0) out.emplace_back(std::move(factor), k);
    w = std::move(common);
    repeated = exact_quotient(repeated, w);
  }
  return out;
}
inline Q resultant(const Poly& a, const Poly& b) {
  if (a.is_zero() || b.is_zero()) return 0;
  const auto m = static_cast<size_t>(a.degree()), n = static_cast<size_t>(b.degree());
  if (m + n > 512) throw std::length_error("Sylvester matrix exceeds order limit");
  Matrix s(m + n, m + n);
  for (size_t i = 0; i < n; ++i)
    for (size_t j = 0; j <= m; ++j)
      s(i, i + j) = a.coefficient(m - j);
  for (size_t i = 0; i < m; ++i)
    for (size_t j = 0; j <= n; ++j)
      s(n + i, i + j) = b.coefficient(n - j);
  return s.determinant();
}
inline Q discriminant(const Poly& f) {
  const int n = f.degree();
  if (n < 1) throw std::domain_error("positive degree required");
  const auto d = resultant(f, f.derivative()) / f.leading();
  return n % 4 >= 2 ? -d : d;
}

using PolynomialMatrix = FieldMatrix<Poly>;
struct Smith {
  PolynomialMatrix diagonal, left, right, left_inverse, right_inverse;
  size_t rank = 0;
};
namespace detail {
template <class T> bool valid(const FieldMatrix<T>& a, size_t m, size_t n) {
  return a.rows == m && a.cols == n && m <= 128 && n <= 128 && m * n == a.a.size();
}
inline void swap_rows(PolynomialMatrix& a, size_t i, size_t j) {
  if (i != j)
    for (size_t k = 0; k < a.cols; ++k)
      std::swap(a(i, k), a(j, k));
}
inline void swap_columns(PolynomialMatrix& a, size_t i, size_t j) {
  if (i != j)
    for (size_t k = 0; k < a.rows; ++k)
      std::swap(a(k, i), a(k, j));
}
inline void row_add(PolynomialMatrix& a, size_t i, size_t j, const Poly& q) {
  for (size_t k = 0; k < a.cols; ++k)
    a(i, k) += q * a(j, k);
}
inline void column_add(PolynomialMatrix& a, size_t i, size_t j, const Poly& q) {
  for (size_t k = 0; k < a.rows; ++k)
    a(k, i) += q * a(k, j);
}
} // namespace detail
inline Smith smith(PolynomialMatrix input) {
  const size_t m = input.rows, n = input.cols;
  if (!detail::valid(input, m, n)) throw std::invalid_argument("invalid polynomial matrix or dimensions above 128");
  auto im = PolynomialMatrix::identity(m), in = PolynomialMatrix::identity(n);
  Smith out{std::move(input), im, in, im, in};
  auto& a = out.diagonal;
  auto rows = [&](size_t i, size_t j) {
    detail::swap_rows(a, i, j);
    detail::swap_rows(out.left, i, j);
    detail::swap_columns(out.left_inverse, i, j);
  };
  auto columns = [&](size_t i, size_t j) {
    detail::swap_columns(a, i, j);
    detail::swap_columns(out.right, i, j);
    detail::swap_rows(out.right_inverse, i, j);
  };
  auto add = [&](size_t i, size_t j, Poly q) {
    detail::row_add(a, i, j, q);
    detail::row_add(out.left, i, j, q);
    detail::column_add(out.left_inverse, j, i, -q);
  };
  for (size_t k = 0; k < std::min(m, n); ++k) {
    size_t r = m, c = n;
    for (size_t i = k; i < m; ++i)
      for (size_t j = k; j < n; ++j)
        if (!a(i, j).is_zero() && (r == m || a(i, j).degree() < a(r, c).degree())) {
          r = i;
          c = j;
        }
    if (r == m) break;
    rows(k, r);
    columns(k, c);
    for (;;) {
      bool restart = false;
      for (size_t i = k + 1; i < m; ++i)
        if (!a(i, k).is_zero()) {
          add(i, k, -divide(a(i, k), a(k, k)).first);
          if (!a(i, k).is_zero()) {
            rows(k, i);
            restart = true;
            break;
          }
        }
      if (restart) continue;
      for (size_t j = k + 1; j < n; ++j)
        if (!a(k, j).is_zero()) {
          auto q = -divide(a(k, j), a(k, k)).first;
          detail::column_add(a, j, k, q);
          detail::column_add(out.right, j, k, q);
          detail::row_add(out.right_inverse, k, j, -q);
          if (!a(k, j).is_zero()) {
            columns(k, j);
            restart = true;
            break;
          }
        }
      if (restart) continue;
      // The row and column are cleared. A non-divisible entry in the
      // remaining block gives another Euclidean step after row addition.
      for (size_t i = k + 1; !restart && i < m; ++i)
        for (size_t j = k + 1; j < n; ++j)
          if (!(a(i, j) % a(k, k)).is_zero()) {
            add(k, i, 1);
            restart = true;
            break;
          }
      if (!restart) break;
    }
    const auto lc = a(k, k).leading();
    const Poly scale = Q(1) / lc;
    a(k, k) *= scale;
    for (size_t j = 0; j < m; ++j) {
      out.left(k, j) *= scale;
      out.left_inverse(j, k) *= Poly(lc);
    }
    ++out.rank;
  }
  return out;
}
inline bool verify(const PolynomialMatrix& a, const Smith& s) {
  const auto m = a.rows, n = a.cols;
  if (!detail::valid(a, m, n) || !detail::valid(s.diagonal, m, n) || !detail::valid(s.left, m, m) ||
      !detail::valid(s.left_inverse, m, m) || !detail::valid(s.right, n, n) || !detail::valid(s.right_inverse, n, n) ||
      s.rank > std::min(m, n))
    return false;
  for (size_t i = 0; i < m; ++i)
    for (size_t j = 0; j < n; ++j) {
      const auto& f = s.diagonal(i, j);
      if (i != j || i >= s.rank) {
        if (!f.is_zero()) return false;
        continue;
      }
      if (f.is_zero() || f.leading() != Q(1) || (i && !(f % s.diagonal(i - 1, i - 1)).is_zero())) return false;
    }
  return s.left * a * s.right == s.diagonal && s.left * s.left_inverse == PolynomialMatrix::identity(m) &&
         s.right_inverse * s.right == PolynomialMatrix::identity(n);
}
} // namespace morphe::algebra::polynomial_matrix
