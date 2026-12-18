// Sparse exterior algebra and the Chevalley action of a quadratic space over Q.
#pragma once
#include "field_matrix.hpp"
#include <morphe/arithmetic/rational.hpp>
#include <algorithm>
#include <bit>
#include <cstdint>
#include <map>
#include <optional>

namespace morphe::algebra::exterior {

using Q = arithmetic::Rational;
using Matrix = FieldMatrix<Q>;
using Mask = std::uint64_t;

namespace detail {
inline Mask full(std::size_t n) {
  if (n > 64) throw std::length_error("at most 64 basis vectors");
  return n == 64 ? ~Mask(0) : (Mask(1) << n) - 1;
}
inline Mask low(Mask x) { return x & (0 - x); }
inline int parity(Mask left, Mask right) {
  unsigned n = 0;
  for (; left; left &= left - 1)
    n += std::popcount(right & (low(left) - 1));
  return n % 2 ? -1 : 1;
}
inline void matrix(const Matrix& a) {
  if (a.rows > 64 || a.cols > 64 || a.a.size() != a.rows * a.cols)
    throw std::invalid_argument("invalid matrix dimensions");
}
} // namespace detail

class Multivector {
  std::size_t n_;
  std::map<Mask, Q> terms_;

public:
  explicit Multivector(std::size_t n, Q scalar = 0) : n_(n) {
    detail::full(n);
    if (!scalar.is_zero()) terms_.emplace(0, scalar);
  }
  std::size_t dimension() const { return n_; }
  const auto& terms() const { return terms_; }
  bool is_zero() const { return terms_.empty(); }
  bool homogeneous(unsigned k) const {
    return std::all_of(terms_.begin(), terms_.end(),
                       [&](const auto& pair) { return unsigned(std::popcount(pair.first)) == k; });
  }
  void check(Mask m) const {
    if (m & ~detail::full(n_)) throw std::invalid_argument("blade outside dimension");
  }
  Q coefficient(Mask m) const {
    check(m);
    auto it = terms_.find(m);
    return it == terms_.end() ? Q(0) : it->second;
  }
  void accumulate(Mask m, const Q& c) {
    check(m);
    if (c.is_zero()) return;
    auto [it, fresh] = terms_.try_emplace(m, c);
    if (!fresh && (it->second += c).is_zero()) terms_.erase(it);
  }
  static Multivector blade(std::size_t n, Mask m, Q c = 1) {
    Multivector a(n);
    a.accumulate(m, c);
    return a;
  }
  static Multivector basis(std::size_t n, std::size_t i) {
    if (i >= n || i >= 64) throw std::out_of_range("basis index");
    return blade(n, Mask(1) << i);
  }
  static Multivector vector(const std::vector<Q>& coefficients) {
    Multivector a(coefficients.size());
    for (std::size_t i = 0; i < coefficients.size(); ++i)
      a.accumulate(Mask(1) << i, coefficients[i]);
    return a;
  }
  Multivector grade(unsigned k) const {
    Multivector out(n_);
    for (const auto& [m, c] : terms_)
      if (unsigned(std::popcount(m)) == k) out.accumulate(m, c);
    return out;
  }
  Multivector reverse() const {
    Multivector out(n_);
    for (const auto& [m, c] : terms_)
      out.accumulate(m, std::popcount(m) & 2 ? -c : c);
    return out;
  }
  Multivector involute() const {
    Multivector out(n_);
    for (const auto& [m, c] : terms_)
      out.accumulate(m, std::popcount(m) & 1 ? -c : c);
    return out;
  }
  void compatible(const Multivector& b) const {
    if (n_ != b.n_) throw std::invalid_argument("different vector spaces");
  }
  friend bool operator==(const Multivector&, const Multivector&) = default;
  friend Multivector operator+(Multivector a, const Multivector& b) {
    a.compatible(b);
    for (const auto& [m, c] : b.terms_)
      a.accumulate(m, c);
    return a;
  }
  friend Multivector operator-(Multivector a, const Multivector& b) {
    a.compatible(b);
    for (const auto& [m, c] : b.terms_)
      a.accumulate(m, -c);
    return a;
  }
  friend Multivector operator*(Q s, Multivector a) {
    if (s.is_zero()) return Multivector(a.n_);
    for (auto& [m, c] : a.terms_)
      c *= s;
    return a;
  }
};

inline Multivector wedge(const Multivector& a, const Multivector& b) {
  a.compatible(b);
  Multivector out(a.dimension());
  for (const auto& [i, x] : a.terms())
    for (const auto& [j, y] : b.terms())
      if (!(i & j)) out.accumulate(i | j, Q(detail::parity(i, j)) * x * y);
  return out;
}

// Complement uses the ordered coordinate volume, independent of a metric.
inline Multivector complement(const Multivector& a, bool inverse = false) {
  Multivector out(a.dimension());
  for (const auto& [i, x] : a.terms()) {
    auto j = detail::full(a.dimension()) ^ i;
    out.accumulate(j, Q(inverse ? detail::parity(j, i) : detail::parity(i, j)) * x);
  }
  return out;
}

inline Multivector regressive(const Multivector& a, const Multivector& b) {
  return complement(wedge(complement(a), complement(b)), true);
}

// Exterior extension of a linear map. Column j is the image of e_j.
inline Multivector exterior_power(const Matrix& f, const Multivector& a) {
  detail::matrix(f);
  if (f.cols != a.dimension()) throw std::invalid_argument("linear map domain");
  Multivector out(f.rows);
  for (const auto& [mask, x] : a.terms()) {
    Multivector term(f.rows, x);
    for (Mask m = mask; m && !term.is_zero(); m &= m - 1) {
      Multivector column(f.rows);
      for (std::size_t i = 0; i < f.rows; ++i)
        column.accumulate(Mask(1) << i, f(i, std::countr_zero(m)));
      term = wedge(term, column);
    }
    out = out + term;
  }
  return out;
}

struct BladeFactors {
  Q scale;
  Matrix columns;
  Multivector recompose() const {
    return scale * exterior_power(columns, Multivector::blade(columns.cols, detail::full(columns.cols)));
  }
};

// Recover an affine Grassmannian chart from a nonzero Pluecker coordinate.
// All other minors must agree, including those involving several row swaps.
inline std::optional<BladeFactors> factor(const Multivector& a) {
  if (a.is_zero()) return {};
  const auto& [pivot, scale] = *a.terms().begin();
  const unsigned k = std::popcount(pivot);
  if (!a.homogeneous(k)) return {};
  BladeFactors b{scale, Matrix(a.dimension(), k)};
  std::size_t col = 0;
  for (auto m = pivot; m; m &= m - 1, ++col) {
    const auto flag = detail::low(m);
    const auto others = pivot ^ flag;
    b.columns(std::countr_zero(flag), col) = 1;
    for (std::size_t r = 0; r < a.dimension(); ++r) {
      const Mask bit = Mask(1) << r;
      if (bit & pivot) continue;
      int orientation = detail::parity(flag, others) * detail::parity(bit, others);
      b.columns(r, col) = Q(orientation) * a.coefficient(others | bit) / scale;
    }
  }
  if (b.recompose() != a) return {};
  return b;
}

class Clifford {
  Matrix gram_;

  void space(const Multivector& a) const {
    if (a.dimension() != gram_.rows) throw std::invalid_argument("wrong quadratic space");
  }
  // i_ej on an increasing basis blade. Each removed factor crosses its predecessors.
  Multivector contract_row(std::size_t j, const Multivector& b) const {
    Multivector out(gram_.rows);
    for (const auto& [mask, c] : b.terms()) {
      int sign = 1;
      for (Mask m = mask; m; m &= m - 1) {
        const auto& g = gram_(j, std::countr_zero(m));
        if (!g.is_zero()) out.accumulate(mask ^ detail::low(m), Q(sign) * g * c);
        sign = -sign;
      }
    }
    return out;
  }

public:
  explicit Clifford(Matrix g) : gram_(std::move(g)) {
    detail::matrix(gram_);
    if (gram_ != gram_.transpose()) throw std::invalid_argument("Gram matrix must be symmetric");
  }
  const Matrix& gram() const { return gram_; }
  Multivector contract(const Multivector& v, const Multivector& a) const {
    space(v);
    space(a);
    if (!v.homogeneous(1)) throw std::invalid_argument("contraction by a vector required");
    Multivector out(gram_.rows);
    for (auto& [i, c] : v.terms())
      out = out + c * contract_row(std::countr_zero(i), a);
    return out;
  }

  // C(e_i) = epsilon_i + i_i. For a blade e_i wedge u use
  // C(e_i wedge u) = C(e_i) C(u) - C(i_i u), even for a null frame.
  Multivector product(const Multivector& a, const Multivector& b) const {
    space(a);
    space(b);
    const auto n = gram_.rows;
    std::map<Mask, Multivector> memo{{0, b}};
    auto act = [&](auto&& self, Mask mask) -> const Multivector& {
      if (auto it = memo.find(mask); it != memo.end()) return it->second;
      auto i = std::countr_zero(mask);
      auto tail = mask ^ detail::low(mask);
      const auto& y = self(self, tail);
      auto out = wedge(Multivector::basis(n, i), y) + contract_row(i, y);
      const auto remove = contract_row(i, Multivector::blade(n, tail));
      for (const auto& [m, c] : remove.terms())
        out = out - c * self(self, m);
      return memo.emplace(mask, std::move(out)).first->second;
    };
    Multivector out(n);
    for (const auto& [m, c] : a.terms())
      out = out + c * act(act, m);
    return out;
  }

  Q pairing(const Multivector& a, const Multivector& b) const { return product(a.reverse(), b).coefficient(0); }
  Multivector hodge(const Multivector& a) const {
    space(a);
    return complement(exterior_power(gram_, a));
  }
  Multivector reflect(const Multivector& normal, const Multivector& a) const {
    if (!normal.homogeneous(1)) throw std::invalid_argument("reflection needs a vector normal");
    const Q q = pairing(normal, normal);
    if (q.is_zero()) throw std::domain_error("isotropic normal");
    return (Q(1) / q) * product(product(normal, a.involute()), normal);
  }
};
} // namespace morphe::algebra::exterior
