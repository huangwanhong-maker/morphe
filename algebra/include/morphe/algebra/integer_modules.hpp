// Effective arithmetic in Z^n / im(A). Relations, coordinates and
// images are columns. The Hermite form below acts on rows.
#pragma once
#include "smith.hpp"
#include <limits>
#include <optional>

namespace morphe::algebra::modules {

namespace detail {
inline bool valid(const Matrix& a) {
  const auto max = a.a.max_size();
  return a.rows <= max && a.cols <= max && (!a.cols || a.rows <= max / a.cols) && a.a.size() == a.rows * a.cols;
}
inline void check(const Matrix& a) {
  if (!valid(a)) throw std::invalid_argument("malformed integer matrix");
}
inline Matrix allocate(std::size_t rows, std::size_t cols) {
  if (cols && rows > std::vector<Integer>().max_size() / cols) throw std::length_error("integer matrix too large");
  return Matrix(rows, cols);
}
inline Matrix transpose(const Matrix& a) {
  check(a);
  return a.transpose();
}
inline Matrix columns(const Matrix& a, std::size_t first, std::size_t count) {
  if (first > a.cols || count > a.cols - first) throw std::invalid_argument("invalid column range");
  auto b = allocate(a.rows, count);
  for (std::size_t j = 0; j < count; ++j)
    for (std::size_t i = 0; i < a.rows; ++i)
      b(i, j) = a(i, j + first);
  return b;
}
inline Matrix rows(const Matrix& a, std::size_t first, std::size_t count) {
  return columns(a.transpose(), first, count).transpose();
}
inline Matrix concatenate(const Matrix& a, const Matrix& b) {
  check(a);
  check(b);
  if (a.rows != b.rows) throw std::invalid_argument("different ambient groups");
  if (a.cols > std::vector<Integer>().max_size() - b.cols) throw std::length_error("integer matrix too wide");
  auto c = allocate(a.rows, a.cols + b.cols);
  for (std::size_t i = 0; i < c.rows; ++i) {
    for (std::size_t j = 0; j < a.cols; ++j)
      c(i, j) = a(i, j);
    for (std::size_t j = 0; j < b.cols; ++j)
      c(i, j + a.cols) = b(i, j);
  }
  return c;
}
} // namespace detail

struct Hermite {
  Matrix form, transform, inverse;
  std::vector<std::size_t> pivots;
  std::size_t rank() const { return pivots.size(); }
};

// H = U A. Above each positive pivot the entries lie in [0,pivot).
// Each Euclidean step with a nonzero remainder decreases the pivot magnitude.
inline Hermite row_hermite(Matrix a) {
  detail::check(a);
  const auto m = a.rows, n = a.cols;
  if (m && m > a.a.max_size() / m) throw std::length_error("transform too large");
  Hermite h{std::move(a), Matrix::identity(m), Matrix::identity(m), {}};
  auto& d = h.form;
  auto& u = h.transform;
  auto& v = h.inverse;
  auto swap = [&](std::size_t i, std::size_t j) {
    if (i == j) return;
    for (std::size_t k = 0; k < n; ++k)
      std::swap(d(i, k), d(j, k));
    for (std::size_t k = 0; k < m; ++k) {
      std::swap(u(i, k), u(j, k));
      std::swap(v(k, i), v(k, j));
    }
  };
  auto subtract = [&](std::size_t i, std::size_t j, Integer c) {
    if (c.is_zero()) return;
    for (std::size_t k = 0; k < n; ++k)
      d(i, k) -= c * d(j, k);
    for (std::size_t k = 0; k < m; ++k) {
      u(i, k) -= c * u(j, k);
      v(k, j) += c * v(k, i);
    }
  };
  for (std::size_t j = 0; j < n && h.rank() < m; ++j) {
    const std::size_t r = h.rank();
    std::size_t i = r;
    while (i < m && d(i, j).is_zero())
      ++i;
    if (i == m) continue;
    swap(r, i);
    for (i = r + 1; i < m; ++i) {
      while (!d(i, j).is_zero()) {
        subtract(i, r, d(i, j) / d(r, j));
        if (!d(i, j).is_zero()) swap(r, i);
      }
    }
    if (d(r, j).sign() < 0) {
      for (std::size_t k = 0; k < n; ++k)
        d(r, k) = -d(r, k);
      for (std::size_t k = 0; k < m; ++k) {
        u(r, k) = -u(r, k);
        v(k, r) = -v(k, r);
      }
    }
    for (i = 0; i < r; ++i)
      subtract(i, r, arithmetic::floor_div(d(i, j), d(r, j)));
    h.pivots.push_back(j);
  }
  return h;
}

inline bool verify(const Hermite& h, const Matrix& input) {
  const auto& a = h.form;
  if (!detail::valid(a) || !detail::valid(input) || a.rows != input.rows || a.cols != input.cols || h.rank() > a.rows)
    return false;
  for (auto* m : {&h.transform, &h.inverse})
    if (!detail::valid(*m) || m->rows != a.rows || m->cols != a.rows) return false;
  for (std::size_t i = 0; i < a.rows; ++i) {
    std::size_t k = 0;
    while (k < a.cols && a(i, k).is_zero())
      ++k;
    if (i >= h.rank()) {
      if (k != a.cols) return false;
      continue;
    }
    if (k == a.cols || k != h.pivots[i] || (i && k <= h.pivots[i - 1]) || a(i, k).sign() <= 0) return false;
    for (std::size_t t = 0; t < i; ++t)
      if (a(t, k).sign() < 0 || a(t, k) >= a(i, k)) return false;
  }
  return h.transform * input == a && h.transform * h.inverse == Matrix::identity(a.rows);
}

struct Reduction {
  Matrix coefficients, remainder; // rhs = A * coefficients + remainder
  bool exact() const { return remainder.is_zero(); }
};

class Submodule {
  Hermite h_;

public:
  explicit Submodule(const Matrix& generators) : h_(row_hermite(detail::transpose(generators))) {}
  std::size_t ambient() const { return h_.form.cols; }
  std::size_t rank() const { return h_.rank(); }
  const Hermite& certificate() const { return h_; }
  Matrix basis() const { return detail::rows(h_.form, 0, rank()).transpose(); }
  Matrix kernel() const { return detail::rows(h_.transform, rank(), h_.form.rows - rank()).transpose(); }
  Reduction reduce(Matrix rhs) const {
    detail::check(rhs);
    if (rhs.rows != ambient()) throw std::invalid_argument("different ambient dimensions");
    auto c = detail::allocate(h_.form.rows, rhs.cols);
    for (std::size_t k = 0; k < rank(); ++k) {
      const auto i = h_.pivots[k];
      for (std::size_t j = 0; j < rhs.cols; ++j) {
        const auto q = arithmetic::floor_div(rhs(i, j), h_.form(k, i));
        if (q.is_zero()) continue;
        for (std::size_t row = i; row < rhs.rows; ++row)
          rhs(row, j) -= h_.form(k, row) * q;
        for (std::size_t row = 0; row < c.rows; ++row)
          c(row, j) += h_.transform(k, row) * q;
      }
    }
    return {std::move(c), std::move(rhs)};
  }
  bool contains(const Matrix& b) const { return reduce(b).exact(); }
  std::optional<Integer> index() const {
    if (rank() != ambient()) return {};
    Integer out = 1;
    for (std::size_t j = 0; j < rank(); ++j)
      out *= h_.form(j, j);
    return out;
  }
};

inline Matrix intersection(const Matrix& a, const Matrix& b) {
  auto k = Submodule(detail::concatenate(a, b)).kernel();
  return Submodule(a * detail::rows(k, 0, a.cols)).basis();
}

struct AbelianInvariants {
  std::size_t free_rank;
  std::vector<Integer> torsion;
  bool trivial() const { return !free_rank && torsion.empty(); }
  bool operator==(const AbelianInvariants&) const = default;
};

// A presentation Z^m / im(A), retaining generator coordinates. An empty
// relation matrix with m rows presents the free abelian group of rank m.
class AbelianGroup {
  Matrix relations_;
  Submodule sub_;

public:
  explicit AbelianGroup(Matrix a) : relations_(std::move(a)), sub_(relations_) {}
  const Matrix& relations() const { return relations_; }
  std::size_t generators() const { return relations_.rows; }
  Matrix canonical(const Matrix& x) const { return sub_.reduce(x).remainder; }
  bool zero(const Matrix& x) const { return sub_.contains(x); }
  std::optional<Integer> order() const { return sub_.index(); }
  AbelianInvariants invariants() const {
    auto s = smith(sub_.basis());
    return {generators() - s.rank(), torsion(s)};
  }
  std::optional<Integer> element_order(const Matrix& x) const {
    detail::check(x);
    if (x.rows != generators() || x.cols != 1) throw std::invalid_argument("one group element required");
    if (generators() && generators() > x.a.max_size() / generators()) throw std::length_error("Smith transform too large");
    auto s = smith(sub_.basis(), {.U = true});
    const auto z = s.U * x;
    Integer result = 1;
    for (std::size_t i = 0; i < generators(); ++i) {
      if (z(i, 0).is_zero()) continue;
      if (i >= s.rank()) return {};
      const auto q = s.diagonal[i] / arithmetic::gcd(s.diagonal[i], z(i, 0));
      result = result / arithmetic::gcd(result, q) * q;
    }
    return result;
  }
};

struct Lift {
  Matrix elements, relations; // target = F * elements + target_relations * relations
};

struct Kernel {
  AbelianGroup group;
  Matrix inclusion;
};

// F descends exactly when each column of F A lies in im(B).
class Homomorphism {
  AbelianGroup source_, target_;
  Matrix f_, witness_;
  Matrix inverse_zero() const {
    auto k = Submodule(detail::concatenate(f_, target_.relations())).kernel();
    return Submodule(detail::rows(k, 0, source_.generators())).basis();
  }

public:
  Homomorphism(AbelianGroup source, AbelianGroup target, Matrix f)
      : source_(std::move(source)), target_(std::move(target)), f_(std::move(f)) {
    detail::check(f_);
    if (f_.rows != target_.generators() || f_.cols != source_.generators())
      throw std::invalid_argument("wrong homomorphism shape");
    auto check = Submodule(target_.relations()).reduce(f_ * source_.relations());
    if (!check.exact()) throw std::invalid_argument("map fails to preserve relations");
    witness_ = std::move(check.coefficients);
  }
  const Matrix& relation_witness() const { return witness_; }
  Matrix apply(const Matrix& x) const { return target_.canonical(f_ * source_.canonical(x)); }
  std::optional<Lift> lift(const Matrix& y) const {
    auto v = Submodule(detail::concatenate(f_, target_.relations())).reduce(y);
    if (!v.exact()) return {};
    return Lift{detail::rows(v.coefficients, 0, f_.cols), detail::rows(v.coefficients, f_.cols, target_.relations().cols)};
  }
  Kernel kernel() const {
    auto l = inverse_zero();
    auto a = Submodule(l).reduce(source_.relations());
    if (!a.exact()) throw std::logic_error("lost source relations");
    return {AbelianGroup(std::move(a.coefficients)), std::move(l)};
  }
  // The image generators are indexed by the original source generators.
  AbelianGroup image() const { return AbelianGroup(inverse_zero()); }
  AbelianGroup cokernel() const { return AbelianGroup(detail::concatenate(f_, target_.relations())); }
};
} // namespace morphe::algebra::modules
