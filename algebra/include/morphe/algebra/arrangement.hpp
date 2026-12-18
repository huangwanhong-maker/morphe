// Central arrangements of labelled rational hyperplanes. The same exact
// rank data govern the real face fan and the complex complement.
// See arrangements.md for sources, algorithms and bounds.
#pragma once

#include "field_matrix.hpp"
#include <morphe/arithmetic/rational.hpp>

#include <algorithm>
#include <bit>
#include <compare>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace morphe::algebra::arrangements {

using Q = arithmetic::Rational;
using Z = arithmetic::Integer;
using Matrix = FieldMatrix<Q>;
using Vector = std::vector<Q>;
using Mask = std::uint64_t;

namespace detail {
inline Mask bit(std::size_t i) { return Mask(1) << i; }
inline Mask low(Mask m) { return m & (~m + 1); }
inline std::size_t count(Mask m) { return std::popcount(m); }
inline bool subset(Mask a, Mask b) { return (a & ~b) == 0; }

inline void size(std::size_t n, std::size_t m) {
  if (n && m > Vector().max_size() / n) throw std::length_error("arrangement: matrix too large");
}
inline void validate(const Matrix& a) {
  size(a.rows, a.cols);
  if (a.a.size() != a.rows * a.cols) throw std::invalid_argument("arrangement: malformed matrix");
}

// Row reduction of [A | I] stores the combinations of rows explicitly.
// Rows pivoting in the identity block form a basis of ker(A^T).
inline Matrix relations(const Matrix& a) {
  if (a.rows > Vector().max_size() - a.cols) throw std::length_error("arrangement: augmented matrix too wide");
  size(a.rows, a.rows + a.cols);
  Matrix augmented(a.rows, a.rows + a.cols);
  for (std::size_t i = 0; i < a.rows; i++) {
    augmented(i, a.cols + i) = 1;
    for (std::size_t j = 0; j < a.cols; j++)
      augmented(i, j) = a(i, j);
  }
  const auto pivots = augmented.echelon();
  const std::size_t rank = std::lower_bound(pivots.begin(), pivots.end(), a.cols) - pivots.begin();
  Matrix out(a.rows, a.rows - rank);
  for (std::size_t i = 0; i < a.rows; i++)
    for (std::size_t j = rank; j < a.rows; j++)
      out(i, j - rank) = augmented(j, a.cols + i);
  return out;
}
inline void dense(std::size_t rows, std::size_t cols, std::size_t budget) {
  size(rows, cols);
  if (rows && cols > budget / rows) throw std::length_error("arrangement: dense entry budget exceeded");
}
} // namespace detail

struct Signs {
  Mask positive = 0, negative = 0;
  auto operator<=>(const Signs&) const = default;
  Mask support() const { return positive | negative; }
  Signs opposite() const { return {negative, positive}; }
  // Face order: x <= y if x can be obtained by replacing signs of y by zero.
  bool below(Signs y) const { return detail::subset(positive, y.positive) && detail::subset(negative, y.negative); }
  bool compatible(Signs y) const { return !((positive & y.negative) | (negative & y.positive)); }
  // Face semigroup law, geometrically the signs of x + epsilon y.
  Signs compose(Signs y) const { return {positive | (y.positive & ~support()), negative | (y.negative & ~support())}; }
};

struct Circuit {
  Signs signs;
  Vector coefficients; // exact relation among rows, first supported coefficient one
};

struct Flat {
  Mask labels;
  std::size_t rank;
  Z mobius;
};

class Arrangement {
  Matrix normals_;
  std::vector<unsigned char> rank_;
  std::vector<Mask> closure_, broken_;
  std::vector<Flat> flats_;
  std::vector<Circuit> circuits_;
  std::vector<std::vector<Mask>> nbc_;

  Matrix selected(Mask m) const {
    Matrix out(detail::count(m), ambient());
    std::size_t row = 0;
    for (; m; m &= m - 1, ++row)
      for (std::size_t j = 0; j < ambient(); j++)
        out(row, j) = normals_(std::countr_zero(m), j);
    return out;
  }

  void circuit(Mask m, const Matrix& a) {
    const auto r = detail::relations(a);
    if (r.cols != 1 || r(0, 0).is_zero()) throw std::logic_error("arrangement: invalid minimal dependence");
    Circuit c{{}, Vector(labels())};
    std::size_t k = 0;
    for (auto t = m; t; t &= t - 1, ++k) {
      const auto i = std::countr_zero(t);
      const auto coefficient = r(k, 0) / r(0, 0);
      c.coefficients[i] = coefficient;
      (coefficient.sign() > 0 ? c.signs.positive : c.signs.negative) |= detail::low(t);
    }
    circuits_.push_back(std::move(c));
    broken_[m & (m - 1)] = m;
  }

public:
  // Zero normals do not define hyperplanes. Repetitions and negative
  // rescalings are allowed, with separate labels and signed dependencies.
  explicit Arrangement(Matrix normals, std::size_t subset_budget = 65536) : normals_(std::move(normals)) {
    detail::validate(normals_);
    if (ambient() > Vector().max_size() - 1 || labels() >= std::numeric_limits<std::size_t>::digits ||
        labels() >= std::numeric_limits<Mask>::digits)
      throw std::length_error("arrangement: unrepresentable dimensions");
    const auto total = std::size_t(1) << labels();
    if (total > subset_budget) throw std::length_error("arrangement: subset budget exceeded");
    rank_.resize(total);
    closure_.resize(total);
    broken_.resize(total);
    for (Mask m = 1; m < total; ++m) {
      std::size_t max_rank = 0;
      bool possible_circuit = true;
      const auto k = detail::count(m);
      for (Mask t = m; t; t &= t - 1) {
        const auto r = rank(m ^ detail::low(t));
        if (r < k - 1) possible_circuit = false;
        max_rank = std::max(max_rank, r);
      }
      // A dependent set has the same rank as some one-element deletion.
      // Only sets with all deletions independent need an exact rank test.
      if (!possible_circuit)
        rank_[m] = static_cast<unsigned char>(max_rank);
      else {
        auto rows = selected(m);
        rank_[m] = static_cast<unsigned char>(rows.rank());
        if (!rank_[m]) throw std::invalid_argument("arrangement: zero normal");
        if (rank_[m] != k) circuit(m, rows);
      }
    }
    nbc_.resize(rank() + 1);
    std::map<Mask, Z> mu;
    for (Mask m = 0; m < total; m++) {
      Mask flat = m;
      for (auto t = all() ^ m; t; t &= t - 1) {
        const auto b = detail::low(t);
        if (rank(m | b) == rank(m)) flat |= b;
      }
      closure_[m] = flat;
      // Whitney's alternating subset sum on each closure class.
      mu[flat] += detail::count(m) % 2 ? -1 : 1;
      for (auto t = m; t && !broken_[m]; t &= t - 1)
        broken_[m] = broken_[m ^ detail::low(t)];
      if (!broken_[m]) nbc_[rank(m)].push_back(m);
    }
    for (auto& [f, value] : mu)
      flats_.push_back({f, rank(f), std::move(value)});
  }

  std::size_t labels() const { return normals_.rows; }
  std::size_t ambient() const { return normals_.cols; }
  Mask all() const { return rank_.size() - 1; }
  const Matrix& normals() const { return normals_; }
  std::size_t rank() const { return rank_.back(); }
  std::size_t rank(Mask m) const {
    check(m);
    return rank_[m];
  }
  void check(Mask m) const {
    if (!detail::subset(m, all())) throw std::out_of_range("arrangement: unknown label");
  }
  Mask closure(Mask m) const {
    check(m);
    return closure_[m];
  }
  const std::vector<Flat>& flats() const { return flats_; }
  const std::vector<Circuit>& circuits() const { return circuits_; }
  // Return a circuit whose broken circuit is contained in m, or zero.
  Mask obstruction(Mask m) const {
    check(m);
    return broken_[m];
  }
  const std::vector<Mask>& basis(std::size_t grade) const {
    static const std::vector<Mask> empty;
    return grade > rank() ? empty : nbc_[grade];
  }

  std::vector<Z> characteristic() const {
    std::vector<Z> c(ambient() + 1);
    for (const auto& f : flats_)
      c[ambient() - f.rank] += f.mobius;
    return c;
  }
  std::vector<std::size_t> betti() const {
    std::vector<std::size_t> dimensions;
    for (const auto& b : nbc_)
      dimensions.push_back(b.size());
    return dimensions;
  }
  Z tutte(Z x, Z y) const {
    Z value = 0;
    for (Mask m = 0; m <= all(); m++)
      value += arithmetic::pow(x - 1, rank() - rank(m)) * arithmetic::pow(y - 1, detail::count(m) - rank(m));
    return value;
  }
  Signs signs(std::span<const Q> point) const {
    if (point.size() != ambient()) throw std::invalid_argument("arrangement: point dimension");
    Signs out;
    for (std::size_t i = 0; i < labels(); i++) {
      Q product = 0;
      for (std::size_t j = 0; j < ambient(); j++)
        product += normals_(i, j) * point[j];
      if (product.sign() > 0) out.positive |= detail::bit(i);
      if (product.sign() < 0) out.negative |= detail::bit(i);
    }
    return out;
  }

  // An infeasible sign assignment has a circuit with nonempty overlap
  // on which the products of signs have only one sign.
  std::optional<std::size_t> conflict(Signs x) const {
    check(x.support());
    if (x.positive & x.negative) throw std::invalid_argument("arrangement: conflicting signs at a label");
    for (std::size_t i = 0; i < circuits_.size(); ++i) {
      const auto y = circuits_[i].signs;
      if (x.compatible(y) != x.compatible(y.opposite())) return i;
    }
    return std::nullopt;
  }
};

struct Face {
  Signs signs;
  std::size_t dimension;
  Vector point; // rational relative-interior witness
};

class Fan {
  std::vector<Mask> walls_;
  std::size_t ray_count_ = 0;
  std::vector<Face> faces_;
  std::vector<Signs> chambers_;
  std::map<Signs, std::size_t> index_;

  // In the essential quotient each rank r-1 flat gives a pair of
  // rays. Set the first nonvanishing form to one; free coordinates to zero.
  static Vector ray(const Arrangement& a, Mask flat) {
    const auto r = a.rank(), d = a.ambient();
    Matrix equations(detail::count(flat) + 1, d);
    std::size_t row = 0;
    const auto& normals = a.normals();
    for (auto m = flat; m; m &= m - 1, ++row)
      for (std::size_t j = 0; j < d; j++)
        equations(row, j) = normals(std::countr_zero(m), j);
    for (std::size_t j = 0; j < d; j++)
      equations(row, j) = normals(std::countr_zero(a.all() ^ flat), j);
    const auto rows = equations.transpose().echelon();
    const auto cols = Matrix(equations).echelon();
    if (rows.size() != r || cols.size() != r || rows.back() != row) throw std::logic_error("arrangement: invalid coatom");
    Matrix square(r, r);
    for (std::size_t i = 0; i < r; i++)
      for (std::size_t j = 0; j < r; j++)
        square(i, j) = equations(rows[i], cols[j]);
    const auto inverse = square.inverse();
    Vector x(d);
    for (std::size_t i = 0; i < r; i++)
      x[cols[i]] = inverse(i, r - 1);
    return x;
  }

public:
  // Conformal sums generate all covectors. Every common open face of
  // the halfspaces contains the sum of its compatible extreme rays.
  explicit Fan(const Arrangement& a, std::size_t face_budget = 100000) {
    auto add = [&](Signs s, Vector x) {
      if (index_.contains(s)) return;
      if (faces_.size() >= face_budget) throw std::length_error("arrangement: face budget exceeded");
      index_.emplace(s, faces_.size());
      faces_.push_back({s, a.ambient() - a.rank(a.all() ^ s.support()), std::move(x)});
      if (s.support() == a.all()) chambers_.push_back(s);
    };
    add({}, Vector(a.ambient()));
    for (const auto& flat : a.flats()) {
      if (flat.rank == 1) walls_.push_back(flat.labels);
      if (flat.rank + 1 == a.rank()) {
        auto v = ray(a, flat.labels);
        const auto s = a.signs(v);
        add(s, v);
        for (auto& t : v)
          t = -t;
        add(s.opposite(), std::move(v));
      }
    }
    ray_count_ = faces_.size() - 1;
    for (std::size_t i = 1; i < faces_.size(); i++)
      for (std::size_t j = 1; j <= ray_count_; j++) {
        const auto s = faces_[i].signs, t = faces_[j].signs;
        if (!s.compatible(t) || index_.contains(s.compose(t))) continue;
        auto v = faces_[i].point;
        for (std::size_t k = 0; k < v.size(); k++)
          v[k] += faces_[j].point[k];
        add(s.compose(t), std::move(v));
      }
    std::sort(chambers_.begin(), chambers_.end());
  }

  const std::vector<Face>& faces() const { return faces_; }
  const std::vector<Signs>& chambers() const { return chambers_; }
  bool contains(Signs x) const { return index_.contains(x); }
  const Face& face(Signs x) const { return faces_[index_.at(x)]; }

  // Relative interior of the intersection of two face closures. Merely
  // retaining all agreeing signs need not produce a realizable face.
  const Face& meet(Signs x, Signs y) const {
    if (!contains(x) || !contains(y)) throw std::invalid_argument("arrangement: meet requires two faces");
    Signs common;
    for (std::size_t i = 1; i <= ray_count_; ++i) {
      const auto ray = faces_[i].signs;
      if (ray.below(x) && ray.below(y)) common = common.compose(ray);
    }
    return face(common);
  }

  // One shortest path including both chambers. Every rank-one flat
  // labels a single geometric wall, regardless of how often it occurs.
  std::vector<Signs> gallery(Signs x, Signs y) const {
    if (!std::binary_search(chambers_.begin(), chambers_.end(), x) ||
        !std::binary_search(chambers_.begin(), chambers_.end(), y))
      throw std::invalid_argument("arrangement: gallery requires two chambers");
    std::vector<Signs> path{x};
    while (x != y) {
      for (const auto wall : walls_)
        if (wall & (x.positive ^ y.positive)) {
          const Signs next{x.positive ^ wall, x.negative ^ wall};
          if (contains(next)) {
            path.push_back(next);
            break;
          }
        }
      if (path.back() == x) throw std::logic_error("arrangement: no adjacent chamber toward target");
      x = path.back();
    }
    return path;
  }
};

// Common fixed subspace of a family of endomorphisms. Columns in the
// returned matrix are expressed in the coordinates of the input action.
inline Matrix fixed_space(std::size_t n, std::span<const Matrix> generators, std::size_t entry_budget = 1048576) {
  if (n && generators.size() > entry_budget / n) throw std::length_error("arrangement: too many operators");
  const auto cols = n * generators.size();
  if (n > entry_budget - cols) throw std::length_error("arrangement: fixed space budget");
  detail::dense(n, cols + n, entry_budget);
  Matrix a(n, cols);
  for (std::size_t k = 0; k < generators.size(); k++) {
    const auto& g = generators[k];
    detail::validate(g);
    if (g.rows != n || g.cols != n) throw std::invalid_argument("arrangement: endomorphisms required");
    for (std::size_t i = 0; i < n; i++)
      for (std::size_t j = 0; j < n; j++)
        a(i, k * n + j) = g(j, i) - Q(i == j ? 1 : 0);
  }
  return detail::relations(a);
}

} // namespace morphe::algebra::arrangements
