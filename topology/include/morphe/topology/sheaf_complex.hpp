// Rational Hilbert cochain complexes and maps for cellular sheaves.
// See topology/persistent_sheaf.md for conventions, proofs and bounds.
#pragma once

#include <morphe/topology/sheaf.hpp>
#include <morphe/algebra/finite_schemes.hpp>
#include <algorithm>
#include <optional>

namespace morphe::topology::sheaf_persistence {
using Index = std::size_t;
using Indices = std::vector<Index>;
using Q = arithmetic::Rational;
using Matrix = RatMatrix;
using Matrices = std::vector<Matrix>;

namespace detail {
inline void require(bool ok, const char* message) {
  if (!ok) throw std::invalid_argument(message);
}
inline void size(Index n) {
  // Space also for a twice-wide augmented inverse.
  if (n && n > std::vector<Q>().max_size() / n / 2) throw std::length_error("sheaf persistence: dimension overflow");
}
inline void shape(const Matrix& a, Index m, Index n) {
  size(m);
  size(n);
  require(a.rows == m && a.cols == n && a.a.size() == m * n, "sheaf persistence: matrix shape or storage");
}
inline void metric(const Matrix& m, Index n) {
  shape(m, n, n);
  require(algebra::ideals::inertia(m).positive == n, "sheaf persistence: need a positive definite metric");
}
inline Matrix identity(Index n) { return Matrix::identity(n); }
inline Matrix columns(const Matrix& a, const Indices& pivots) {
  Matrix out(a.rows, pivots.size());
  for (Index j = 0; j < pivots.size(); ++j)
    for (Index i = 0; i < a.rows; ++i)
      out(i, j) = a(i, pivots[j]);
  return out;
}
inline Matrix kernel(const Matrix& a) {
  auto null = sheaf_detail::rational_nullspace(a);
  Matrix out(a.cols, null.size());
  for (Index j = 0; j < null.size(); ++j)
    for (Index i = 0; i < a.cols; ++i)
      out(i, j) = null[j][i];
  return out;
}
inline Matrix image(const Matrix& a) {
  auto copy = a;
  auto pivots = copy.echelon();
  if (pivots.size() == a.rows) return identity(a.rows);
  return columns(a, pivots);
}
// Left inverse on the span, zero on its metric orthogonal complement.
inline Matrix dual(const Matrix& basis, const Matrix& metric) {
  auto mt = basis.transpose() * metric;
  return (mt * basis).inverse() * mt;
}
inline Matrix projector(const Matrix& basis, const Matrix& metric) { return basis * dual(basis, metric); }
// A right inverse of A on its image, extended by zero on the
// orthogonal complement. Free coordinates in the domain are zero.
inline Matrix section(const Matrix& a, const Matrix& metric) {
  auto copy = a;
  auto pivots = copy.echelon();
  auto left = dual(columns(a, pivots), metric);
  Matrix out(a.cols, a.rows);
  for (Index j = 0; j < pivots.size(); ++j)
    for (Index i = 0; i < a.rows; ++i)
      out(pivots[j], i) = left(j, i);
  return out;
}
inline Matrix gram(const Matrix& map, const Matrix& metric) { return map.transpose() * metric * map; }
} // namespace detail

// Degree zero first. A missing incoming or outgoing space has dimension
// zero. Use an explicit 0-by-0 metric for an empty internal degree.
struct Complex {
  Matrices metric;
  Matrices differential;
  Index dimension(Index q) const { return metric.at(q).rows; }
  Matrix incoming(Index q) const { return q ? differential.at(q - 1) : Matrix(dimension(q), 0); }
  Matrix outgoing(Index q) const { return q < differential.size() ? differential.at(q) : Matrix(0, dimension(q)); }
};
using Map = Matrices; // source to target, one matrix in each degree

inline void validate(const Complex& a) {
  using namespace detail;
  require(!a.metric.empty() && a.metric.size() - 1 == a.differential.size(), "sheaf persistence: missing cochain groups");
  for (Index q = 0; q < a.metric.size(); ++q) {
    metric(a.metric[q], a.dimension(q));
    if (q == 0) continue;
    shape(a.differential[q - 1], a.dimension(q), a.dimension(q - 1));
    if (q >= 2)
      require((a.differential[q - 1] * a.differential[q - 2]).is_zero(),
              "sheaf persistence: differential does not square to zero");
  }
}
inline void validate(const Complex& source, const Complex& target, const Map& f) {
  validate(source);
  validate(target);
  detail::require(source.metric.size() == f.size() && target.metric.size() == f.size(),
                  "sheaf persistence: degree range mismatch");
  for (Index q = 0; q < f.size(); ++q) {
    detail::shape(f[q], target.dimension(q), source.dimension(q));
    if (q)
      detail::require(f[q] * source.differential[q - 1] == target.differential[q - 1] * f[q - 1],
                      "sheaf persistence: not a cochain map");
  }
}

namespace detail {
inline Index extend(Index total, Index dim) {
  require(dim <= std::vector<Q>().max_size() - total, "sheaf persistence: stalk sum overflow");
  size(total + dim);
  return total + dim;
}
} // namespace detail

// Explicitly validate matrix storage before invoking the existing
// coboundary builders, which accept public aggregate matrices.
inline Complex complex(const CellularSheaf& f, Matrices metric = {}) {
  Index v = 0, e = 0, t = 0;
  for (auto n : f.vertex_dims)
    v = detail::extend(v, n);
  for (auto& a : f.edges) {
    detail::require(a.head < f.vertex_dims.size() && a.tail < f.vertex_dims.size(), "sheaf persistence: unknown vertex");
    detail::shape(a.res_head, a.stalk_dim, f.vertex_dims[a.head]);
    detail::shape(a.res_tail, a.stalk_dim, f.vertex_dims[a.tail]);
    e = detail::extend(e, a.stalk_dim);
  }
  for (auto& a : f.faces) {
    for (auto& [id, b] : a.edge_maps) {
      detail::require(id < f.edges.size(), "sheaf persistence: unknown edge");
      detail::shape(b, a.stalk_dim, f.edges[id].stalk_dim);
    }
    t = detail::extend(t, a.stalk_dim);
  }
  if (metric.empty()) metric = {Matrix::identity(v), Matrix::identity(e), Matrix::identity(t)};
  Complex out{std::move(metric), {f.coboundary0(), f.coboundary1()}};
  validate(out);
  return out;
}

struct Cohomology {
  Matrix harmonic;    // columns, in original coordinates
  Matrix coordinates; // left inverse, zero on boundaries and coexact vectors
  Index dimension() const { return harmonic.cols; }
};

namespace detail {
inline Cohomology classes(const Complex& c, Index q) {
  const auto& g = c.metric.at(q);
  auto cycles = kernel(c.outgoing(q));
  auto exact = image(c.incoming(q));
  auto basis = image(cycles - projector(exact, g) * cycles);
  return {basis, dual(basis, g)};
}
} // namespace detail

inline Cohomology cohomology(const Complex& c, Index q) {
  validate(c);
  return detail::classes(c, q);
}

struct Induced {
  Cohomology source, target;
  Matrix matrix;    // map in the two harmonic bases
  Matrix primitive; // f H_source = H_target matrix + d_target primitive
};

inline Induced induced(const Complex& source, const Complex& target, const Map& f, Index q) {
  validate(source, target, f);
  auto a = detail::classes(source, q), b = detail::classes(target, q);
  auto mapped = f.at(q) * a.harmonic;
  auto m = b.coordinates * mapped;
  auto discrepancy = mapped - b.harmonic * m;
  auto d = target.incoming(q);
  auto p = detail::section(d, target.metric.at(q)) * discrepancy;
  if (d * p != discrepancy) throw std::logic_error("sheaf persistence: invalid coboundary witness");
  return {std::move(a), std::move(b), std::move(m), std::move(p)};
}

struct ClassLift {
  Matrix cocycle, primitive;
  Matrix separator; // zero on success, otherwise pairs positively with the request
  bool possible() const { return separator.is_zero(); }
};

// A preimage modulo a target coboundary, or a dual obstruction.
// The two primal fields lift the orthogonal projection on failure.
inline ClassLift lift_class(const Complex& source, const Complex& target, const Map& f, Index q, const Matrix& y) {
  validate(source, target, f);
  detail::shape(y, target.dimension(q), 1);
  detail::require((target.outgoing(q) * y).is_zero(), "sheaf persistence: requested class is not closed");
  auto a = detail::classes(source, q);
  const auto& g = target.metric[q];
  auto d = target.incoming(q);
  auto solve = detail::section(d, g);
  auto remove = Matrix::identity(g.rows) - d * solve;
  auto h = remove * f[q] * a.harmonic;
  auto x = a.harmonic * detail::section(h, g) * remove * y;
  auto diff = y - f[q] * x;
  auto p = solve * diff;
  auto w = g * (diff - d * p);
  return {std::move(x), std::move(p), std::move(w)};
}
} // namespace morphe::topology::sheaf_persistence
