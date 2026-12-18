// Two exact circular coordinates reduced in their weighted Dirichlet metric.
// The change of coordinates is unimodular. A sublattice need not be saturated.
#pragma once
#include <morphe/topology/circle_coordinates.hpp>
#include <array>

namespace morphe::topology::circular {
struct TorusPair {
  std::array<Circle, 2> axes;
  algebra::Matrix change; // reduced cocycles = change * input cocycles
  Rational overlap;       // weighted inner product of harmonic increments
  Integer index;          // index of this pair in its primitive closure
};

namespace detail {
inline Rational inner(const Values& a, const Values& b, Weights weights) {
  Rational r = 0;
  for (Index i = 0; i < a.size(); ++i)
    r += Rational(weight(weights, i)) * a[i] * b[i];
  return r;
}

// The integer cycle space of the graph is free on its fundamental cycles.
// Integral cocycles modulo coboundaries embed as a saturated sublattice
// (the kernel of the triangular relations). Use the second determinantal divisor.
inline Integer pair_index(const SimplicialComplex& k, const Cochain& a, const Cochain& b) {
  Gauge gauge(k);
  auto x = gauge.periods(k, a), y = gauge.periods(k, b);
  Integer d = 0;
  for (Index i = 0; i < x.size(); ++i)
    if (!x[i].is_zero() || !y[i].is_zero())
      for (Index j = 0; j < i; ++j) {
        d = arithmetic::gcd(d, x[i] * y[j] - x[j] * y[i]);
        if (d.is_one()) return d;
      }
  return d;
}
} // namespace detail

// Gauss reduction. Every shear strictly shortens the second vector.
// Squared norms belong to a discrete rational lattice for this input.
inline TorusPair reduce_pair(const SimplicialComplex& k, const Cochain& a, const Cochain& b, Weights weights = {},
                             Index max_entries = 1000000) {
  TorusPair out{
      {smooth(k, a, weights, max_entries), smooth(k, b, weights, max_entries)}, algebra::Matrix::identity(2), 0, 0};
  out.index = detail::pair_index(k, a, b);
  if (out.index.is_zero()) throw std::domain_error("circular: dependent integral classes");
  auto& u = out.change;
  auto& [first, second] = out.axes;
  auto cross = detail::inner(first.increments, second.increments, weights);
  while (true) {
    if (second.energy < first.energy) {
      std::swap(first, second);
      for (Index i = 0; i < 2; ++i)
        std::swap(u(0, i), u(1, i));
    }
    if (arithmetic::abs(cross) * 2 <= first.energy) break;
    auto t = cross / first.energy + Rational(1, 2);
    auto q = arithmetic::floor_div(t.numerator(), t.denominator());
    for (Index i = 0; i < 2; ++i)
      u(1, i) -= q * u(0, i);
    for (Index i = 0; i < k.vertices; ++i) {
      second.potential[i] -= Rational(q) * first.potential[i];
      second.phase[i] = detail::wrap(second.potential[i]);
    }
    for (Index e = 0; e < k.count(1); ++e) {
      second.cocycle[e] -= q * first.cocycle[e];
      second.increments[e] -= Rational(q) * first.increments[e];
    }
    second.energy += Rational(q) * (Rational(q) * first.energy - 2 * cross);
    cross -= Rational(q) * first.energy;
  }
  out.overlap = cross;
  detail::Gauge gauge(k);
  for (auto& axis : out.axes)
    axis.multiplicity = content(gauge.periods(k, axis.cocycle));
  return out;
}

inline bool verify_pair(const SimplicialComplex& k, const Cochain& a, const Cochain& b, const TorusPair& pair,
                        Weights weights = {}) {
  const auto& u = pair.change;
  if (u.rows != 2 || u.cols != 2 || u.a.size() != 4 || a.size() != k.count(1) || b.size() != a.size()) return false;
  auto d = u(0, 0) * u(1, 1) - u(1, 0) * u(0, 1);
  if (d != 1 && d != -1) return false;
  for (Index i = 0; i < 2; ++i) {
    const auto& axis = pair.axes[i];
    if (!verify_circle(k, axis, weights)) return false;
    for (Index e = 0; e < a.size(); ++e)
      if (axis.cocycle[e] != u(i, 0) * a[e] + u(i, 1) * b[e]) return false;
  }
  const auto& [x, y] = pair.axes;
  return pair.index.sign() > 0 && pair.index == detail::pair_index(k, a, b) &&
         pair.overlap == detail::inner(x.increments, y.increments, weights) && x.energy <= y.energy &&
         arithmetic::abs(pair.overlap) * 2 <= x.energy;
}
} // namespace morphe::topology::circular
