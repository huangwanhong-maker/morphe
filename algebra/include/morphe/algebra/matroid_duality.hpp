// Convert ordinary Chow classes to balanced Minkowski weights on the
// fine Bergman fan and recover classes by complementary pairing.
#pragma once
#include "matroid_chow.hpp"

namespace morphe::algebra::tropical {

namespace detail {
inline Cycle cap_word(const Matroid& m, Cycle c, const Monomial& w, CycleLimits limits) {
  for (auto f : w) {
    Heights h;
    if (f == m.all()) {
      h = alpha(m);
      for (auto& [key, q] : h)
        q = -q;
    } else
      h[f] = 1;
    c = intersect(m, c, h, limits);
  }
  return c;
}
} // namespace detail

inline Cycle cycle_of(const Chow& r, const Element& x, CycleLimits limits = {}) {
  r.check(x);
  detail::require(x.grade <= r.dimension(), "Chow: cycle has negative dimension");
  Cycle out{r.dimension() - x.grade, {}};
  if (x.zero()) return out;
  const auto& m = r.matroid();
  auto top = fundamental(m, limits);
  for (Index i = 0; i < x.coefficients.size(); ++i)
    if (!x.coefficients[i].is_zero()) {
      auto c = detail::cap_word(m, top, r.basis(x.grade)[i], limits);
      for (auto& [flag, value] : c.cones) {
        auto& w = out.cones[flag];
        w += value * x.coefficients[i];
        if (w.is_zero()) out.cones.erase(flag);
        if (out.cones.size() > limits.cones) throw std::length_error("bergman: cone budget exceeded");
      }
    }
  return out;
}

// Evaluate a weight on every complementary standard monomial. Solve
// the perfect pairing in that basis. The full round trip checks every
// cone weight, including any omitted zero cones.
inline Element class_of(const Chow& r, const Cycle& cycle, CycleLimits limits = {}) {
  const auto& m = r.matroid();
  detail::require(balanced(m, cycle, limits), "Chow: unbalanced Minkowski weight");
  Index q = r.dimension() - cycle.dimension;
  auto n = r.dimension(q);
  if (!n || n > r.dense_budget() / 2 / n) throw std::length_error("Chow: inverse budget exceeded");
  Matrix dual(r.dimension(cycle.dimension), 1);
  for (Index i = 0; i < dual.rows; ++i) {
    auto c = detail::cap_word(m, cycle, r.basis(cycle.dimension)[i], limits);
    if (!c.cones.empty()) dual(i, 0) = c.cones.begin()->second;
  }
  auto x = r.pairing(q).transpose().inverse() * dual;
  Element result{q, std::move(x.a)};
  if (cycle_of(r, result, limits) != cycle) throw std::logic_error("Chow: cycle round trip failed");
  return result;
}

} // namespace morphe::algebra::tropical
