// Balanced cycles on the fine Bergman fan. Weights can be rational
// and signed. A divisor records heights on primitive rays -1_F.
#pragma once
#include "bergman.hpp"

namespace morphe::algebra::tropical {

using Heights = std::map<Mask, Q>;
struct Cycle {
  Index dimension;
  std::map<Flag, Q> cones;
  bool operator==(const Cycle&) const = default;
};
struct CycleLimits {
  Index cones = 100000;
  Index incidences = 500000;
};

// Enumerate saturated flags of flats. A cover of F is the closure of
// F and any one element of the new layer.
inline Cycle fundamental(const Matroid& m, CycleLimits limits = {}) {
  Cycle result{m.dimension(), {}};
  Flag path;
  auto visit = [&](auto&& self, Mask f) -> void {
    if (path.size() == result.dimension) {
      if (result.cones.size() >= limits.cones) throw std::length_error("bergman: cone budget exceeded");
      result.cones.emplace(path, 1);
      return;
    }
    for (auto t = m.all() ^ f; t;) {
      auto next = m.closure(f | detail::low(t));
      // Distinct covers partition the labels remaining above F.
      t &= ~next;
      path.push_back(next);
      self(self, next);
      path.pop_back();
    }
  };
  visit(visit, 0);
  return result;
}

inline void validate(const Matroid& m, const Heights& h) {
  for (auto& [f, x] : h)
    detail::require(f && f < m.all() && m.flat(f), "bergman: expected a nonempty proper flat");
}
inline Q height(const Heights& h, Mask f) {
  auto it = h.find(f);
  return it == h.end() ? Q(0) : it->second;
}

inline Heights alpha(const Matroid& m, Index label = 0) {
  if (label >= m.labels()) throw std::out_of_range("bergman: label");
  Heights result;
  for (auto f : m.flats())
    if (f != m.all() && (f & detail::bit(label))) result[f] = 1;
  return result;
}
inline Heights beta(const Matroid& m, Index label = 0) {
  if (label >= m.labels()) throw std::out_of_range("bergman: label");
  Heights result;
  for (auto f : m.flats())
    if (f && !(f & detail::bit(label))) result[f] = 1;
  return result;
}

// Restrict the support function of the permutahedron of v, after
// subtracting its barycenter, to the rays. Entries may be unordered.
inline Heights permutahedral(const Matroid& m, Vector v) {
  detail::weights(m, v);
  std::sort(v.begin(), v.end());
  Vector sums(m.labels() + 1);
  for (Index i = 0; i < m.labels(); ++i)
    sums[i + 1] = sums[i] + v[i];
  auto mean = sums.back() / detail::number(m.labels());
  Heights h;
  for (auto f : m.flats())
    if (f && f != m.all()) {
      auto k = detail::count(f);
      h[f] = mean * detail::number(k) - sums[k];
    }
  return h;
}
inline Heights ample(const Matroid& m) {
  Heights h;
  for (auto f : m.flats())
    if (f && f != m.all()) {
      auto n = detail::count(f);
      h[f] = detail::number(n) * detail::number(m.labels() - n);
    }
  return h;
}

struct Submodularity {
  bool convex, strict;
  std::optional<Q> minimum;
  Mask base = 0, first = 0, second = 0; // elementary square attaining the minimum
  Heights restriction;
};
// The caller supplies a value on every subset, with both endpoints
// zero. Positive slack on each elementary square proves strict
// submodularity on incomparable subsets by telescoping.
inline Submodularity submodular(const Matroid& m, const Vector& values) {
  detail::require(values.size() == m.all() + 1 && values.front().is_zero() && values.back().is_zero(),
                  "bergman: expected a normalized set function");
  Submodularity r{true, true, {}, 0, 0, 0, {}};
  for (auto f : m.flats())
    if (f && f < m.all()) r.restriction[f] = values[f];
  for (Mask s = 0; s <= m.all(); ++s)
    for (auto a = m.all() ^ s; a; a &= a - 1)
      for (auto b = a & (a - 1); b; b &= b - 1) {
        auto x = detail::low(a), y = detail::low(b);
        auto slack = values[s | x] + values[s | y] - values[s] - values[s | x | y];
        if (!r.minimum || slack < *r.minimum) {
          r.minimum = slack;
          r.base = s;
          r.first = x;
          r.second = y;
        }
      }
  if (r.minimum) {
    r.convex = r.minimum->sign() >= 0;
    r.strict = r.minimum->sign() > 0;
  }
  return r;
}

struct Wall {
  Flag face;
  Heights neighbors;   // additional ray -> incident weight
  Vector coefficients; // relation in the wall span and one constant term
  Mask conflict = 0;   // two bits in one layer if balancing fails
};

namespace detail {
inline void check_cycle(const Matroid& m, const Cycle& c, CycleLimits limits) {
  require(c.dimension <= m.dimension(), "bergman: cycle exceeds ambient dimension");
  if (c.cones.size() > limits.cones || (c.dimension && c.cones.size() > limits.incidences / c.dimension))
    throw std::length_error("bergman: cycle budget exceeded");
  for (auto& [f, x] : c.cones)
    require(f.size() == c.dimension && proper_chain(m, f) && !x.is_zero(), "bergman: expected pure nonzero cone weights");
}

inline Wall wall(const Matroid& m, const Flag& face, Heights neighbors) {
  Vector total(m.labels());
  for (auto& [ray, w] : neighbors)
    for (auto t = ray; t; t &= t - 1)
      total[label(t)] += w;
  // All involved rays have the same minus sign. Express the sum
  // of positive indicators as sum c_i 1_Fi + c_last 1_E.
  Vector v;
  Mask seen = 0;
  for (Index j = 0; j <= face.size(); ++j) {
    auto next = j < face.size() ? face[j] : m.all();
    auto layer = next ^ seen;
    auto h = total[label(layer)];
    for (auto t = layer; t; t &= t - 1)
      if (total[label(t)] != h) return {face, std::move(neighbors), {}, low(layer) | low(t)};
    v.push_back(h);
    seen = next;
  }
  for (Index i = 0; i < face.size(); ++i)
    v[i] -= v[i + 1];
  return {face, std::move(neighbors), std::move(v), 0};
}
} // namespace detail

inline std::vector<Wall> walls(const Matroid& m, const Cycle& c, CycleLimits limits = {}) {
  detail::check_cycle(m, c, limits);
  std::map<Flag, Heights> table;
  for (auto& [chain, w] : c.cones)
    for (Index i = 0; i < c.dimension; ++i) {
      auto face = chain;
      face.erase(face.begin() + i);
      table[face][chain[i]] = w;
    }
  std::vector<Wall> result;
  for (auto& [f, h] : table)
    result.push_back(detail::wall(m, f, std::move(h)));
  return result;
}

inline bool balanced(const Matroid& m, const Cycle& c, CycleLimits limits = {}) {
  for (auto& w : walls(m, c, limits))
    if (w.conflict) return false;
  return true;
}

// Cartier divisor of a conewise linear function. The second term
// removes the extension of the common linear part along the wall.
inline Cycle intersect(const Matroid& m, const Cycle& cycle, const Heights& h, CycleLimits limits = {}) {
  validate(m, h);
  detail::require(cycle.dimension > 0, "bergman: divisor on a zero-cycle");
  Cycle result{cycle.dimension - 1, {}};
  for (auto& w : walls(m, cycle, limits)) {
    detail::require(!w.conflict, "bergman: input cycle is unbalanced");
    Q value = 0;
    for (auto& [f, x] : w.neighbors)
      value += x * height(h, f);
    for (Index j = 0; j < w.face.size(); ++j)
      value -= w.coefficients[j] * height(h, w.face[j]);
    if (!value.is_zero()) {
      if (result.cones.size() >= limits.cones) throw std::length_error("bergman: cone budget exceeded");
      result.cones.emplace(w.face, value);
    }
  }
  return result;
}

inline Q integral(const Matroid& m, std::span<const Heights> divisors, CycleLimits limits = {}) {
  detail::require(divisors.size() == m.dimension(), "bergman: expected a top intersection");
  auto c = fundamental(m, limits);
  for (auto& h : divisors)
    c = intersect(m, c, h, limits);
  return c.cones.empty() ? Q(0) : c.cones.begin()->second;
}

} // namespace morphe::algebra::tropical
