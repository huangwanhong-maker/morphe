// Exact weighted harmonic representatives and extension to simplex weights.
// The edge increment retains a winding that phases modulo one alone can lose.
#pragma once
#include <morphe/topology/integral_one.hpp>
#include <span>

namespace morphe::topology::circular {
using arithmetic::Rational;
using Values = std::vector<Rational>;
using Weights = std::span<const Integer>;

struct Circle {
  Cochain cocycle;
  Values potential, phase; // phase = potential modulo one, in [0,1)
  Values increments;       // cocycle + delta(potential)
  Integer multiplicity;    // gcd of periods, zero for an exact class
  Rational energy;
};

namespace detail {
inline void check_weights(Index n, Weights weights) {
  if (!weights.empty() && weights.size() != n) throw std::invalid_argument("circular: need one weight per edge");
  for (const auto& w : weights)
    if (w.sign() <= 0) throw std::invalid_argument("circular: weights must be positive");
}
inline Integer weight(Weights weights, Index i) { return weights.empty() ? Integer(1) : weights[i]; }
inline Rational wrap(const Rational& q) { return {arithmetic::mod(q.numerator(), q.denominator()), q.denominator()}; }

// Bareiss elimination on the augmented grounded Laplacian. Positive
// definiteness guarantees that every leading principal minor is positive.
inline Values solve(algebra::Matrix a) {
  auto n = a.rows;
  Integer previous = 1;
  for (Index k = 0; k < n; ++k) {
    Integer pivot = a(k, k);
    if (pivot.sign() <= 0) throw std::logic_error("circular: invalid grounded Laplacian pivot");
    for (Index i = k + 1; i < n; ++i)
      for (Index j = k + 1; j <= n; ++j) {
        auto value = pivot * a(i, j) - a(i, k) * a(k, j);
        a(i, j) = arithmetic::exact_div(value, previous);
      }
    previous = std::move(pivot);
  }
  Values out(n);
  for (Index i = n; i-- > 0;) {
    Rational x = a(i, n);
    for (Index j = i + 1; j < n; ++j)
      if (!a(i, j).is_zero()) x -= Rational(a(i, j)) * out[j];
    out[i] = x / Rational(a(i, i));
  }
  return out;
}
} // namespace detail

// Minimize sum w_e (z_e + u_head - u_tail)^2. The lowest vertex in
// each component fixes the phase origin. Rational conductances can
// be scaled to integer ones by clearing their common denominator.
inline Circle smooth(const SimplicialComplex& k, const Cochain& z, Weights weights = {}, Index max_entries = 1000000) {
  detail::checked(k);
  if (!is_cocycle(k, 1, z)) throw std::invalid_argument("circular: expected an integral cocycle");
  detail::check_weights(k.count(1), weights);
  detail::Gauge gauge(k);
  std::vector<Index> index(k.vertices, detail::missing);
  Index n = 0;
  for (Index v = 0; v < k.vertices; ++v)
    if (gauge.parent[v] != v) index[v] = n++;
  detail::budget(n, n + 1, max_entries);
  algebra::Matrix a(n, n + 1);
  for (Index e = 0; e < z.size(); ++e) {
    const auto& edge = k.simplices[1][e];
    auto i = index[edge[0]], j = index[edge[1]];
    Integer w = detail::weight(weights, e);
    if (i != detail::missing) {
      a(i, i) += w;
      a(i, n) += w * z[e];
    }
    if (j != detail::missing) {
      a(j, j) += w;
      a(j, n) -= w * z[e];
    }
    if (i != detail::missing && j != detail::missing) {
      a(i, j) -= w;
      a(j, i) -= w;
    }
  }
  auto solution = detail::solve(std::move(a));
  Circle r;
  r.cocycle = z;
  r.multiplicity = content(gauge.periods(k, z));
  r.potential.resize(k.vertices);
  r.phase.resize(k.vertices);
  for (Index v = 0; v < k.vertices; ++v)
    if (index[v] != detail::missing) {
      r.potential[v] = solution[index[v]];
      r.phase[v] = detail::wrap(r.potential[v]);
    }
  for (Index e = 0; e < z.size(); ++e) {
    const auto& s = k.simplices[1][e];
    auto h = Rational(z[e]) + r.potential[s[1]] - r.potential[s[0]];
    r.increments.push_back(h);
    r.energy += Rational(detail::weight(weights, e)) * h * h;
  }
  return r;
}

// A certificate of the minimizer requires no linear solve. Zero weighted
// divergence implies orthogonality to every exact perturbation.
inline bool verify_circle(const SimplicialComplex& k, const Circle& r, Weights weights = {}) {
  detail::checked(k);
  detail::check_weights(k.count(1), weights);
  if (r.cocycle.size() != k.count(1) || r.increments.size() != k.count(1) || r.potential.size() != k.vertices ||
      r.phase.size() != k.vertices || !is_cocycle(k, 1, r.cocycle))
    return false;
  detail::Gauge gauge(k);
  if (r.multiplicity != content(gauge.periods(k, r.cocycle))) return false;
  for (Index v = 0; v < k.vertices; ++v) {
    if (gauge.parent[v] == v && !r.potential[v].is_zero()) return false;
    if (detail::wrap(r.potential[v]) != r.phase[v]) return false;
  }
  Values divergence(k.vertices);
  Rational energy = 0;
  for (Index e = 0; e < k.count(1); ++e) {
    const auto& s = k.simplices[1][e];
    const auto& h = r.increments[e];
    if (h != Rational(r.cocycle[e]) + r.potential[s[1]] - r.potential[s[0]]) return false;
    auto current = Rational(detail::weight(weights, e)) * h;
    divergence[s[0]] -= current;
    divergence[s[1]] += current;
    energy += h * current;
  }
  return energy == r.energy &&
         std::all_of(divergence.begin(), divergence.end(), [](const auto& x) { return x.is_zero(); });
}

namespace detail {
inline Rational step(const SimplicialComplex& k, const Circle& c, Index i, Index j) {
  if (i >= k.vertices || j >= k.vertices || c.increments.size() != k.count(1) || c.phase.size() != k.vertices)
    throw std::invalid_argument("circular: invalid edge or coordinate table");
  if (i == j) return 0;
  auto e = k.find({std::min(i, j), std::max(i, j)});
  if (e == missing) throw std::invalid_argument("circular: edge outside complex");
  Rational h = i < j ? c.increments[e] : -c.increments[e];
  if (wrap(c.phase[i] + h) != c.phase[j]) throw std::invalid_argument("circular: inconsistent increment");
  return h;
}
} // namespace detail

inline Integer winding(const SimplicialComplex& k, const Circle& c, std::span<const Index> walk) {
  if (walk.empty() || walk.front() >= k.vertices || walk.front() != walk.back())
    throw std::invalid_argument("circular: need a closed vertex walk");
  Rational sum = 0;
  for (Index j = 1; j < walk.size(); ++j)
    sum += detail::step(k, c, walk[j - 1], walk[j]);
  if (!sum.is_integer()) throw std::invalid_argument("circular: nonintegral period");
  return sum.numerator();
}

// Extend to barycentric coordinates with simplex support. Use the actual
// lifted edge differences, even if one edge wraps more than half a turn.
inline Rational interpolate(const SimplicialComplex& k, const Circle& c, std::span<const Index> vertices,
                            std::span<const Rational> weights) {
  if (vertices.empty() || vertices.size() != weights.size())
    throw std::invalid_argument("circular: invalid interpolation weights");
  Simplex s(vertices.begin(), vertices.end());
  std::sort(s.begin(), s.end());
  if (!k.contains(s) || c.phase.size() != k.vertices || s.back() >= k.vertices)
    throw std::invalid_argument("circular: need distinct vertices spanning a simplex");
  Rational sum = 0, x = 0;
  for (Index i = 0; i < weights.size(); ++i) {
    if (weights[i].sign() < 0) throw std::invalid_argument("circular: negative interpolation weight");
    sum += weights[i];
    x += weights[i] * detail::step(k, c, vertices[0], vertices[i]);
  }
  if (sum.is_zero()) throw std::invalid_argument("circular: zero interpolation weight");
  return detail::wrap(c.phase[vertices[0]] + x / sum);
}
} // namespace morphe::topology::circular
