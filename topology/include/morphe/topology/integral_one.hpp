// Integral H1 cycles, duals, certified torsion fillings and integral lifts
// of modular 1-cocycles. All transformations are over the integers.
#pragma once
#include <morphe/topology/persistent_one.hpp>
#include <morphe/algebra/smith.hpp>

#include <variant>

namespace morphe::topology::circular {
namespace detail {
inline algebra::ChainComplex checked(const SimplicialComplex& k) {
  return filtered_detail::checked_complex(k, lower_star_filtration(k, std::vector<Index>(k.vertices)));
}

// A spanning forest identifies integral cochains modulo vertex differences
// with chord coordinates, and cycles with their coefficients on the chords.
struct Gauge {
  std::vector<Index> parent, edge, order, chords;
  explicit Gauge(const SimplicialComplex& k) : parent(k.vertices, missing), edge(k.vertices, missing) {
    Forest forest(k.vertices);
    std::vector<std::vector<std::pair<Index, Index>>> adj(k.vertices);
    for (Index e = 0; e < k.count(1); ++e) {
      const auto& s = k.simplices[1][e];
      if (!forest.merge(s[0], s[1])) {
        chords.push_back(e);
        continue;
      }
      adj[s[0]].emplace_back(s[1], e);
      adj[s[1]].emplace_back(s[0], e);
    }
    for (Index v = 0; v < k.vertices; ++v)
      if (parent[v] == missing) {
        parent[v] = v;
        auto start = order.size();
        order.push_back(v);
        for (Index j = start; j < order.size(); ++j) {
          auto u = order[j];
          for (auto [w, e] : adj[u])
            if (parent[w] == missing) {
              parent[w] = u;
              edge[w] = e;
              order.push_back(w);
            }
        }
      }
  }
  Cochain periods(const SimplicialComplex& k, const Cochain& z) const {
    Cochain potential(k.vertices), out;
    for (auto v : order)
      if (parent[v] != v) potential[v] = potential[parent[v]] + (parent[v] < v ? z[edge[v]] : -z[edge[v]]);
    for (auto e : chords) {
      const auto& s = k.simplices[1][e];
      out.push_back(z[e] + potential[s[0]] - potential[s[1]]);
    }
    return out;
  }
  // Fill in tree edges from leaves to root so the chain has zero boundary.
  Cochain complete(const SimplicialComplex& k, Cochain z) const {
    Cochain b(k.vertices);
    for (auto e : chords) {
      const auto& s = k.simplices[1][e];
      b[s[0]] -= z[e];
      b[s[1]] += z[e];
    }
    for (auto it = order.rbegin(); it != order.rend(); ++it) {
      auto v = *it;
      if (parent[v] == v) continue;
      z[edge[v]] = parent[v] < v ? -b[v] : b[v];
      b[parent[v]] += b[v];
    }
    return z;
  }
};

inline void budget(Index rows, Index cols, Index limit) {
  if (rows && (cols > limit / rows || cols > Cochain{}.max_size() / rows))
    throw std::length_error("circular: dense matrix budget exceeded");
}

inline algebra::Smith normal_form(const SimplicialComplex& k, const algebra::ChainComplex& c, const Gauge& gauge,
                                  bool inverse, Index limit) {
  auto m = k.count(2), n = gauge.chords.size();
  budget(m, m, limit);
  budget(n, n, limit);
  algebra::Matrix a(m, n);
  std::vector<Index> column(k.count(1), missing);
  for (Index i = 0; i < n; ++i)
    column[gauge.chords[i]] = i;
  for (Index i = 0; i < m; ++i)
    for (const auto& e : c.boundary[2].columns[i])
      if (column[e.index] != missing) a(i, column[e.index]) = e.value;
  return algebra::smith(a, {true, true, false, inverse});
}
inline Integer pairing(const Cochain& a, const Cochain& b) {
  Integer x = 0;
  for (Index i = 0; i < a.size(); ++i)
    x += a[i] * b[i];
  return x;
}
inline Cochain row(const algebra::Matrix& m, Index j) {
  Cochain w(m.cols);
  for (Index i = 0; i < m.cols; ++i)
    w[i] = m(j, i);
  return w;
}
inline Cochain boundary2(const SimplicialComplex& k, const algebra::ChainComplex& c, const Cochain& f) {
  Cochain b(k.count(1));
  for (Index i = 0; i < k.count(2); ++i)
    for (const auto& e : c.boundary[2].columns[i])
      b[e.index] += e.value * f[i];
  return b;
}
inline bool divides(const Integer& d, const Cochain& v) {
  for (const auto& a : v)
    if (!(a % d).is_zero()) return false;
  return true;
}
} // namespace detail

struct NoLift {
  Integer divisor;
  Cochain witness; // integral 2-chain, closed modulo divisor
};
using Lift = std::variant<Cochain, NoLift>;

// Solve delta x = (delta a)/m in a forest gauge, then return a-mx.
// On obstruction a Smith row supplies a short verification independent of
// any choice of forest or normal form. The source modulus may be composite.
inline Lift integer_lift(const SimplicialComplex& k, const Cochain& a, const Integer& m, Index max_entries = 1000000) {
  if (m < 2) throw std::invalid_argument("circular: modulus below two");
  auto c = detail::checked(k);
  auto rhs = coboundary(k, 1, a);
  if (cochain_is_zero(rhs)) return a;
  if (!detail::divides(m, rhs)) throw std::invalid_argument("circular: cochain is not closed modulo the source modulus");
  for (auto& x : rhs)
    x /= m;
  detail::Gauge gauge(k);
  auto s = detail::normal_form(k, c, gauge, false, max_entries);
  Cochain y(s.rank());
  for (Index i = 0; i < s.rank(); ++i) {
    auto w = detail::row(s.U, i);
    auto b = detail::pairing(w, rhs);
    if (!(b % s.diagonal[i]).is_zero()) return NoLift{s.diagonal[i], std::move(w)};
    y[i] = b / s.diagonal[i];
  }
  // The target is rationally in the image by construction.
  Cochain z = a;
  for (Index i = 0; i < gauge.chords.size(); ++i)
    for (Index j = 0; j < s.rank(); ++j)
      if (!y[j].is_zero()) z[gauge.chords[i]] -= m * s.V(i, j) * y[j];
  if (!is_cocycle(k, 1, z)) throw std::logic_error("circular: inconsistent Smith solution");
  return z;
}

inline Lift integer_lift(const Slice& s, Index max_entries = 1000000) {
  return integer_lift(s.complex, s.cocycle, Integer(s.prime), max_entries);
}

inline bool verify_lift(const SimplicialComplex& k, const Cochain& a, const Integer& m, const Lift& result) {
  auto c = detail::checked(k);
  if (m < 2 || a.size() != k.count(1)) return false;
  if (auto z = std::get_if<Cochain>(&result))
    return z->size() == a.size() && is_cocycle(k, 1, *z) && detail::divides(m, cochain_sub(*z, a));
  const auto& [d, w] = std::get<NoLift>(result);
  if (d < 2 || w.size() != k.count(2) || !detail::divides(d, detail::boundary2(k, c, w))) return false;
  auto rhs = coboundary(k, 1, a);
  if (!detail::divides(m, rhs)) return false;
  for (auto& x : rhs)
    x /= m;
  return !(detail::pairing(w, rhs) % d).is_zero();
}

struct Factor {
  Integer order;       // zero for a free summand
  Cochain cycle, dual; // dense edge coefficients, pairing exactly one
  Cochain filling;     // empty for free, otherwise boundary = order * cycle
};
using Factors = std::vector<Factor>;

// U A V = D, with A the coboundary on the chords. The ith generator
// of coker(A^T) has chord coordinates row i of V^{-1}. Its dual is
// column i of V. For finite order, row i of U fills the multiple.
inline Factors integral_basis(const SimplicialComplex& k, Index max_entries = 1000000) {
  auto c = detail::checked(k);
  detail::Gauge gauge(k);
  auto s = detail::normal_form(k, c, gauge, true, max_entries);
  Factors out;
  for (Index i = 0; i < gauge.chords.size(); ++i) {
    if (i < s.rank() && s.diagonal[i].is_one()) continue;
    Factor g{0, Cochain(k.count(1)), Cochain(k.count(1)), {}};
    for (Index j = 0; j < gauge.chords.size(); ++j) {
      g.cycle[gauge.chords[j]] = s.V_inverse(i, j);
      g.dual[gauge.chords[j]] = s.V(j, i);
    }
    g.cycle = gauge.complete(k, std::move(g.cycle));
    if (i < s.rank()) {
      g.order = s.diagonal[i];
      g.filling = detail::row(s.U, i);
    }
    out.push_back(std::move(g));
  }
  return out;
}

// Dual pairings split off the listed summands. Compare rank and invariant
// factors with the existing sparse homology reduction for completeness.
inline bool verify_basis(const SimplicialComplex& k, const Factors& factors) {
  auto c = detail::checked(k);
  if (!k.count(1)) return factors.empty();
  auto h = algebra::homology(c, false).at(1);
  if (factors.size() != h.rank + h.torsion.size()) return false;
  for (Index i = 0; i < factors.size(); ++i) {
    const auto& [m, z, u, f] = factors[i];
    if (m != (i < h.torsion.size() ? h.torsion[i] : Integer(0)) || z.size() != k.count(1) || u.size() != z.size())
      return false;
    Cochain boundary(k.vertices);
    for (Index j = 0; j < z.size(); ++j) {
      const auto& edge = k.simplices[1][j];
      boundary[edge[1]] += z[j];
      boundary[edge[0]] -= z[j];
    }
    if (!cochain_is_zero(boundary)) return false;
    if (m.is_zero()) {
      if (!f.empty() || !is_cocycle(k, 1, u)) return false;
    } else if (f.size() != k.count(2) || detail::boundary2(k, c, f) != cochain_scale(m, z) ||
               !detail::divides(m, coboundary(k, 1, u)))
      return false;
  }
  for (Index i = 0; i < factors.size(); ++i)
    for (Index j = 0; j < factors.size(); ++j)
      if (detail::pairing(factors[i].dual, factors[j].cycle) != Integer(i == j ? 1 : 0)) return false;
  return true;
}

inline Cochain periods(const SimplicialComplex& k, const Cochain& z) {
  detail::checked(k);
  if (!is_cocycle(k, 1, z)) throw std::invalid_argument("circular: expected integral cocycle");
  return detail::Gauge(k).periods(k, z);
}

inline Integer content(const Cochain& periods) {
  Integer g = 0;
  for (const auto& x : periods)
    g = arithmetic::gcd(g, x);
  return g;
}

// Remove the exact tree part before division. This intentionally changes
// the cohomology class if its content exceeds one.
inline Cochain primitive(const SimplicialComplex& k, const Cochain& z) {
  auto period = periods(k, z);
  auto d = content(period);
  if (d.is_zero()) throw std::domain_error("circular: trivial integral class");
  detail::Gauge gauge(k);
  Cochain out(k.count(1));
  for (Index i = 0; i < period.size(); ++i)
    out[gauge.chords[i]] = period[i] / d;
  return out;
}
} // namespace morphe::topology::circular
