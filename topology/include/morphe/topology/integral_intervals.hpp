// Free interval decomposition over Z, or a proof of its impossibility.
// A positive answer gives cycles in the original cells. A negative
// answer gives a finite-order element of a structure map's cokernel.
#pragma once
#include <morphe/topology/integral_persistence.hpp>

#include <variant>

namespace morphe::topology::integral {

struct Obstruction {
  Index from, to; // from == 0 tests torsion in the target itself
  Integer order;
  Matrix cycle, ancestor, filling; // order * cycle = ancestor + d(filling)
  Matrix character;                // dual to target cycle coordinates modulo order
};

inline std::optional<Obstruction> obstruction(const Persistence& p, Index from, Index to) {
  auto a = p.arrow(from, to);
  const auto& x = p.level(from);
  const auto& y = p.level(to);
  auto relation = detail::join(a.matrix, y.group.relations());
  auto s = algebra::smith(relation, {.U = true, .V = true, .U_inverse = true});
  for (Index k = 0; k < s.rank(); ++k)
    if (s.diagonal[k] > 1) {
      auto coefficients = detail::columns(s.V, k, 1).transpose();
      auto ancestor = detail::columns(coefficients, 0, x.cycles.cols).transpose();
      auto fill = detail::columns(coefficients, x.cycles.cols, y.group.relations().cols).transpose();
      return Obstruction{from,
                         to,
                         s.diagonal[k],
                         y.cycles * detail::columns(s.U_inverse, k, 1),
                         x.cycles * ancestor,
                         p.filtered().basis(p.degree() + 1, to) * fill,
                         detail::columns(s.U.transpose(), k, 1).transpose()};
    }
  return {};
}

// Verify using only the input chain spaces, modular pairings and exact
// lattice membership. No Smith reduction or interval solver is invoked.
inline bool verify(const Persistence& p, const Obstruction& o) {
  const auto& c = p.filtered();
  auto k = p.degree();
  if (o.from >= o.to || o.to > p.length() || o.order <= 1 || !c.contains(k, o.to, o.cycle) ||
      !c.contains(k, o.from, o.ancestor) || !c.contains(k + 1, o.to, o.filling))
    return false;
  const auto& target = p.level(o.to);
  auto coords = Submodule(target.cycles).reduce(o.cycle);
  if (!coords.exact() || !detail::shape(o.character, 1, target.cycles.cols) || !(c.boundary(k) * o.ancestor).is_zero() ||
      detail::scaled(o.cycle, o.order) != detail::add(o.ancestor, c.boundary(k + 1) * o.filling))
    return false;
  return arithmetic::mod((o.character * coords.coefficients)(0, 0), o.order) == 1 &&
         detail::annihilates(o.character, target.group.relations(), o.order) &&
         detail::annihilates(o.character, target.coordinates(p.level(o.from).cycles), o.order);
}

struct Interval {
  Index birth;
  std::optional<Index> death;
  Matrix cycle;
  std::optional<Matrix> filling;
  bool alive(Index p) const { return birth <= p && (!death || p < *death); }
};

using Barcode = std::vector<Interval>;
using Decomposition = std::variant<Barcode, Obstruction>;

inline bool verify(const Persistence& p, const Barcode& bars) {
  const auto& c = p.filtered();
  auto k = p.degree();
  for (const auto& bar : bars) {
    if (!bar.birth || !c.contains(k, bar.birth, bar.cycle) || !(c.boundary(k) * bar.cycle).is_zero() ||
        bar.death.has_value() != bar.filling.has_value())
      return false;
    if (bar.death && (*bar.death <= bar.birth || !c.contains(k + 1, *bar.death, *bar.filling) ||
                      c.boundary(k + 1) * *bar.filling != bar.cycle))
      return false;
  }
  for (Index t = 1; t <= p.length(); ++t) {
    const auto& level = p.level(t);
    auto relations = Submodule(level.group.relations());
    auto rank = level.cycles.cols - relations.rank();
    Matrix chains(c.width(k), rank);
    Index next = 0;
    for (const auto& bar : bars)
      if (bar.alive(t)) {
        if (next >= rank) return false;
        for (Index i = 0; i < chains.rows; ++i)
          chains(i, next) = bar.cycle(i, 0);
        ++next;
      }
    if (next != rank) return false;
    // A rank-sized generating family is a free basis. The column
    // lattice must be the whole of the cycle lattice, not just full rank.
    auto all = detail::join(relations.basis(), level.coordinates(chains));
    if (Submodule(all).index() != Integer(1)) return false;
  }
  return true;
}

inline bool verify(const Persistence& p, const Decomposition& answer) {
  return std::visit([&](const auto& a) { return verify(p, a); }, answer);
}

// Full free-cokernel criterion, including nonadjacent composites and
// the maps from the zero prefix. On success, choose bases of the
// successive death subquotients for each birth and lift them to cycles.
inline Decomposition decompose(const Persistence& p) {
  for (Index i = 0; i < p.length(); ++i)
    for (Index j = i + 1; j <= p.length(); ++j)
      if (auto bad = obstruction(p, i, j)) return *bad;

  Barcode bars;
  for (Index i = 1; i <= p.length(); ++i) {
    if (p.arrow(i - 1, i).map.cokernel().invariants().trivial()) continue;
    auto extend = [&](std::optional<Index> death) {
      auto h = p.piece(i, death);
      auto s = algebra::smith(h.group.relations(), {.U_inverse = true});
      if (!algebra::torsion(s).empty()) throw std::logic_error("nonfree birth/death piece after free-cokernel tests");
      for (Index col = s.rank(); col < h.cycles.cols; ++col) {
        auto z = h.cycles * detail::columns(s.U_inverse, col, 1);
        std::optional<Matrix> filling;
        if (death) {
          auto v = p.level(*death).filling(z);
          if (!v) throw std::logic_error("missing death witness");
          filling = p.filtered().basis(p.degree() + 1, *death) * *v;
        }
        bars.push_back({i, death, std::move(z), std::move(filling)});
      }
    };
    for (Index j = i + 1; j <= p.length(); ++j)
      extend(j);
    extend({});
  }
  if (!verify(p, bars)) throw std::logic_error("failed to construct an integral interval basis");
  return bars;
}
} // namespace morphe::topology::integral
