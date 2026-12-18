// Simplicial generators and the Dragon Hall--Rado degree criterion.
// Backman, Eur and Simpson (2024), Thm 5.2.4. See matroid_geometry.md.
#pragma once
#include "matroid_chow.hpp"

namespace morphe::algebra::tropical {

// h_S = -sum_{F >= cl(S)} x_F in the full-flat presentation.
// Use alpha for -x_E when returning proper-flat ray heights.
inline Heights simplex(const Matroid& m, Mask set) {
  detail::require(set, "Chow: empty simplex");
  auto flat = m.closure(set);
  auto h = alpha(m);
  for (auto f : m.flats())
    if (f != m.all() && detail::subset(flat, f)) h[f] -= 1;
  return h;
}

struct Transversals {
  Mask obstruction;                        // bit positions in the list of sets, zero on success
  std::vector<std::vector<Index>> choices; // one row per reserved label
  bool unit_degree() const { return obstruction == 0; }
};

namespace detail {
inline void family(const Matroid& m, const Flag& sets) {
  require(sets.size() == m.dimension(), "Chow: one factor per fan dimension");
  for (auto s : sets) {
    require(s, "Chow: empty simplex");
    m.check(s);
  }
}
// Match one chosen basis, excluding a prescribed element. Augment along
// alternating paths. Every selected element belongs to its requested set.
inline bool match(const Flag& sets, Mask available, std::vector<Index>& choices) {
  std::vector<Index> owner(std::bit_width(available), sets.size());
  auto augment = [&](auto&& self, Index i, Mask& seen) -> bool {
    for (auto t = sets[i] & available; t; t &= t - 1) {
      auto b = low(t);
      if (b & seen) continue;
      seen |= b;
      auto& j = owner[label(b)];
      if (j == sets.size() || self(self, j, seen)) {
        j = i;
        return true;
      }
    }
    return false;
  };
  for (Index i = 0; i < sets.size(); ++i) {
    Mask seen = 0;
    if (!augment(augment, i, seen)) return false;
  }
  choices.resize(sets.size());
  for (auto t = available; t; t &= t - 1)
    choices.at(owner[label(t)]) = label(t);
  return true;
}
} // namespace detail

inline Transversals transversals(const Matroid& m, const Flag& sets) {
  detail::family(m, sets);
  std::vector<Mask> unions(Index(1) << sets.size());
  for (Mask s = 1; s < unions.size(); ++s) {
    auto value = unions[s & (s - 1)] | sets[detail::label(s)];
    if (m.rank(value) <= detail::count(s)) return {s, {}};
    unions[s] = value;
  }
  Transversals result{0, {}};
  // On success give a compact witness independent of the exponential
  // test: reserve each element e in turn, matching a basis of M/e.
  for (Index e = 0; e < m.labels(); ++e) {
    bool found = false;
    std::vector<Index> choices;
    for (auto b : m.bases())
      if ((b & detail::bit(e)) && detail::match(sets, b ^ detail::bit(e), choices)) {
        found = true;
        break;
      }
    if (!found) throw std::logic_error("Chow: no basis for a Hall--Rado certificate");
    result.choices.push_back(std::move(choices));
  }
  return result;
}

inline bool verify(const Matroid& m, const Flag& sets, const Transversals& w) {
  detail::family(m, sets);
  if (w.obstruction) {
    if (!w.choices.empty() || w.obstruction >= (Mask(1) << sets.size())) return false;
    Mask u = 0;
    for (auto t = w.obstruction; t; t &= t - 1)
      u |= sets[detail::label(t)];
    return m.rank(u) <= detail::count(w.obstruction);
  }
  if (w.choices.size() != m.labels()) return false;
  for (Index i = 0; i < m.labels(); ++i) {
    Mask basis = detail::bit(i);
    if (w.choices[i].size() != sets.size()) return false;
    for (Index j = 0; j < sets.size(); ++j) {
      auto e = w.choices[i][j];
      if (e >= m.labels() || !(sets[j] & detail::bit(e))) return false;
      basis |= detail::bit(e);
    }
    if (m.rank(basis) != m.rank()) return false;
  }
  return true;
}

// Finite rational specializations of the families in Backman (2026),
// Definitions 2.14 and 2.23. Our fan has the opposite ray convention.
// The third family includes simplices on non-flat subsets as well.
enum class Family { corank, complement, all_subsets };

inline Heights polarization(const Matroid& m, const Q& s, Family mode = Family::corank) {
  detail::require(s.sign() > 0, "Chow: positive parameter required");
  if (mode == Family::all_subsets) {
    Vector v;
    for (Index j = 0; j < m.labels(); ++j)
      v.push_back(arithmetic::pow(s, m.labels() - 1 - j) * arithmetic::pow(1 + s, j));
    return permutahedral(m, std::move(v));
  }
  detail::require(mode == Family::corank || mode == Family::complement, "Chow: unknown polarization");
  // Compute all sums of weights of nonempty flats inside F by a
  // subset transform. No enumeration of flat pairs is needed.
  Vector sums(m.all() + 1);
  Q total = 0;
  for (auto f : m.flats())
    if (f) {
      Index e = mode == Family::corank ? m.rank() - m.rank(f) : m.labels() - detail::count(f);
      total += sums[f] = arithmetic::pow(s, e);
    }
  for (Index j = 0; j < m.labels(); ++j)
    for (Mask f = 1; f <= m.all(); ++f)
      if (f & detail::bit(j)) sums[f] += sums[f ^ detail::bit(j)];
  Heights h;
  for (auto f : m.flats())
    if (f && f != m.all()) h[f] = ((f & 1) ? total : Q(0)) - sums[f];
  return h;
}
} // namespace morphe::algebra::tropical
