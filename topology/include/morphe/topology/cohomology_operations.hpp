// Exact contraction of ordered simplicial cochains over a prime field. Coordinates, integer lifting
// obstructions and full triple Massey cosets. See topology/operations.md for proofs, costs and conventions.
#pragma once

#include <morphe/topology/cohomology.hpp>
#include <morphe/topology/filtered_morse.hpp>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

namespace morphe::topology::operations {

using arithmetic::Integer;
using arithmetic::Residue;
using Degree = std::size_t;
using Coordinates = std::vector<Residue>; // canonical residues
using Columns = std::vector<Coordinates>;

namespace detail {
constexpr Degree none = std::numeric_limits<Degree>::max();

inline void prime(Residue p) {
  if (p > static_cast<Residue>(std::numeric_limits<std::int64_t>::max()) || !arithmetic::is_prime(p))
    throw std::invalid_argument("cohomology operations require a prime below 2^63");
}

inline int orientation(Simplex& s) {
  int sign = 1;
  for (std::size_t i = 1; i < s.size(); ++i)
    for (std::size_t j = i; j && s[j - 1] > s[j]; --j) {
      std::swap(s[j - 1], s[j]);
      sign = -sign;
    }
  return std::adjacent_find(s.begin(), s.end()) == s.end() ? sign : 0;
}

inline Degree plus(Degree a, Degree b) {
  if (a > none - b) throw std::overflow_error("cochain degree overflow");
  return a + b;
}

inline void check(const Coordinates& x, Degree n, Residue p) {
  if (x.size() != n || std::any_of(x.begin(), x.end(), [&](auto v) { return v >= p; }))
    throw std::invalid_argument("unexpected coordinate size or noncanonical residue");
}

inline Coordinates residues(const Cochain& x, Residue p) {
  Coordinates result;
  result.reserve(x.size());
  for (const auto& value : x)
    result.push_back(arithmetic::residue(value, p));
  return result;
}

inline Cochain lift(const Coordinates& x) { return Cochain(x.begin(), x.end()); }

inline void axpy(Coordinates& y, Residue a, const Coordinates& x, Residue p) {
  if (!a) return;
  for (Degree i = 0; i < x.size(); ++i)
    if (x[i]) y[i] = arithmetic::mod_add(y[i], arithmetic::mod_mul(a, x[i], p), p);
}

inline void scale(Coordinates& x, Residue c, Residue p) {
  if (c != 1)
    for (auto& a : x)
      a = arithmetic::mod_mul(a, c, p);
}

inline bool zero(const Coordinates& x) {
  return std::all_of(x.begin(), x.end(), [](auto a) { return !a; });
}

struct Pivot {
  Coordinates column;       // highest nonzero entry normalized to 1
  Coordinates preimage;     // for a coboundary pivot
  Degree coordinate = none; // for a cohomology pivot
};

struct Decoder {
  std::vector<Pivot> table;
  std::vector<Cochain> basis;
  explicit Decoder(Degree n) : table(n) {}

  // When generating B, the preimage accompanies every elementary column operation. A dependence
  // therefore supplies a cocycle in the preceding degree. H pivots enter only after B is complete.
  bool insert(Coordinates x, Coordinates* preimage, Residue p) {
    for (Degree i = x.size(); i > 0; --i) {
      const auto j = i - 1;
      if (!x[j]) continue;
      auto& row = table[j];
      if (row.column.empty()) {
        const auto inv = arithmetic::mod_inverse(x[j], p);
        scale(x, inv, p);
        if (preimage) {
          scale(*preimage, inv, p);
          row.preimage = std::move(*preimage);
        } else {
          row.coordinate = basis.size();
          basis.push_back(lift(x));
        }
        row.column = std::move(x);
        return true;
      }
      const auto factor = p - x[j];
      axpy(x, factor, row.column, p);
      if (preimage) axpy(*preimage, factor, row.preimage, p);
    }
    return false;
  }
};
} // namespace detail

// A subspace with a unique coset normal form in the supplied ordered coordinates.
class Span {
  Residue p_;
  Columns rows_;
  Degree rank_ = 0;

public:
  Span(Degree dimension, Residue p) : p_(p) {
    detail::prime(p);
    rows_.resize(dimension);
  }
  Degree dimension() const { return rows_.size(); }
  Degree rank() const { return rank_; }
  Residue prime() const { return p_; }
  Columns basis() const {
    Columns columns;
    for (const auto& row : rows_)
      if (!row.empty()) columns.push_back(row);
    return columns;
  }
  Coordinates reduce(Coordinates v) const {
    detail::check(v, dimension(), p_);
    for (Degree i = v.size(); i > 0; --i) {
      const auto j = i - 1;
      if (v[j] && !rows_[j].empty()) detail::axpy(v, p_ - v[j], rows_[j], p_);
    }
    return v;
  }
  bool contains(const Coordinates& x) const { return detail::zero(reduce(x)); }
  bool insert(Coordinates v) {
    auto x = reduce(std::move(v));
    for (Degree i = x.size(); i > 0; --i)
      if (x[i - 1]) {
        detail::scale(x, arithmetic::mod_inverse(x[i - 1], p_), p_);
        rows_[i - 1] = std::move(x);
        ++rank_;
        return true;
      }
    return false;
  }
};

struct Splitting {
  Coordinates coordinates; // projection to H^k
  Cochain primitive;       // h(x) in C^{k-1}
  Cochain remainder;       // h(delta x) in C^k, zero exactly on cocycles
};

class Ring {
  SimplicialComplex k_;
  Residue p_;
  std::vector<detail::Decoder> layers_;

  Splitting decode(Degree d, Coordinates x) const {
    Coordinates alpha(betti(d)), primitive(d ? k_.count(d - 1) : 0);
    for (Degree i = x.size(); i > 0; --i) {
      const auto j = i - 1;
      if (!x[j]) continue;
      const auto& pivot = layers_[d].table[j];
      if (pivot.column.empty()) throw std::invalid_argument("cohomology coordinates require a cocycle");
      if (pivot.coordinate == detail::none)
        detail::axpy(primitive, x[j], pivot.preimage, p_);
      else
        alpha[pivot.coordinate] = x[j];
      detail::axpy(x, p_ - x[j], pivot.column, p_);
    }
    return {std::move(alpha), detail::lift(primitive), zero_cochain(k_, d)};
  }

public:
  explicit Ring(SimplicialComplex complex, Residue prime = 2) : k_(std::move(complex)), p_(prime) {
    detail::prime(p_);
    if (k_.vertices != k_.count(0)) throw std::invalid_argument("invalid vertex table");
    const auto filtration = lower_star_filtration(k_, std::vector<Degree>(k_.vertices));
    const auto chain = filtered_detail::checked_complex(k_, filtration);
    for (auto n : chain.n)
      layers_.emplace_back(n);
    for (Degree d = 0; d < layers_.size(); ++d) {
      const auto n = k_.count(d);
      const bool top = d + 1 == layers_.size();
      Columns columns(n, Coordinates(k_.count(d + 1)));
      if (!top) {
        const auto& boundary = chain.boundary[d + 1].columns;
        for (Degree j = 0; j < boundary.size(); ++j)
          for (const auto& e : boundary[j])
            columns[e.index][j] = e.value.sign() > 0 ? 1 : p_ - 1;
      }
      for (Degree i = 0; i < n; ++i) {
        Coordinates v(n);
        v[i] = 1;
        if (top || !layers_[d + 1].insert(std::move(columns[i]), &v, p_)) layers_[d].insert(std::move(v), nullptr, p_);
      }
    }
  }
  const SimplicialComplex& complex() const { return k_; }
  Residue prime() const { return p_; }
  Degree betti(Degree d) const { return d < layers_.size() ? layers_[d].basis.size() : 0; }
  const std::vector<Cochain>& basis(Degree d) const {
    static const std::vector<Cochain> empty;
    return d < layers_.size() ? layers_[d].basis : empty;
  }

  // Decoding also returns a primitive for the difference from the chosen representative.
  Splitting cocycle(Degree d, const Cochain& x) const {
    if (x.size() != k_.count(d)) throw std::invalid_argument("invalid cochain dimension");
    return decode(d, detail::residues(x, p_));
  }
  Coordinates coordinates(Degree d, const Cochain& x) const { return cocycle(d, x).coordinates; }

  Cochain representative(Degree d, const Coordinates& x) const {
    detail::check(x, betti(d), p_);
    Coordinates result(k_.count(d));
    for (Degree j = 0; j < x.size(); ++j)
      if (x[j]) detail::axpy(result, x[j], detail::residues(basis(d)[j], p_), p_);
    return detail::lift(result);
  }

  // x = i pi x + delta h x + h delta x. This projection is defined even on nonclosed input.
  Splitting split(Degree d, const Cochain& x) const {
    if (x.empty() || d >= k_.dimension()) return cocycle(d, x);
    auto remainder = cocycle(d + 1, coboundary(k_, d, x)).primitive;
    auto out = cocycle(d, cochain_sub(x, remainder));
    out.remainder = std::move(remainder);
    return out;
  }

  Coordinates product(Degree a, const Coordinates& u, Degree b, const Coordinates& v) const {
    const auto d = detail::plus(a, b);
    return coordinates(d, cup_product(k_, a, representative(a, u), b, representative(b, v)));
  }
};

struct Obstruction {
  Cochain integral_cocycle;    // delta x / m
  Coordinates value;           // its class modulo p
  std::optional<Cochain> lift; // agrees with the input modulo m and is closed modulo mp
};

// Connecting map for 0 -> F_p -- times m --> Z/(mp) -> Z/m -> 0.
// No fixed-width multiplication of coefficient moduli occurs.
inline Obstruction lift_obstruction(const Ring& ring, Degree d, const Cochain& x, const Integer& m) {
  if (m < Integer(2)) throw std::invalid_argument("the source modulus must be at least two");
  const auto next = detail::plus(d, 1);
  auto y = coboundary(ring.complex(), d, x);
  for (auto& v : y) {
    if (!(v % m).is_zero()) throw std::invalid_argument("input must be closed modulo the source modulus");
    v /= m;
  }
  auto split = ring.cocycle(next, y);
  std::optional<Cochain> lift;
  if (detail::zero(split.coordinates)) lift = cochain_sub(x, cochain_scale(m, split.primitive));
  return {std::move(y), std::move(split.coordinates), std::move(lift)};
}

inline Obstruction bockstein(const Ring& ring, Degree d, const Cochain& x) {
  return lift_obstruction(ring, d, x, Integer(ring.prime()));
}

struct Massey {
  Degree degree;
  Cochain left_primitive, right_primitive;
  Cochain representative;
  Coordinates value;
  Span indeterminacy;

  Coordinates normal_form() const { return indeterminacy.reduce(value); }
  bool contains_zero() const { return indeterminacy.contains(value); }
  bool contains(const Coordinates& y) const { return indeterminacy.reduce(y) == normal_form(); }
};

// With du = a cup b and dv = b cup c, take w = a cup v + (-1)^(|a|+1) u cup c.
// Return no value exactly when either consecutive class product obstructs definition.
inline std::optional<Massey> triple_massey(const Ring& ring, Degree i, const Cochain& a, Degree j, const Cochain& b,
                                           Degree k, const Cochain& c) {
  if (!i || !j || !k) throw std::invalid_argument("positive degrees required for the triple product");
  const auto left = detail::plus(i, j), right = detail::plus(j, k), d = detail::plus(i, right - 1);
  const auto& complex = ring.complex();
  ring.coordinates(i, a);
  ring.coordinates(j, b);
  ring.coordinates(k, c);
  auto u = ring.cocycle(left, cup_product(complex, i, a, j, b));
  auto v = ring.cocycle(right, cup_product(complex, j, b, k, c));
  if (!detail::zero(u.coordinates) || !detail::zero(v.coordinates)) return std::nullopt;
  const auto av = cup_product(complex, i, a, right - 1, v.primitive);
  const auto uc = cup_product(complex, left - 1, u.primitive, k, c);
  auto w = cochain_mod(i % 2 ? cochain_add(av, uc) : cochain_sub(av, uc), static_cast<std::int64_t>(ring.prime()));
  auto value = ring.coordinates(d, w);
  Span choices(ring.betti(d), ring.prime());
  for (const auto& z : ring.basis(right - 1))
    choices.insert(ring.coordinates(d, cup_product(complex, i, a, right - 1, z)));
  for (const auto& z : ring.basis(left - 1))
    choices.insert(ring.coordinates(d, cup_product(complex, left - 1, z, k, c)));
  return Massey{d, std::move(u.primitive), std::move(v.primitive), std::move(w), std::move(value), std::move(choices)};
}

} // namespace morphe::topology::operations
