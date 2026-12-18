// Poincare pairing, mixed Lefschetz maps and exact Hodge--Riemann
// signatures in the ordinary matroid Chow ring. Computations for a
// supplied class do not assume ampleness or force a positive result.
#pragma once
#include "matroid_chow.hpp"
#include "finite_schemes.hpp"

namespace morphe::algebra::tropical {

struct Hodge {
  Index grade, expected_primitive;
  Matrix pairing;
  Matrix lefschetz;
  Matrix primitive;  // columns in the standard monomial basis
  Matrix form;       // signed bilinear form on the entire graded component
  Matrix restricted; // signed restriction to the primitive subspace
  ideals::Inertia inertia, primitive_inertia;

  bool duality() const { return pairing.rows == pairing.cols && pairing.rank() == pairing.rows; }
  bool hard() const { return lefschetz.rows == lefschetz.cols && lefschetz.rank() == lefschetz.rows; }
  bool positive() const { return primitive_inertia.positive == primitive.cols; }
  bool relations() const { return duality() && hard() && primitive.cols == expected_primitive && positive(); }
};

namespace detail {
struct Operators {
  Matrix pairing, lefschetz, next, form;
  Index expected;
};
inline Operators operators(const Chow& r, Index q, const Element& multiplier, const Element& polarizer) {
  auto d = r.dimension();
  r.check(multiplier);
  r.check(polarizer);
  require(q <= d / 2 && multiplier.grade == d - 2 * q && polarizer.grade == 1, "Chow: invalid Hodge degrees");
  const auto n = r.dimension(q), height = r.dimension(d - q + 1);
  auto budget = r.dense_budget();
  arrangements::detail::dense(n, n, budget);
  if (height > std::numeric_limits<Index>::max() - n) throw std::length_error("Chow: augmented dimensions");
  arrangements::detail::dense(n, n + height, budget);
  auto pairing = r.pairing(q);
  auto l = r.multiplication(multiplier, q);
  auto next = r.multiplication(r.product(multiplier, polarizer), q);
  auto form = Q(q % 2 ? -1 : 1) * (pairing * l);
  if (form != form.transpose()) throw std::logic_error("Chow: asymmetric intersection form");
  return {std::move(pairing), std::move(l), std::move(next), std::move(form), q ? n - r.dimension(q - 1) : n};
}
} // namespace detail

// Use a product of d-2q linear forms for multiplier in the mixed case.
// The additional polarizer defines the primitive kernel. Both can
// instead be arbitrary homogeneous classes of the indicated degrees.
inline Hodge hodge(const Chow& r, Index q, const Element& multiplier, const Element& polarizer) {
  auto a = detail::operators(r, q, multiplier, polarizer);
  auto primitive = arrangements::detail::relations(a.next.transpose());
  auto gram = primitive.transpose() * a.form * primitive;
  auto total = ideals::inertia(a.form), res = ideals::inertia(gram);
  return {q,
          a.expected,
          std::move(a.pairing),
          std::move(a.lefschetz),
          std::move(primitive),
          std::move(a.form),
          std::move(gram),
          total,
          res};
}
inline Hodge hodge(const Chow& r, Index q, const Element& ell) {
  detail::require(ell.grade == 1 && q <= r.dimension() / 2, "Chow: invalid Hodge degree");
  return hodge(r, q, r.power(ell, r.dimension() - 2 * q), ell);
}

inline bool verify(const Chow& r, const Element& multiplier, const Element& polarizer, const Hodge& witness) {
  if (witness.grade > r.dimension() / 2) return false;
  const auto q = witness.grade;
  auto a = detail::operators(r, q, multiplier, polarizer);
  auto& p = witness.primitive;
  const auto n = r.dimension(q), k = n - a.next.rank();
  if (p.rows != n || p.cols != k || p.a.size() != n * k || p.rank() != k || !(a.next * p).is_zero()) return false;
  if (witness.expected_primitive != a.expected || witness.form != a.form || witness.pairing != a.pairing ||
      witness.lefschetz != a.lefschetz)
    return false;
  auto gram = p.transpose() * a.form * p;
  return witness.restricted == gram && witness.inertia == ideals::inertia(a.form) &&
         witness.primitive_inertia == ideals::inertia(gram);
}
inline bool verify(const Chow& r, const Element& ell, const Hodge& witness) {
  if (witness.grade > r.dimension() / 2) return false;
  return verify(r, r.power(ell, r.dimension() - 2 * witness.grade), ell, witness);
}

// Mixed degrees in increasing powers of b. Scale by binomial(d,i)
// to get coefficients of the volume polynomial deg((a+t b)^d).
struct Mixed {
  Vector degrees, volume, slack;
  bool log_concave() const {
    for (auto& x : degrees)
      if (x.sign() < 0) return false;
    for (auto& x : slack)
      if (x.sign() < 0) return false;
    return true;
  }
};
inline Mixed mixed(const Chow& ring, const Element& a, const Element& b) {
  detail::require(a.grade == 1 && b.grade == 1, "Chow: mixed degrees need divisors");
  auto d = ring.dimension();
  Mixed out;
  for (Index i = 0; i <= d; ++i) {
    auto value = ring.degree(ring.product(ring.power(a, d - i), ring.power(b, i)));
    out.degrees.push_back(value);
    out.volume.push_back(value * Q(arithmetic::binomial(d, i)));
    if (i >= 2) {
      auto& v = out.degrees;
      out.slack.push_back(v[i - 1] * v[i - 1] - v[i - 2] * v[i]);
    }
  }
  return out;
}
} // namespace morphe::algebra::tropical
