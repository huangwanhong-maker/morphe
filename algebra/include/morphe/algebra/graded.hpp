// Hilbert series, syzygies and radical tests over Q using ideals.hpp.
#pragma once
#include "ideals.hpp"
#include <optional>
namespace morphe::algebra::ideals {
using Z = arithmetic::Integer;

// The polynomial numerator is in ascending order. After cancellation,
// series = numerator(t)/(1-t)^dimension for a nonzero graded quotient.
// The zero ring is represented by an empty numerator and no dimension.
struct HilbertSeries {
  std::vector<Z> numerator;
  std::optional<size_t> dimension;
  Z multiplicity() const { return std::accumulate(numerator.begin(), numerator.end(), Z(0)); }
  Z at(size_t degree) const {
    if (!dimension) return 0;
    if (*dimension == 0) return degree < numerator.size() ? numerator[degree] : Z(0);
    Z h = 0;
    for (size_t j = 0; j < numerator.size() && j <= degree; j++)
      if (!numerator[j].is_zero()) {
        // [t^k](1-t)^(-d) = binomial(k+d-1,d-1).
        Z count = 1;
        for (size_t i = 1; i < *dimension; i++)
          count = arithmetic::exact_div(count * (Z(degree - j) + Z(i)), Z(i));
        h += numerator[j] * count;
      }
    return h;
  }
};

inline size_t total_degree(const Monomial& m) {
  size_t d = 0;
  for (auto e : m) {
    if (e > std::numeric_limits<size_t>::max() - d) throw std::overflow_error("total degree overflow");
    d += e;
  }
  return d;
}

// Inclusion-exclusion on the lcm lattice of the initial ideal. Works in
// either order for a homogeneous ideal. Nonhomogeneous grevlex gives
// the associated graded dimensions of the total-degree filtration.
inline HilbertSeries hilbert_series(const Basis& b, size_t max_terms = 100000, size_t max_degree = 100000) {
  require_groebner(b);
  std::map<Monomial, Z> terms;
  terms.emplace(Monomial(b.ring.variables), 1);
  for (const auto& g : b.elements) {
    auto& m = g.leading().first;
    if (b.ring.order == Order::lex)
      for (const auto& [a, c] : g.terms())
        if (total_degree(a) != total_degree(m)) throw std::invalid_argument("inhomogeneous input needs degree order");
    auto next = terms;
    for (const auto& [a, c] : terms) {
      auto v = a;
      for (size_t j = 0; j < a.size(); j++)
        v[j] = std::max(a[j], m[j]);
      if ((next[v] -= c).is_zero()) next.erase(v);
      if (next.size() > max_terms) throw std::length_error("lcm lattice exceeded limit");
    }
    terms = std::move(next);
  }
  size_t dimension = b.ring.variables;
  std::vector<Z> p;
  for (const auto& [m, c] : terms) {
    size_t d = total_degree(m);
    if (d > max_degree || d >= p.max_size()) throw std::length_error("Hilbert numerator too large");
    if (p.size() <= d) p.resize(d + 1);
    p[d] += c;
  }
  while (!p.empty() && p.back().is_zero())
    p.pop_back();
  if (p.empty()) return {};
  while (dimension && std::accumulate(p.begin(), p.end(), Z(0)).is_zero()) {
    std::partial_sum(p.begin(), p.end(), p.begin());
    p.pop_back();
    dimension--;
  }
  return {std::move(p), dimension};
}

// Lift Schreyer's pair relations to the chosen input presentation.
// The extra rows from F - A G account for the kernel of a change of generators.
inline std::vector<Polys> syzygies(const Basis& b, const Polys& inputs) {
  if (!verify(b, inputs)) throw std::invalid_argument("invalid Groebner certificate");
  std::vector<Polys> rows;
  auto append = [&](Polys v) {
    if (std::any_of(v.begin(), v.end(), [](const Polynomial& p) { return !p.is_zero(); })) rows.push_back(std::move(v));
  };
  for (size_t i = 0; i < inputs.size(); i++) {
    auto d = b.reduce(inputs[i]);
    Polys row(inputs.size(), Polynomial(b.ring));
    row[i] = Polynomial(b.ring, 1);
    for (size_t k = 0; k < row.size(); k++)
      row[k] = row[k] - d.coefficients[k];
    append(std::move(row));
  }
  for (size_t i = 0; i < b.elements.size(); i++)
    for (size_t j = 0; j < i; j++) {
      auto [u, v] = multipliers(b.elements[i], b.elements[j]);
      auto d = b.reduce(u * b.elements[i] - v * b.elements[j]);
      Polys row;
      for (size_t k = 0; k < inputs.size(); k++)
        row.push_back(u * b.certificates[i][k] - v * b.certificates[j][k] - d.coefficients[k]);
      append(std::move(row));
    }
  return rows;
}

struct PowerWitness {
  unsigned exponent;
  Polys coefficients;
};

// Rabinowitsch's trick with a constructive power in I. A unit certificate
// for 1 = sum a_i(t,x) f_i(x) + b(t,x)(1-t h) becomes a witness for h^N
// after substituting t=1/h and clearing denominators.
inline std::optional<PowerWitness> radical_member(const Polys& inputs, const Polynomial& h) {
  auto r = h.ring();
  for (auto& f : inputs)
    h.compatible(f);
  if (h.is_zero()) return PowerWitness{1, Polys(inputs.size(), Polynomial(r))};
  Ring ext{r.variables + 1, Order::lex};
  auto lift = [&](const Polynomial& f) {
    Polynomial p(ext);
    for (auto& [v, c] : f.terms()) {
      auto a = v;
      a.insert(a.begin(), 0);
      p = p + Polynomial::term(ext, a, c);
    }
    return p;
  };
  Polys enlarged;
  for (auto& f : inputs)
    enlarged.push_back(lift(f));
  enlarged.push_back(Polynomial(ext, 1) - Polynomial::variable(ext, 0) * lift(h));
  auto b = groebner(ext, enlarged);
  auto d = b.reduce(Polynomial(ext, 1));
  if (!d.remainder.is_zero()) return {};
  d.coefficients.pop_back();
  unsigned n = 1;
  for (auto& p : d.coefficients)
    for (auto& [v, c] : p.terms())
      n = std::max(n, v[0]);
  auto power = [&](unsigned e) {
    Polynomial p(r, 1), base = h;
    while (e) {
      if (e & 1) p = p * base;
      e >>= 1;
      if (e) base = base * base;
    }
    return p;
  };
  Polys result;
  for (auto& p : d.coefficients) {
    Polynomial q(r);
    for (auto& [v, c] : p.terms())
      q = q + Polynomial::term(r, Monomial(v.begin() + 1, v.end()), c) * power(n - v[0]);
    result.push_back(std::move(q));
  }
  return PowerWitness{n, std::move(result)};
}
} // namespace morphe::algebra::ideals
