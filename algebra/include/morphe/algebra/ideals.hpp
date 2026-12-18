// Sparse multivariate arithmetic over Q and constructive ideal membership.
// Each basis element carries an expression in the original generators.
#pragma once
#include <morphe/arithmetic/rational.hpp>
#include "field_matrix.hpp"
#include <algorithm>
#include <limits>
#include <map>
#include <set>
#include <numeric>
#include <vector>

namespace morphe::algebra::ideals {
using Q = arithmetic::Rational;
using Monomial = std::vector<unsigned>;
enum class Order { lex, grevlex };

struct Compare {
  Order order;
  bool operator()(const Monomial& a, const Monomial& b) const {
    if (a.size() != b.size()) return a.size() < b.size();
    if (order == Order::lex) return a < b;
    auto degree = [](const Monomial& x) { return std::accumulate(x.begin(), x.end(), 0ULL); };
    auto x = degree(a), y = degree(b);
    if (x != y) return x < y;
    return std::lexicographical_compare(b.rbegin(), b.rend(), a.rbegin(), a.rend());
  }
};

inline bool divides(const Monomial& a, const Monomial& b) {
  if (a.size() != b.size()) throw std::invalid_argument("different monomial arities");
  for (size_t i = 0; i < a.size(); i++)
    if (a[i] > b[i]) return false;
  return true;
}

inline Monomial difference(Monomial a, const Monomial& b) {
  if (!divides(b, a)) throw std::invalid_argument("negative exponent");
  for (size_t i = 0; i < a.size(); i++)
    a[i] -= b[i];
  return a;
}

struct Ring {
  size_t variables;
  Order order = Order::grevlex;
  bool operator==(const Ring&) const = default;
};

class Polynomial {
  Ring ring_;
  std::map<Monomial, Q, Compare> terms_;
  void add(Monomial m, Q c) {
    if (c.is_zero()) return;
    auto [it, fresh] = terms_.try_emplace(std::move(m), c);
    if (!fresh && (it->second += c).is_zero()) terms_.erase(it);
  }

public:
  explicit Polynomial(Ring r, Q c = 0) : ring_(r), terms_(Compare{r.order}) {
    if (!c.is_zero()) add(Monomial(r.variables), c);
  }
  static Polynomial term(Ring r, Monomial a, Q c = 1) {
    if (a.size() != r.variables) throw std::invalid_argument("wrong exponent count");
    Polynomial p(r);
    p.add(std::move(a), c);
    return p;
  }
  static Polynomial variable(Ring r, size_t i) {
    Monomial a(r.variables);
    a.at(i) = 1;
    return term(r, a);
  }
  Ring ring() const { return ring_; }
  const auto& terms() const { return terms_; }
  bool is_zero() const { return terms_.empty(); }
  const auto& leading() const {
    if (is_zero()) throw std::domain_error("zero has no initial term");
    return *terms_.rbegin();
  }
  void compatible(const Polynomial& p) const {
    if (ring_ != p.ring_) throw std::invalid_argument("different polynomial rings");
  }
  Polynomial shifted(const Monomial& m, Q c = 1) const {
    if (m.size() != ring_.variables) throw std::invalid_argument("wrong exponent count");
    Polynomial p(ring_);
    if (!c.is_zero())
      for (const auto& [a, b] : terms_) {
        auto v = a;
        for (size_t i = 0; i < v.size(); i++) {
          if (v[i] > std::numeric_limits<unsigned>::max() - m[i]) throw std::overflow_error("exponent overflow");
          v[i] += m[i];
        }
        p.add(std::move(v), c * b);
      }
    return p;
  }
  friend bool operator==(const Polynomial&, const Polynomial&) = default;
  friend Polynomial operator+(Polynomial a, const Polynomial& b) {
    a.compatible(b);
    for (const auto& [v, c] : b.terms_)
      a.add(v, c);
    return a;
  }
  friend Polynomial operator-(Polynomial a, const Polynomial& b) {
    a.compatible(b);
    for (const auto& [v, c] : b.terms_)
      a.add(v, -c);
    return a;
  }
  friend Polynomial operator*(const Polynomial& a, const Polynomial& b) {
    a.compatible(b);
    Polynomial p(a.ring_);
    for (const auto& [v, c] : b.terms_)
      for (const auto& [w, d] : a.terms_) {
        auto m = v;
        for (size_t i = 0; i < m.size(); i++) {
          if (m[i] > std::numeric_limits<unsigned>::max() - w[i]) throw std::overflow_error("exponent overflow");
          m[i] += w[i];
        }
        p.add(std::move(m), c * d);
      }
    return p;
  }
  friend Polynomial operator*(Q c, const Polynomial& a) { return a.shifted(Monomial(a.ring_.variables), c); }
  Polynomial derivative(size_t i) const {
    if (i >= ring_.variables) throw std::out_of_range("unknown variable");
    Polynomial p(ring_);
    for (const auto& [v, c] : terms_)
      if (v[i]) {
        auto a = v;
        a[i]--;
        p.add(std::move(a), Q((long long)v[i]) * c);
      }
    return p;
  }
  Q evaluate(const std::vector<Q>& x) const {
    if (x.size() != ring_.variables) throw std::invalid_argument("wrong point dimension");
    Q y;
    for (const auto& [v, c] : terms_) {
      Q t = c;
      for (size_t i = 0; i < x.size(); i++)
        if (v[i]) t *= arithmetic::pow(x[i], v[i]);
      y += t;
    }
    return y;
  }
};

using Polys = std::vector<Polynomial>;
struct Division {
  Polys coefficients;
  Polynomial remainder;
};

inline Division divide(Polynomial f, const Polys& gs) {
  const auto r = f.ring();
  for (const auto& g : gs) {
    f.compatible(g);
    if (g.is_zero()) throw std::domain_error("zero divisor");
  }
  Division out{Polys(gs.size(), Polynomial(r)), Polynomial(r)};
  while (!f.is_zero()) {
    auto [v, c] = f.leading();
    size_t i = 0;
    while (i < gs.size() && !divides(gs[i].leading().first, v))
      i++;
    if (i == gs.size()) {
      auto t = Polynomial::term(r, v, c);
      out.remainder = out.remainder + t;
      f = f - t;
    } else {
      const auto& [w, d] = gs[i].leading();
      auto m = difference(v, w);
      out.coefficients[i] = out.coefficients[i] + Polynomial::term(r, m, c / d);
      f = f - gs[i].shifted(m, c / d);
    }
  }
  return out;
}

inline Polynomial combine(const Polys& row, const Polys& inputs, Ring r) {
  if (inputs.size() != row.size()) throw std::invalid_argument("witness width");
  Polynomial p(r);
  for (size_t i = 0; i < inputs.size(); i++)
    p = p + row[i] * inputs[i];
  return p;
}

// Row operations on [basis | certificates] lift a division to the input generators.
struct Basis {
  Ring ring;
  size_t generators;
  Polys elements;
  std::vector<Polys> certificates;
  void check_ring() const {
    for (const auto& g : elements)
      if (g.ring() != ring || g.is_zero()) throw std::invalid_argument("invalid basis element");
  }
  Division reduce(const Polynomial& f) const {
    if (f.ring() != ring) throw std::invalid_argument("different polynomial ring");
    auto d = divide(f, elements);
    Polys row(generators, Polynomial(ring));
    for (size_t i = 0; i < elements.size(); i++)
      if (!d.coefficients[i].is_zero())
        for (size_t j = 0; j < generators; j++)
          row[j] = row[j] + d.coefficients[i] * certificates.at(i).at(j);
    return {std::move(row), std::move(d.remainder)};
  }
};

inline std::pair<Polynomial, Polynomial> multipliers(const Polynomial& a, const Polynomial& b) {
  a.compatible(b);
  auto [m, c] = a.leading();
  auto [n, d] = b.leading();
  auto l = m;
  for (size_t i = 0; i < l.size(); i++)
    l[i] = std::max(m[i], n[i]);
  return {Polynomial::term(a.ring(), difference(l, m), Q(1) / c), Polynomial::term(a.ring(), difference(l, n), Q(1) / d)};
}

inline Basis groebner(Ring r, const Polys& inputs) {
  Basis b{r, inputs.size(), {}, {}};
  auto insert = [&](const Polynomial& f, Polys row) {
    auto d = b.reduce(f);
    if (d.remainder.is_zero()) return;
    Q c = Q(1) / d.remainder.leading().second;
    for (size_t j = 0; j < row.size(); j++)
      row[j] = c * (row[j] - d.coefficients[j]);
    b.elements.push_back(c * d.remainder);
    b.certificates.push_back(std::move(row));
  };
  for (size_t i = 0; i < inputs.size(); i++) {
    Polys e(inputs.size(), Polynomial(r));
    e[i] = Polynomial(r, 1);
    insert(inputs[i], std::move(e));
  }
  // Appending a new row also schedules all its critical pairs.
  for (size_t i = 0; i < b.elements.size(); i++)
    for (size_t j = 0; j < i; j++) {
      auto [u, v] = multipliers(b.elements[i], b.elements[j]);
      if (u.leading().first == b.elements[j].leading().first) continue; // relatively prime initials
      Polys row;
      for (size_t k = 0; k < inputs.size(); k++)
        row.push_back(u * b.certificates[i][k] - v * b.certificates[j][k]);
      insert(u * b.elements[i] - v * b.elements[j], std::move(row));
    }
  // Retain minimal initials, then reduce all their tails against the others.
  std::vector<size_t> keep;
  for (size_t i = 0; i < b.elements.size(); i++) {
    bool minimal = true;
    for (size_t j = 0; j < b.elements.size(); j++)
      if (i != j && divides(b.elements[j].leading().first, b.elements[i].leading().first)) minimal = false;
    if (minimal) keep.push_back(i);
  }
  std::sort(keep.begin(), keep.end(), [&](auto i, auto j) {
    return Compare{r.order}(b.elements[j].leading().first, b.elements[i].leading().first);
  });
  Basis reduced{r, inputs.size(), {}, {}};
  for (size_t i : keep) {
    Basis others{r, inputs.size(), {}, {}};
    for (size_t j : keep)
      if (i != j) {
        others.elements.push_back(b.elements[j]);
        others.certificates.push_back(b.certificates[j]);
      }
    auto d = others.reduce(b.elements[i]);
    for (size_t j = 0; j < inputs.size(); j++)
      d.coefficients[j] = b.certificates[i][j] - d.coefficients[j];
    reduced.elements.push_back(std::move(d.remainder));
    reduced.certificates.push_back(std::move(d.coefficients));
  }
  return reduced;
}

// Check Buchberger's criterion independently of any witness presentation.
inline bool critical_pairs_vanish(const Basis& b) {
  b.check_ring();
  for (size_t i = 0; i < b.elements.size(); i++)
    for (size_t j = 0; j < i; j++) {
      auto [u, v] = multipliers(b.elements[i], b.elements[j]);
      if (!divide(u * b.elements[i] - v * b.elements[j], b.elements).remainder.is_zero()) return false;
    }
  return true;
}

inline void require_groebner(const Basis& b) {
  if (!critical_pairs_vanish(b)) throw std::invalid_argument("basis fails Buchberger criterion");
}

// Independently check equality of ideals, reducedness and all S-pairs, including skipped pairs.
inline bool verify(const Basis& b, const Polys& inputs) {
  auto outside = [&](const Polynomial& p) { return p.ring() != b.ring; };
  if (std::any_of(inputs.begin(), inputs.end(), outside)) return false;
  for (const auto& row : b.certificates)
    if (std::any_of(row.begin(), row.end(), outside)) return false;
  if (b.generators != inputs.size() || b.elements.size() != b.certificates.size()) return false;
  for (size_t i = 0; i < b.elements.size(); i++) {
    const auto& f = b.elements[i];
    if (f.ring() != b.ring || f.is_zero() || f.leading().second != Q(1) || b.certificates[i].size() != inputs.size() ||
        combine(b.certificates[i], inputs, b.ring) != f)
      return false;
  }
  for (auto& f : inputs)
    if (!b.reduce(f).remainder.is_zero()) return false;
  for (size_t i = 0; i < b.elements.size(); i++)
    for (size_t j = 0; j < b.elements.size(); j++)
      if (i != j) {
        for (const auto& [v, c] : b.elements[i].terms())
          if (divides(b.elements[j].leading().first, v)) return false;
      }
  return critical_pairs_vanish(b);
}

// Adjoin t with 1 - t h and eliminate t to compute I : h^infinity.
inline Polys eliminate_prefix(const Basis& b, size_t count, Order result = Order::grevlex) {
  if (b.ring.order != Order::lex || count > b.ring.variables) throw std::invalid_argument("lex prefix required");
  require_groebner(b);
  Ring r{b.ring.variables - count, result};
  Polys out;
  for (const auto& g : b.elements) {
    const auto& m = g.leading().first;
    if (std::any_of(m.begin(), m.begin() + count, [](unsigned v) { return v != 0; })) continue;
    Polynomial p(r);
    for (const auto& [v, c] : g.terms())
      p = p + Polynomial::term(r, Monomial(v.begin() + count, v.end()), c);
    out.push_back(std::move(p));
  }
  return out;
}
inline Polys saturate(const Polys& input, const Polynomial& h) {
  auto r = h.ring();
  Ring ext{r.variables + 1, Order::lex};
  auto lift = [&](const Polynomial& p) {
    h.compatible(p);
    Polynomial g(ext);
    for (const auto& [v, c] : p.terms()) {
      auto m = v;
      m.insert(m.begin(), 0);
      g = g + Polynomial::term(ext, m, c);
    }
    return g;
  };
  Polys gs{Polynomial(ext, 1) - Polynomial::variable(ext, 0) * lift(h)};
  for (const auto& g : input)
    gs.push_back(lift(g));
  auto eliminated = eliminate_prefix(groebner(ext, gs), 1, r.order);
  return groebner(r, eliminated).elements;
}

// Enumerate the order ideal by its border. Pure powers bound every coordinate.
struct Quotient {
  std::vector<Monomial> standard;
  std::vector<FieldMatrix<Q>> variables;
};
inline Quotient quotient(const Basis& b, size_t limit = 512) {
  auto r = b.ring;
  require_groebner(b);
  std::vector<bool> bounded(r.variables);
  for (const auto& g : b.elements) {
    auto m = g.leading().first;
    auto i = std::find_if(m.begin(), m.end(), [](auto e) { return e > 0; });
    if (i == m.end()) return {{}, std::vector<FieldMatrix<Q>>(r.variables)};
    if (std::all_of(i + 1, m.end(), [](auto e) { return e == 0; })) bounded[i - m.begin()] = true;
  }
  if (std::find(bounded.begin(), bounded.end(), false) != bounded.end())
    throw std::domain_error("infinite dimensional quotient");
  Quotient q;
  std::map<Monomial, size_t> ids;
  std::set<Monomial, Compare> todo(Compare{r.order});
  todo.emplace(r.variables, 0U);
  while (!todo.empty()) {
    auto m = *todo.begin();
    todo.erase(todo.begin());
    if (std::any_of(b.elements.begin(), b.elements.end(), [&](auto& g) { return divides(g.leading().first, m); }))
      continue;
    if (ids.size() >= limit) throw std::length_error("quotient dimension exceeds dense matrix limit");
    ids.emplace(m, q.standard.size());
    q.standard.push_back(m);
    for (size_t i = 0; i < r.variables; i++) {
      m[i]++;
      todo.insert(m);
      m[i]--;
    }
  }
  for (size_t i = 0; i < r.variables; i++) {
    FieldMatrix<Q> a(ids.size(), ids.size());
    for (size_t j = 0; j < ids.size(); j++) {
      auto m = q.standard[j];
      m[i]++;
      auto d = divide(Polynomial::term(r, m), b.elements);
      for (const auto& [v, c] : d.remainder.terms())
        a(ids.at(v), j) = c;
    }
    q.variables.push_back(std::move(a));
  }
  return q;
}

// The point must lie on the scheme. Tangent dimension alone does not certify smoothness.
inline size_t tangent_dimension(const Polys& equations, const std::vector<Q>& point) {
  FieldMatrix<Q> jac(equations.size(), point.size());
  for (size_t i = 0; i < equations.size(); i++) {
    if (!equations[i].evaluate(point).is_zero()) throw std::domain_error("point off variety");
    for (size_t j = 0; j < point.size(); j++)
      jac(i, j) = equations[i].derivative(j).evaluate(point);
  }
  return point.size() - jac.rank();
}
inline Basis singular_hypersurface(const Polynomial& f) {
  if (f.is_zero()) throw std::invalid_argument("expected a nonzero equation");
  Polys system{f};
  for (size_t j = 0; j < f.ring().variables; j++)
    system.push_back(f.derivative(j));
  return groebner(f.ring(), system);
}
} // namespace morphe::algebra::ideals
