// Finite Q-algebras, change of term order and real point queries.
#pragma once
#include "ideals.hpp"
#include "complex_geometry.hpp"

namespace morphe::algebra::ideals {

using RationalMatrix = FieldMatrix<Q>;

inline Polynomial reorder(const Polynomial& p, Order order) {
  Ring r{p.ring().variables, order};
  Polynomial f(r);
  for (const auto& [m, c] : p.terms())
    f = f + Polynomial::term(r, m, c);
  return f;
}

inline Polys reorder(const Polys& ps, Order order) {
  Polys out;
  for (const auto& p : ps)
    out.push_back(reorder(p, order));
  return out;
}

// FGLM. A pivot stores a normalized residue and the polynomial in the new
// order that produced it. Only independent columns have descendants.
inline Basis fglm(const Basis& source, const Polys& generators, Order target, size_t limit = 128) {
  if (!verify(source, generators)) throw std::invalid_argument("unverified source basis");
  const auto q = quotient(source, limit);
  const auto n = q.standard.size();
  const Ring ring{source.ring.variables, target};
  Basis out{ring, generators.size(), {}, {}};
  struct Pivot {
    size_t row;
    RationalMatrix v;
    Polynomial f;
  };
  std::vector<Pivot> pivots;
  std::map<Monomial, RationalMatrix, Compare> pending(Compare{target});
  RationalMatrix unit(n, 1);
  if (n) unit(0, 0) = 1;
  pending.emplace(Monomial(ring.variables), unit);
  while (!pending.empty()) {
    auto node = pending.extract(pending.begin());
    const auto& m = node.key();
    if (std::any_of(out.elements.begin(), out.elements.end(),
                    [&](const auto& p) { return divides(p.leading().first, m); }))
      continue;
    auto residue = node.mapped();
    auto f = Polynomial::term(ring, m);
    for (const auto& pivot : pivots) {
      const Q scale = residue(pivot.row, 0);
      if (scale.is_zero()) continue;
      residue = residue - scale * pivot.v;
      f = f - scale * pivot.f;
    }
    size_t row = 0;
    while (row < n && residue(row, 0).is_zero())
      ++row;
    if (row == n) {
      auto d = source.reduce(reorder(f, source.ring.order));
      if (!d.remainder.is_zero()) throw std::logic_error("inconsistent FGLM dependency");
      out.elements.push_back(std::move(f));
      out.certificates.push_back(reorder(d.coefficients, target));
    } else {
      const Q inv = Q(1) / residue(row, 0);
      pivots.push_back({row, inv * residue, inv * f});
      for (size_t j = 0; j < ring.variables; ++j) {
        auto child = m;
        ++child[j];
        if (!pending.contains(child)) pending.emplace(std::move(child), q.variables[j] * node.mapped());
      }
    }
  }
  std::reverse(out.elements.begin(), out.elements.end());
  std::reverse(out.certificates.begin(), out.certificates.end());
  return out;
}

struct Inertia {
  size_t positive = 0, negative = 0, zero = 0;
  size_t rank() const { return positive + negative; }
  std::ptrdiff_t signature() const { return std::ptrdiff_t(positive) - std::ptrdiff_t(negative); }
  bool operator==(const Inertia&) const = default;
};

// Symmetric elimination by congruence. When the remaining diagonal is
// zero, replacing e_i by e_i+e_j yields pivot 2*a(i,j).
inline Inertia inertia(RationalMatrix a) {
  const size_t n = a.rows;
  if (n != a.cols || (n && (a.a.size() / n != n || a.a.size() % n)) || (!n && !a.a.empty()) || a != a.transpose())
    throw std::invalid_argument("inertia requires a symmetric matrix");
  Inertia result;
  for (size_t k = 0; k < n; ++k) {
    size_t i = k;
    while (i < n && a(i, i).is_zero())
      ++i;
    if (i == n) {
      for (i = k; i < n; ++i) {
        size_t j = i + 1;
        while (j < n && a(i, j).is_zero())
          ++j;
        if (j == n) continue;
        for (size_t u = k; u < n; ++u)
          a(i, u) += a(j, u);
        for (size_t u = k; u < n; ++u)
          a(u, i) += a(u, j);
        break;
      }
      if (i == n) {
        result.zero = n - k;
        break;
      }
    }
    if (i != k) {
      for (size_t u = k; u < n; ++u)
        std::swap(a(i, u), a(k, u));
      for (size_t u = k; u < n; ++u)
        std::swap(a(u, i), a(u, k));
    }
    if (a(k, k).sign() > 0)
      ++result.positive;
    else
      ++result.negative;
    for (size_t u = k + 1; u < n; ++u) {
      const Q scale = a(u, k) / a(k, k);
      for (size_t v = u; v < n; ++v) {
        a(u, v) -= scale * a(k, v);
        if (v != u) a(v, u) = a(u, v);
      }
    }
  }
  return result;
}

struct PointCounts {
  size_t length, complex_points, real_points;
  bool operator==(const PointCounts&) const = default;
};

struct Signs {
  size_t positive, negative, zero;
  bool operator==(const Signs&) const = default;
};

struct UnivariateRepresentation {
  Polynomial equation; // square-free and monic
  Polys coordinates;   // degree < number of distinct complex points
};

class FiniteScheme {
  Ring ring_;
  Quotient q_;
  std::vector<RationalMatrix> products_;

  static Q trace_pair(const RationalMatrix& x, const RationalMatrix& y) {
    Q t;
    for (size_t i = 0; i < x.rows; ++i)
      for (size_t j = 0; j < x.cols; ++j)
        if (!x(i, j).is_zero() && !y(j, i).is_zero()) t += x(i, j) * y(j, i);
    return t;
  }

  RationalMatrix form(const RationalMatrix& h) const {
    const size_t n = products_.size();
    // Tr(h b_i b_j) = sum_k Tr(h b_k) [M_i]_{k,j}.
    std::vector<Q> weights;
    for (const auto& m : products_)
      weights.push_back(trace_pair(h, m));
    RationalMatrix a(n, n);
    for (size_t i = 0; i < n; ++i)
      for (size_t j = i; j < n; ++j) {
        for (size_t k = 0; k < n; ++k)
          if (!products_[i](k, j).is_zero()) a(i, j) += weights[k] * products_[i](k, j);
        if (i != j) a(j, i) = a(i, j);
      }
    return a;
  }

public:
  explicit FiniteScheme(const Basis& b, size_t limit = 64) : ring_(b.ring), q_(quotient(b, limit)) {
    std::map<Monomial, size_t> index;
    const size_t n = q_.standard.size();
    for (const auto& m : q_.standard) {
      auto v = m;
      auto it = std::find_if(v.begin(), v.end(), [](unsigned e) { return e > 0; });
      if (it == v.end())
        products_.push_back(RationalMatrix::identity(n));
      else {
        --*it;
        products_.push_back(q_.variables[it - v.begin()] * products_.at(index.at(v)));
      }
      index.emplace(m, index.size());
    }
  }

  RationalMatrix multiplication(const Polynomial& h) const {
    if (h.ring() != ring_) throw std::invalid_argument("query belongs to another ring");
    const size_t n = q_.standard.size();
    RationalMatrix a(n, n);
    for (const auto& [m, c] : h.terms()) {
      auto value = c * RationalMatrix::identity(n);
      for (size_t j = 0; j < m.size(); ++j) {
        if (!m[j]) continue;
        auto x = q_.variables[j];
        for (unsigned k = m[j]; k; k >>= 1) {
          if (k & 1U) value = value * x;
          if (k > 1) x = x * x;
        }
      }
      a = a + value;
    }
    return a;
  }

  RationalMatrix hermite(const Polynomial& h) const { return form(multiplication(h)); }

  PointCounts counts() const {
    const auto n = q_.standard.size();
    const auto p = inertia(form(RationalMatrix::identity(n)));
    return {n, p.rank(), size_t(p.signature())};
  }

  Signs signs(const Polynomial& h) const {
    const auto a = multiplication(h);
    const auto difference = inertia(form(a)).signature();
    const auto nonzero = inertia(form(a * a)).signature();
    return {size_t((nonzero + difference) / 2), size_t((nonzero - difference) / 2),
            counts().real_points - size_t(nonzero)};
  }

  // Multiplicities weight the Vandermonde columns but cancel from both
  // solves. The Hankel matrix is nonsingular iff t separates the support.
  UnivariateRepresentation parameterize(const std::vector<Q>& coefficients) const {
    if (coefficients.size() != ring_.variables) throw std::invalid_argument("wrong linear form arity");
    const auto [n, d, real] = counts();
    Ring line{1, Order::lex};
    UnivariateRepresentation out{Polynomial::term(line, {unsigned(d)}), Polys(ring_.variables, Polynomial(line))};
    if (!d) return out;
    RationalMatrix t(n, n);
    for (size_t j = 0; j < coefficients.size(); ++j)
      t = t + coefficients[j] * q_.variables[j];
    RationalMatrix hankel(d, d), rhs(d, ring_.variables + 1);
    std::vector<Q> moments;
    auto power = RationalMatrix::identity(n);
    for (size_t i = 0; i < 2 * d; ++i) {
      moments.push_back(power.trace());
      if (i < d)
        for (size_t j = 0; j < ring_.variables; ++j)
          rhs(i, j + 1) = trace_pair(power, q_.variables[j]);
      if (i + 1 < 2 * d) power = power * t;
    }
    for (size_t i = 0; i < d; ++i) {
      for (size_t j = 0; j < d; ++j)
        hankel(i, j) = moments[i + j];
      rhs(i, 0) = -moments[i + d];
    }
    RationalMatrix solution;
    try {
      solution = hankel.inverse() * rhs;
    } catch (const std::domain_error&) {
      throw std::domain_error("linear form does not separate all points");
    }
    for (size_t i = 0; i < d; ++i) {
      auto p = Polynomial::term(line, {unsigned(i)});
      out.equation = out.equation + solution(i, 0) * p;
      for (size_t j = 0; j < ring_.variables; ++j)
        out.coordinates[j] = out.coordinates[j] + solution(i, j + 1) * p;
    }
    return out;
  }
};

struct RootInterval {
  Q lower, upper;
};

inline complex_geometry::RealPoly univariate_coefficients(const Polynomial& f, size_t max_degree = 4096) {
  if (f.ring().variables != 1) throw std::invalid_argument("expected a univariate polynomial");
  if (f.is_zero()) return {};
  const size_t degree = f.leading().first.front();
  if (degree > max_degree) throw std::length_error("univariate degree exceeds dense limit");
  complex_geometry::RealPoly v(degree + 1);
  for (const auto& [m, c] : f.terms())
    v[m[0]] = c;
  return v;
}

// Open rational intervals in increasing order. Endpoint roots are avoided
// by moving a cut toward the left until it misses the finite zero set.
inline std::vector<RootInterval> isolate(const Polynomial& f, Q width = Q(1, 1024), size_t max_cuts = 8192) {
  if (width.sign() <= 0 || f.is_zero()) throw std::invalid_argument("need positive width and nonzero polynomial");
  auto coefficients = univariate_coefficients(f);
  Q bound(1);
  for (size_t i = 0; i + 1 < coefficients.size(); ++i)
    bound = std::max(bound, Q(1) + arithmetic::abs(coefficients[i] / coefficients.back()));
  struct Work {
    Q a, b;
    int roots;
  };
  std::vector<Work> stack{{-bound, bound, complex_geometry::distinct_roots(coefficients, -bound, bound)}};
  std::vector<RootInterval> out;
  while (!stack.empty()) {
    auto [a, b, roots] = stack.back();
    stack.pop_back();
    if (!roots) continue;
    if (roots == 1 && b - a <= width) {
      out.push_back({a, b});
      continue;
    }
    auto cut = b;
    do {
      if (!max_cuts) throw std::length_error("root isolation exceeded subdivision budget");
      --max_cuts;
      cut = (a + cut) / Q(2);
    } while (f.evaluate({cut}).is_zero());
    const int left = complex_geometry::distinct_roots(coefficients, a, cut);
    if (roots > left) stack.push_back({cut, b, roots - left});
    if (left) stack.push_back({a, cut, left});
  }
  return out;
}

// Evaluate h on coordinates modulo the parameter equation, then apply
// the Sturm–Tarski formula on a single isolating interval.
inline int sign_at(const UnivariateRepresentation& rep, const RootInterval& interval, const Polynomial& h) {
  const auto& f = rep.equation;
  const auto p = univariate_coefficients(f);
  if (h.ring().variables != rep.coordinates.size()) throw std::invalid_argument("query arity");
  for (const auto& g : rep.coordinates)
    f.compatible(g);
  if (complex_geometry::distinct_roots(p, interval.lower, interval.upper) != 1)
    throw std::invalid_argument("interval must isolate exactly one root");
  auto reduce = [&](const Polynomial& t) { return divide(t, {f}).remainder; };
  Polynomial query(f.ring());
  for (const auto& [m, c] : h.terms()) {
    Polynomial term(f.ring(), c);
    for (size_t i = 0; i < m.size(); ++i) {
      auto value = rep.coordinates[i];
      for (unsigned k = m[i]; k; k >>= 1) {
        if (k & 1U) term = reduce(term * value);
        if (k > 1) value = reduce(value * value);
      }
    }
    query = query + term;
  }
  return complex_geometry::sturm_tarski(p, univariate_coefficients(query), interval.lower, interval.upper);
}

} // namespace morphe::algebra::ideals
