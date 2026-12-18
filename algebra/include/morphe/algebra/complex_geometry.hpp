// Gaussian rationals, projective transformations and certified winding
// counts for polynomials along rational polygons.
#pragma once
#include <morphe/arithmetic/rational.hpp>
#include <algorithm>
#include <concepts>
#include <vector>
namespace morphe::algebra::complex_geometry {
using Q = arithmetic::Rational;
struct Gaussian {
  Q re, im;
  Gaussian(Q x = 0, Q y = 0) : re(x), im(y) {}
  template <std::integral T> Gaussian(T x) : re(arithmetic::Integer(x)) {}
  template <std::floating_point T> Gaussian(T) = delete;
  Gaussian conjugate() const { return {re, -im}; }
  Q norm() const { return re * re + im * im; }
  bool is_zero() const { return re.is_zero() && im.is_zero(); }
  bool operator==(const Gaussian&) const = default;
  friend Gaussian operator+(Gaussian a, Gaussian b) { return {a.re + b.re, a.im + b.im}; }
  friend Gaussian operator-(Gaussian a, Gaussian b) { return {a.re - b.re, a.im - b.im}; }
  friend Gaussian operator*(Gaussian a, Gaussian b) { return {a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re}; }
  friend Gaussian operator/(Gaussian a, Gaussian b) {
    auto p = a * b.conjugate();
    return {p.re / b.norm(), p.im / b.norm()};
  }
};

struct Projective {
  Gaussian z, w;
  Projective(Gaussian a, Gaussian b = 1) : z(a), w(b) {
    if (z.is_zero() && w.is_zero()) throw std::invalid_argument("zero projective vector");
  }
  Q norm() const { return z.norm() + w.norm(); }
  bool operator==(const Projective& other) const { return z * other.w == w * other.z; }
};
inline Gaussian bracket(Projective a, Projective b) { return a.z * b.w - a.w * b.z; }
inline Q chordal_squared(Projective a, Projective b) { return bracket(a, b).norm() / (a.norm() * b.norm()); }
inline Projective cross_ratio(Projective a, Projective b, Projective c, Projective d) {
  return {bracket(a, c) * bracket(b, d), bracket(a, d) * bracket(b, c)};
}

class Mobius {
  Gaussian a, b, c, d;

public:
  Mobius(Gaussian aa, Gaussian bb, Gaussian cc, Gaussian dd) : a(aa), b(bb), c(cc), d(dd) {
    if (det().is_zero()) throw std::invalid_argument("singular Mobius transformation");
  }
  Gaussian det() const { return a * d - b * c; }
  Projective operator()(Projective p) const { return {a * p.z + b * p.w, c * p.z + d * p.w}; }
  Mobius inverse() const { return {d, Gaussian(0) - b, Gaussian(0) - c, a}; }
  // Pullback of the Fubini-Study metric divided by the metric.
  Q metric_ratio(Projective p) const {
    auto f = p.norm() / (*this)(p).norm();
    return det().norm() * f * f;
  }
};

using RealPoly = std::vector<Q>;
using Poly = std::vector<Gaussian>;
namespace detail {
inline void trim(RealPoly& f) {
  while (!f.empty() && f.back().is_zero())
    f.pop_back();
}
inline RealPoly rem(RealPoly a, const RealPoly& b) {
  if (b.empty()) throw std::domain_error("polynomial division by zero");
  while (a.size() >= b.size()) {
    auto ratio = a.back() / b.back();
    for (size_t i = 0; i < b.size(); i++)
      a[i + a.size() - b.size()] -= ratio * b[i];
    trim(a);
  }
  return a;
}
inline std::vector<RealPoly> chain(RealPoly p, RealPoly q) {
  trim(p);
  trim(q);
  if (p.empty()) throw std::domain_error("zero denominator");
  q = rem(q, p);
  std::vector<RealPoly> seq{std::move(p)};
  while (!q.empty()) {
    auto r = rem(seq.back(), q);
    for (auto& x : r)
      x = -x;
    seq.push_back(std::move(q));
    q = std::move(r);
  }
  return seq;
}
inline Q value(const RealPoly& f, Q x) {
  Q y;
  for (auto i = f.rbegin(); i != f.rend(); i++)
    y = y * x + *i;
  return y;
}
inline int changes(const std::vector<RealPoly>& seq, Q x) {
  int last = 0, count = 0;
  for (const auto& p : seq) {
    auto s = value(p, x).sign();
    if (s) {
      if (last && s != last) count++;
      last = s;
    }
  }
  return count;
}
inline Poly edge(const Poly& f, Gaussian a, Gaussian b) {
  // Horner substitution z = a + (b-a)t.
  Poly g;
  for (auto i = f.rbegin(); i != f.rend(); i++) {
    g.emplace_back();
    for (size_t j = g.size() - 1; j > 0; j--)
      g[j] = a * g[j] + (b - a) * g[j - 1];
    g[0] = a * g[0] + *i;
  }
  return g;
}
} // namespace detail

// Sum of the signs of g over distinct real zeros of f in (a,b).
// Both endpoints must be off the real zero set of f.
inline int sturm_tarski(RealPoly f, const RealPoly& g, Q a, Q b) {
  using namespace detail;
  trim(f);
  if (!(a < b) || value(f, a).is_zero() || value(f, b).is_zero())
    throw std::domain_error("invalid Sturm interval or endpoint root");
  RealPoly derivative;
  for (size_t j = 1; j < f.size(); j++)
    derivative.push_back(Q(arithmetic::Integer(j)) * f[j]);
  RealPoly numerator(derivative.size() + g.size());
  for (size_t j = 0; j < derivative.size(); ++j)
    for (size_t k = 0; k < g.size(); ++k)
      numerator[j+k] += derivative[j] * g[k];
  auto seq = chain(f, numerator);
  return changes(seq, a) - changes(seq, b);
}

inline int distinct_roots(RealPoly f, Q a, Q b) {
  return sturm_tarski(std::move(f), {Q(1)}, a, b);
}

struct Winding {
  int turns;
  Q shear;
  std::vector<int> indices;
};
inline Winding winding(const Poly& f, const std::vector<Gaussian>& polygon) {
  using namespace detail;
  if (polygon.size() < 3 || f.empty()) throw std::invalid_argument("need a nonempty polynomial and a polygon");
  Poly values;
  for (auto z : polygon) {
    Gaussian v;
    for (auto i = f.rbegin(); i != f.rend(); i++)
      v = v * z + *i;
    if (v.is_zero()) throw std::domain_error("root at polygon vertex");
    values.push_back(v);
  }
  // Shear (Re, Im) to (Re, Im + s Re). Each vertex forbids at most one integer.
  Q s = 0;
  while (std::any_of(values.begin(), values.end(), [&](auto v) { return (v.im + s * v.re).is_zero(); }))
    s += 1;
  Winding w{0, s, {}};
  int total = 0;
  for (size_t j = 0; j < polygon.size(); j++) {
    auto g = edge(f, polygon[j], polygon[(j + 1) % polygon.size()]);
    RealPoly x, y;
    for (auto z : g) {
      x.push_back(z.re);
      y.push_back(z.im + s * z.re);
    }
    auto seq = chain(y, x);
    // The last nonzero remainder is proportional to gcd(x,y).
    if (distinct_roots(seq.back(), 0, 1)) throw std::domain_error("root on polygon edge");
    int index = changes(seq, 0) - changes(seq, 1);
    w.indices.push_back(index);
    total += index;
  }
  if (total % 2) throw std::logic_error("nonintegral winding");
  w.turns = total / 2;
  return w;
}

inline int rectangle_roots(const Poly& f, Gaussian lo, Gaussian hi) {
  if (lo.re >= hi.re || lo.im >= hi.im) throw std::invalid_argument("empty rectangle");
  return winding(f, {lo, {hi.re, lo.im}, hi, {lo.re, hi.im}}).turns;
}
} // namespace morphe::algebra::complex_geometry
