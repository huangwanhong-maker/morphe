// Finite planar diagonal products and the dyadic two-error test of
// Arithmetic tensor geometry (December 2026), sections 1.1–1.2, equation (1.1).
#pragma once
#include "tensor.hpp"
#include <tuple>
namespace morphe::algebra::tensor {
using Z = arithmetic::Integer;
struct Point {
  Q x, y;
  auto operator<=>(const Point&) const = default;
};
using Placement = std::vector<Point>;

inline Q squared_distance(Point a, Point b) {
  auto x = a.x - b.x, y = a.y - b.y;
  return x * x + y * y;
}
inline Placement hull(Placement s) {
  std::sort(s.begin(), s.end());
  s.erase(std::unique(s.begin(), s.end()), s.end());
  if (s.size() < 3) return s;
  auto half = [](auto first, auto end) {
    Placement t;
    for (; first != end; ++first) {
      const auto& p = *first;
      while (t.size() > 1) {
        auto& a = t[t.size() - 2];
        auto& b = t.back();
        if ((b.x - a.x) * (p.y - a.y) > (p.x - a.x) * (b.y - a.y)) break;
        t.pop_back();
      }
      t.push_back(p);
    }
    t.pop_back();
    return t;
  };
  auto out = half(s.begin(), s.end()), other = half(s.rbegin(), s.rend());
  out.insert(out.end(), other.begin(), other.end());
  return out;
}

// Closed, nonnegative enclosures. Round sqrt outwards on a binary grid.
// For log2, track a normalized mantissa by outward-rounded repeated squaring.
// If a threshold is ambiguous the remaining unexamined bits give an enclosure.
struct Bounds {
  Q lo, hi;
  friend Bounds operator+(Bounds a, Bounds b) { return {a.lo + b.lo, a.hi + b.hi}; }
  friend Bounds operator*(Bounds a, Bounds b) { return {a.lo * b.lo, a.hi * b.hi}; }
};
inline Z binary_unit(unsigned bits) {
  if (bits > 4096) throw std::length_error("precision exceeds 4096 bits");
  return arithmetic::pow(Z(2), bits);
}
inline Bounds root_bounds(Q x, unsigned bits = 40) {
  if (x < 0) throw std::domain_error("negative squared length");
  const auto scale = binary_unit(bits);
  if (x.is_zero()) return {};
  Z a = x.numerator() * scale * scale, b = x.denominator(), n = a / b;
  Z r = arithmetic::pow(Z(2), (n.bit_length() + 1) / 2);
  while (!r.is_zero()) {
    auto t = (r + n / r) / 2;
    if (t >= r) break;
    r = t;
  }
  return {Q(r, scale), Q(r * r * b == a ? r : r + 1, scale)};
}
inline Bounds log_bounds(Q x, unsigned bits = 40) {
  if (x < 1) throw std::domain_error("logarithm argument below one");
  auto unit = binary_unit(bits);
  auto shift = x.numerator().bit_length() - x.denominator().bit_length();
  Z d = x.denominator() * arithmetic::pow(Z(2), shift);
  if (x.numerator() < d) {
    d /= 2;
    shift--;
  }
  Q out{Z(shift)};
  if (x.numerator() == d) return {out, out};
  Z scale = unit * unit * 65536, n = x.numerator() * scale, l = n / d, h = (n + d - 1) / d;
  Q step = 1;
  for (unsigned i = 0; i < bits; i++) {
    l = l * l / scale;
    h = (h * h + scale - 1) / scale;
    if (l < 2 * scale && h >= 2 * scale) break;
    step /= 2;
    if (l >= 2 * scale) {
      l /= 2;
      h = (h + 1) / 2;
      out += step;
    }
  }
  return {out, out + step};
}
inline Bounds delta(Placement points, unsigned bits = 40) {
  auto p = hull(std::move(points));
  Bounds d;
  for (size_t i = 0; i < p.size(); i++)
    d = d + root_bounds(squared_distance(p[i], p[(i + 1) % p.size()]), bits);
  return {d.lo / 2, d.hi / 2};
}
struct Diagonal {
  Shape sites;
  size_t dimension;
};
class SharedIndices {
  Placement sites_;
  std::vector<Diagonal> labels_;

public:
  SharedIndices(Placement sites, std::vector<Diagonal> labels) : sites_(std::move(sites)), labels_(std::move(labels)) {
    if (sites_.empty()) throw std::invalid_argument("empty placement");
    auto sorted = sites_;
    std::sort(sorted.begin(), sorted.end());
    if (std::adjacent_find(sorted.begin(), sorted.end()) != sorted.end())
      throw std::invalid_argument("group coincident sites first");
    for (const auto& [m, d] : labels_) {
      mask(sites_.size(), m);
      if (m.empty() || !d) throw std::invalid_argument("empty diagonal");
    }
  }
  const Placement& sites() const { return sites_; }
  Bounds cost(unsigned bits = 40) const {
    Bounds out;
    for (const auto& [m, d] : labels_) {
      Placement p;
      for (auto i : m)
        p.push_back(sites_[i]);
      out = out + delta(p, bits) * log_bounds(Q(Z(d)), bits);
    }
    return out;
  }
  Z cut_rank(const Shape& left) const {
    auto flag = mask(sites_.size(), left);
    Z rank = 1;
    for (const auto& [m, d] : labels_)
      if (std::any_of(m.begin(), m.end(), [&](auto i) { return flag[i] != flag[m[0]]; })) rank *= Z(d);
    return rank;
  }
  std::vector<Z> dimensions() const {
    std::vector<Z> dims(sites_.size(), Z(1));
    for (const auto& [m, d] : labels_)
      for (auto i : m)
        dims[i] *= Z(d);
    return dims;
  }
  Tensor expand(size_t max_entries = 1 << 20) const {
    Shape dims(sites_.size(), 1), ranges;
    for (const auto& [m, d] : labels_) {
      ranges.push_back(d);
      for (auto i : m)
        dims[i] = product(dims[i], d);
    }
    if (volume(dims) > max_entries) throw std::length_error("dense tensor budget");
    Tensor out(dims);
    size_t n = volume(ranges);
    for (size_t k = 0; k < n; k++) {
      auto a = index(ranges, k);
      Shape dst(sites_.size());
      for (size_t j = 0; j < a.size(); j++)
        for (auto i : labels_[j].sites)
          dst[i] = dst[i] * ranges[j] + a[j];
      out.at(dst) = 1;
    }
    return out;
  }
};

// Uniform upper bound on P for a sum of local restrictions. It depends
// only on the sources. Providing the maps is a separate obligation.
inline Q sum_upper(const std::vector<SharedIndices>& sources, unsigned bits = 40) {
  if (sources.empty()) throw std::invalid_argument("need at least one source");
  const auto& sites = sources.front().sites();
  Q maximum;
  for (const auto& s : sources) {
    if (s.sites() != sites) throw std::invalid_argument("different placements");
    maximum = std::max(maximum, s.cost(bits).hi);
  }
  return maximum + delta(sites, bits).hi * log_bounds(Q(Z(sources.size())), bits).hi;
}

// Evaluate the hypotheses and a conservative lower bound on P(Z).
// Absence of a bound means the strict alpha+beta test did not succeed.
struct TwoErrors {
  Q relative_squared;
  Bounds alpha;
  Q beta;
  std::optional<Q> spectral_lower;
};
inline TwoErrors two_errors(const SharedIndices& y, const Tensor& z, const Tensor& g, unsigned b, unsigned q,
                            unsigned bits = 40) {
  if (!q || g.shape() != z.shape()) throw std::invalid_argument("need q >= 1 and equal error shapes");
  auto target = y.expand(z.size());
  if (target.shape() != z.shape()) throw std::invalid_argument("target shape");
  Q grid(binary_unit(b)), congruence(binary_unit(q)), residual;
  for (size_t i = 0; i < z.size(); i++) {
    if (!(z[i] * grid).is_integer() || !(g[i] / congruence).is_integer())
      throw std::domain_error("dyadic hypothesis failed");
    auto l = target[i] - z[i] - g[i];
    residual += l * l;
  }
  Q ratio = residual / target.norm_squared();
  auto rho = root_bounds(ratio, bits);
  Bounds alpha{log_bounds(1 + 3 * rho.lo, bits).lo, log_bounds(1 + 3 * rho.hi, bits).hi};
  Q beta{Z(b), Z(b) + Z(q)}, loss = alpha.hi + beta;
  TwoErrors result{ratio, alpha, beta, {}};
  if (loss < 1 && y.sites().size() > 1) {
    Q diameter2;
    for (const auto& a : y.sites())
      for (const auto& c : y.sites())
        diameter2 = std::max(diameter2, squared_distance(a, c));
    result.spectral_lower = (1 - loss) * y.cost(bits).lo -
                            loss * root_bounds(diameter2, bits).hi * log_bounds(Q(Z(target.size())), bits).hi -
                            delta(y.sites(), bits).hi * log_bounds(3, bits).hi;
  }
  return result;
}
} // namespace morphe::algebra::tensor
