// Exact cohomology jump ideals along affine lines of Aomoto weights.
// See arrangements.md and Budur-Wang, Definition-Proposition 2.2.
#pragma once

#include "orlik_solomon.hpp"
#include "polynomial_matrix.hpp"

#include <algorithm>
#include <cstddef>
#include <span>
#include <stdexcept>
#include <vector>

namespace morphe::algebra::arrangements {

class AomotoLine {
public:
  using Poly = polynomial_matrix::Poly;

private:
  std::vector<std::size_t> sizes_;
  std::vector<std::vector<Poly>> factors_;
  std::vector<std::size_t> dimensions(const Q* point) const {
    auto dimensions = sizes_;
    for (std::size_t k = 0; k < sizes_.size(); ++k) {
      std::size_t r = 0;
      for (const auto& f : factors_[k]) {
        if (point && f.at(*point).is_zero()) break;
        ++r;
      }
      dimensions[k] -= r;
      if (k + 1 < dimensions.size()) dimensions[k + 1] -= r;
    }
    return dimensions;
  }
  static std::vector<Poly> minors(const std::vector<Poly>& factors) {
    std::vector<Poly> g{1};
    for (const auto& f : factors)
      g.push_back(g.back() * f);
    return g;
  }

public:
  // Weights u + T v. Smith factors specialize correctly at every finite
  // parameter since both basis changes are unimodular over Q[T].
  AomotoLine(const OrlikSolomon& os, std::span<const Q> u, std::span<const Q> v)
      : sizes_(os.geometry().betti()), factors_(sizes_.size()) {
    if (u.size() != os.geometry().labels() || v.size() != u.size())
      throw std::invalid_argument("resonance: one coefficient per label in both vectors");
    if (*std::max_element(sizes_.begin(), sizes_.end()) > 128)
      throw std::length_error("resonance: polynomial Smith matrix exceeds 128");
    for (std::size_t k = 0; k + 1 < sizes_.size(); ++k) {
      const auto a = os.aomoto_map(u, k), b = os.aomoto_map(v, k);
      polynomial_matrix::PolynomialMatrix pencil(a.rows, a.cols);
      for (std::size_t i = 0; i < pencil.a.size(); ++i)
        pencil.a[i] = Poly(Vector{a.a[i], b.a[i]});
      const auto s = polynomial_matrix::smith(pencil);
      if (!polynomial_matrix::verify(pencil, s)) throw std::logic_error("resonance: invalid Smith certificate");
      for (std::size_t j = 0; j < s.rank; ++j)
        factors_[k].push_back(s.diagonal(j, j));
    }
  }
  const std::vector<Poly>& factors(std::size_t k) const { return factors_.at(k); }
  std::vector<std::size_t> generic_dimensions() const { return dimensions(nullptr); }
  std::vector<std::size_t> dimensions_at(const Q& t) const { return dimensions(&t); }

  // Monic generator of the ideal of order n-depth+1 minors of d_{k-1}
  // direct sum d_k. Zero means the entire line and one the empty locus.
  Poly jump(std::size_t k, std::size_t depth = 1) const {
    const auto n = sizes_.at(k);
    if (!depth) return 0;
    if (depth > n) return 1;
    const auto h = n - depth + 1;
    const auto left = k ? minors(factors_[k - 1]) : std::vector<Poly>{1};
    const auto right = minors(factors_[k]);
    Poly g;
    for (std::size_t i = 0; i < left.size() && i <= h; ++i)
      if (h - i < right.size()) g = polynomial_matrix::gcd(g, left[i] * right[h - i]);
    return g;
  }
};

} // namespace morphe::algebra::arrangements
