// Multigraded Betti numbers of a monomial quotient via the Taylor
// resolution tensored with the residue field. All ranks are exact over Q.
#pragma once

#include <morphe/algebra/resolutions.hpp>

#include <algorithm>
#include <bit>
#include <cstddef>
#include <limits>
#include <map>
#include <stdexcept>
#include <utility>
#include <vector>

namespace morphe::algebra::ideals {

struct TaylorLimits {
  std::size_t max_subsets = 65536;          // includes the empty face
  std::size_t max_matrix_entries = 1000000; // per multidegree and homological degree
};

struct MonomialBetti {
  std::vector<Monomial> minimal_generators;
  std::map<Monomial, std::map<std::size_t, std::size_t>> by_multidegree; // [exponents][homological degree]
  BettiTable graded;
  std::size_t subsets = 0;
};

namespace taylor_detail {
using Masks = std::vector<std::size_t>;

// The entry removing vertex j survives modulo the variables precisely when
// its face still has the same lcm. The two lists have a common lcm and
// contain masks in increasing order.
inline std::size_t rank(const Masks& source, const Masks& target, TaylorLimits limits) {
  if (source.empty() || target.empty()) return 0;
  if (source.size() > limits.max_matrix_entries / target.size()) throw std::length_error("Taylor: matrix entry limit");
  FieldMatrix<Q> boundary(target.size(), source.size());
  for (std::size_t j = 0; j < source.size(); ++j) {
    int sign = 1;
    for (auto mask = source[j]; mask; mask &= mask - 1) {
      const auto vertex = std::size_t{1} << std::countr_zero(mask);
      const auto face = source[j] ^ vertex;
      const auto p = std::lower_bound(target.begin(), target.end(), face);
      if (p != target.end() && *p == face) boundary(static_cast<std::size_t>(p - target.begin()), j) = Q(sign);
      sign = -sign;
    }
  }
  return boundary.rank();
}
} // namespace taylor_detail

// Discard zero entries, scalar factors, duplicate generators and redundant
// multiples before enumerating the full simplex. The result concerns R/I.
inline MonomialBetti monomial_betti(Ring r, const Polys& generators, TaylorLimits limits = {}) {
  const auto input = ideal_presentation(r, generators);
  std::vector<Monomial> candidates;
  for (const auto& column : input.columns) {
    const auto& f = column.front();
    if (f.is_zero()) continue;
    if (f.terms().size() != 1) throw std::invalid_argument("Taylor: expected monomial generators");
    candidates.push_back(f.leading().first);
  }
  std::sort(candidates.begin(), candidates.end(), [](const auto& a, const auto& b) {
    const auto da = total_degree(a), db = total_degree(b);
    return da == db ? a < b : da < db;
  });
  MonomialBetti result;
  auto& minimal = result.minimal_generators;
  for (auto& m : candidates) {
    if (std::none_of(minimal.begin(), minimal.end(), [&](const auto& a) { return divides(a, m); }))
      minimal.push_back(std::move(m));
  }
  const auto n = minimal.size();
  if (n >= std::numeric_limits<std::size_t>::digits || (std::size_t{1} << n) > limits.max_subsets)
    throw std::length_error("Taylor: subset limit");
  result.subsets = std::size_t{1} << n;
  // Group all subsets by lcm and cardinality. The empty subset has label 1.
  std::map<Monomial, std::map<std::size_t, taylor_detail::Masks>> strands;
  std::vector<Monomial> labels(result.subsets, Monomial(r.variables));
  for (std::size_t mask = 0; mask < result.subsets; ++mask) {
    auto& label = labels[mask];
    if (mask) {
      const auto& m = minimal[std::countr_zero(mask)];
      const auto& parent = labels[mask & (mask - 1)];
      for (std::size_t j = 0; j < r.variables; ++j)
        label[j] = std::max(parent[j], m[j]);
    }
    strands[label][static_cast<std::size_t>(std::popcount(mask))].push_back(mask);
  }
  for (const auto& [degree, levels] : strands) {
    std::vector<std::size_t> ranks(n + 2);
    for (const auto& [i, source] : levels)
      if (i && levels.contains(i - 1)) ranks[i] = taylor_detail::rank(source, levels.at(i - 1), limits);
    for (const auto& [i, source] : levels) {
      const auto count = source.size() - ranks[i] - ranks[i + 1];
      if (!count) continue;
      result.by_multidegree[degree][i] = count;
      if (result.graded.degrees.size() <= i) result.graded.degrees.resize(i + 1);
      result.graded.degrees[i][total_degree(degree)] += count;
    }
  }
  return result;
}

} // namespace morphe::algebra::ideals
