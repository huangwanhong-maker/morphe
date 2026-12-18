// Mod-2 cup-i operations and persistence of the image of Sq^k.
// The operations are evaluated on the original ordered simplices.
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

namespace morphe::topology {

// On an (a+b-i)-simplex choose the i+1 vertices common to both faces.
// Other vertices go to alternating factors, starting on the left.
// This is the complement form of Medina-Mardones (2023), Definition 7.
inline Cochain cup_i_mod2(const SimplicialComplex& k, std::size_t a, const Cochain& x,
                           std::size_t b, const Cochain& y, std::size_t i) {
  if (a > std::numeric_limits<std::size_t>::max()-b || i > a+b ||
      x.size() != k.count(a) || y.size() != k.count(b))
    throw std::invalid_argument("invalid cup-i degrees or cochain sizes");
  const auto n = a+b-i;
  Cochain answer = zero_cochain(k,n);
  if (answer.empty() || i > std::min(a,b)) return answer;
  const auto left = cochain_mod(x,2), right = cochain_mod(y,2);
  if (!i) return cochain_mod(cup_product(k,a,left,b,right),2);
  std::vector<unsigned char> common(n+1);
  std::fill(common.begin() + static_cast<std::ptrdiff_t>(n-i),common.end(),1);
  Simplex first, second;
  do {
    // Match the bidegree before looking up any faces.
    std::size_t count = 0;
    bool take_first = true;
    for (auto shared : common) {
      count += shared || take_first;
      if (shared) take_first = !take_first;
    }
    if (count != a+1) continue;
    for (std::size_t j = 0; j < answer.size(); ++j) {
      const auto& simplex = k.simplices[n][j];
      if (simplex.size() != n+1) throw std::invalid_argument("malformed simplex");
      first.clear();
      second.clear();
      take_first = true;
      for (std::size_t t = 0; t <= n; ++t) {
        if (common[t] || take_first) first.push_back(simplex[t]);
        if (common[t] || !take_first) second.push_back(simplex[t]);
        if (common[t]) take_first = !take_first;
      }
      if (!left.at(k.find(first)).is_zero() && !right.at(k.find(second)).is_zero())
        answer[j] = answer[j].is_zero() ? 1 : 0;
    }
  } while (std::next_permutation(common.begin(),common.end()));
  return answer;
}

// Return a representative, not a choice of basis in cohomology.
inline Cochain steenrod_square(const SimplicialComplex& k, std::size_t degree,
                               const Cochain& cocycle, std::size_t square) {
  if (degree > k.dimension() || square > std::numeric_limits<std::size_t>::max()-degree ||
      !is_cocycle(k,degree,cocycle,2))
    throw std::invalid_argument("expected a mod-2 cocycle in a degree of this complex");
  if (square > degree) return zero_cochain(k,degree+square);
  return cup_i_mod2(k,degree,cocycle,degree,cocycle,degree-square);
}

struct ImageInterval {
  std::size_t birth;
  std::optional<std::size_t> death;
  std::size_t multiplicity;
  friend bool operator==(const ImageInterval&, const ImageInterval&) = default;
};

struct SteenrodPersistence {
  std::size_t degree, square;
  std::vector<std::size_t> stages;
  // ranks[i][j] for i <= j is the rank of the image restriction K_j -> K_i.
  std::vector<std::vector<std::size_t>> ranks;
  std::vector<ImageInterval> intervals;

  std::size_t rank_at(std::size_t earlier, std::size_t later) const {
    if (later < earlier) throw std::invalid_argument("expected increasing stages");
    std::size_t result = 0;
    for (const auto& bar : intervals)
      if (bar.birth <= earlier && (!bar.death || later < *bar.death)) result += bar.multiplicity;
    return result;
  }
};

namespace steenrod_detail {
using Bits = std::vector<std::uint8_t>;
inline bool active(const PersistenceInterval& bar, std::size_t stage) {
  return bar.birth <= stage && (!bar.death || stage < *bar.death);
}

// Restrict the squared source cochains of K_later by pairing them with
// cycles alive at K_earlier. Rows and columns may change simultaneously.
inline std::size_t rank(const std::vector<Bits>& matrix,
                        const std::vector<const CertifiedInterval*>& source,
                        const std::vector<const CertifiedInterval*>& target,
                        std::size_t earlier, std::size_t later) {
  std::vector<Bits> pivot(target.size());
  std::size_t dimension = 0;
  for (std::size_t s = 0; s < source.size(); ++s) {
    if (!active(source[s]->interval,later)) continue;
    auto row = matrix[s];
    for (std::size_t t = 0; t < target.size(); ++t) {
      if (!row[t] || !active(target[t]->interval,earlier)) continue;
      if (pivot[t].empty()) {
        pivot[t] = std::move(row);
        ++dimension;
        break;
      }
      for (std::size_t j = t; j < row.size(); ++j) row[j] ^= pivot[t][j];
    }
  }
  return dimension;
}
}  // namespace steenrod_detail

// Persistence of im(Sq^square: H^degree -> H^{degree+square}) on sublevels.
// Finite-type inverse systems use the same [birth,death) support convention
// as the primal homology barcode. Image coordinates depend on each stage.
inline SteenrodPersistence steenrod_persistence(const SimplicialComplex& k, const Filtration& f,
                                               std::size_t degree, std::size_t square) {
  if (degree > k.dimension() || square > std::numeric_limits<std::size_t>::max()-degree)
    throw std::invalid_argument("invalid Steenrod degree");
  const auto m = filtered_morse(k,f);
  SteenrodPersistence output{degree,square,{},{},{}};
  if (square > degree || degree+square > k.dimension()) return output;
  const auto persistence = morse_persistence(m,2);
  std::vector<const CertifiedInterval*> source, target;
  auto& stages = output.stages;
  for (const auto& bar : persistence.classes) {
    const auto d = bar.interval.dimension;
    if (d != degree && d != degree+square) continue;
    if (d == degree) source.push_back(&bar);
    if (d == degree+square) target.push_back(&bar);
    stages.push_back(bar.interval.birth);
    if (bar.interval.death) stages.push_back(*bar.interval.death);
  }
  std::sort(stages.begin(),stages.end());
  stages.erase(std::unique(stages.begin(),stages.end()),stages.end());
  // A finite-bar dual need not be closed on the final complex. Its
  // restriction is closed whenever that bar is active. Naturality lets us
  // evaluate this cochain formula once, on the unreduced complex.
  std::vector<steenrod_detail::Bits> pairing;
  for (const auto* bar : source) {
    auto x = zero_cochain(k,degree);
    for (const auto& e : bar->cocycle) x[e.index] = e.value;
    const auto sq = cup_i_mod2(k,degree,x,degree,x,degree-square);
    auto& row = pairing.emplace_back();
    for (const auto* y : target) {
      std::uint8_t value = 0;
      for (const auto& e : y->cycle) value ^= !sq[e.index].is_zero();
      row.push_back(value);
    }
  }
  const auto n = stages.size();
  auto& r = output.ranks;
  r.assign(n,std::vector<std::size_t>(n));
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = i; j < n; ++j)
      r[i][j] = steenrod_detail::rank(pairing,source,target,stages[i],stages[j]);
  // Invert the rank invariant. New classes at i still alive at j, less
  // those that also make it to the next stage, give [i,j+1).
  for (std::size_t i = 0; i < n; ++i) {
    const auto starts = [&](std::size_t j) {
      const auto previous = i ? r[i-1][j] : 0;
      if (r[i][j] < previous) throw std::logic_error("inconsistent image ranks");
      return r[i][j] - previous;
    };
    for (std::size_t j = i; j < n; ++j) {
      const auto here = starts(j), next = j+1 < n ? starts(j+1) : 0;
      if (here < next) throw std::logic_error("inconsistent image interval multiplicity");
      if (here != next) {
        std::optional<std::size_t> death;
        if (j+1 < n) death = stages[j+1];
        output.intervals.push_back({stages[i],death,here-next});
      }
    }
  }
  return output;
}

// Kühnel's triangulation from twelve representatives under cyclic row
// translation of the 3x3 vertex array. Schwartz (2022), section 4.
inline SimplicialComplex complex_projective_plane_9() {
  std::vector<Simplex> facets;
  for (int code : {15289,12389,13689,45289,42389,43689,14256,14356,14259,14368,14726,14768}) {
    Simplex s;
    for (;code;code /= 10) s.push_back(static_cast<std::size_t>(code%10 - 1));
    for (int shift = 0; shift < 3; ++shift) {
      facets.push_back(s);
      for (auto& v : s) v = (v+3)%9;
    }
  }
  return SimplicialComplex::from_facets(std::move(facets),9,"9-vertex complex projective plane");
}
}  // namespace morphe::topology
