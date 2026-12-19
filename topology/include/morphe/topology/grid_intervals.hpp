// Connected order-convex intervals, actual summands, and the generalized
// rank diagram on a two-dimensional grid. These are distinct quantities.
#pragma once

#include <morphe/topology/grid_morphisms.hpp>
#include <cstdint>

namespace morphe::topology::grid {

// Nonempty, strictly increasing row-major indices. In consecutive rows
// [a,b] and [c,d] of an interval, c <= a <= d <= b.
using Support = Column;

inline bool valid_support(std::size_t width, std::size_t height, const Support& s) {
  auto n = impl::z::grid_size(width,height);
  if (s.empty() || !impl::z::valid(s,n)) return false;
  std::size_t lo = s.front()%width;
  for (std::size_t i = 1; i < s.size(); ++i) {
    if (s[i]/width == s[i-1]/width) {
      if (s[i] != s[i-1]+1) return false;
      continue;
    }
    auto row = s[i]/width;
    if (row != s[i-1]/width + 1) return false;
    auto j = i;
    while (j+1 < s.size() && s[j+1]/width == row) ++j;
    auto next_lo = s[i]%width, next_hi = s[j]%width;
    if (!(next_lo <= lo && lo <= next_hi && next_hi <= s[i-1]%width)) return false;
    lo = next_lo;
  }
  return true;
}

inline GridModule interval(std::size_t width, std::size_t height, const Support& s, Limits limits = {}) {
  auto n = impl::z::grid_size(width,height);
  impl::room(0,n,limits.linear_size);
  impl::require(valid_support(width,height,s), "grid: interval must be connected and order-convex");
  GridModule a{width,height,Column(n),{},{}};
  for (auto i : s) a.dimensions[i] = 1;
  auto arrow = [&](auto i, auto j) {
    if (a.dimensions[i] && a.dimensions[j]) return impl::z::identity(1);
    return impl::zero_map(a.dimensions[i],a.dimensions[j]);
  };
  for (std::size_t i = 0; i < n; ++i) {
    if (i%width+1 < width) a.horizontal.push_back(arrow(i,i+1));
    if (i/width+1 < height) a.vertical.push_back(arrow(i,i+width));
  }
  return a;
}

inline bool is_interval(const GridModule& g) {
  zigzag::validate(g);
  Support s;
  for (std::size_t i = 0; i < g.dimensions.size(); ++i) {
    if (g.dimensions[i] > 1) return false;
    if (g.dimensions[i]) s.push_back(i);
  }
  if (!valid_support(g.width,g.height,s)) return false;
  bool valid = true;
  impl::arrows(g,[&](auto i, auto j, Grade, bool, const Map& f) {
    if (g.dimensions[i] && g.dimensions[j] && f.columns[0].empty()) valid = false;
  });
  return valid;
}

// Enumerate staircases by adjoining one row. Each interval has a unique
// predecessor after deleting its top row, except the single-row seeds.
inline std::vector<Support> intervals(std::size_t width, std::size_t height, Limits limits = {}) {
  impl::room(0,impl::z::grid_size(width,height),limits.linear_size);
  std::vector<Support> result;
  std::size_t storage = 0;
  auto extend = [&](Support prefix, std::size_t y, std::size_t lo, std::size_t hi) {
    impl::room(result.size(),1,limits.intervals);
    for (auto x = lo; x <= hi; ++x) prefix.push_back(y*width+x);
    impl::room(storage,prefix.size(),limits.basis_storage);
    storage += prefix.size();
    result.push_back(std::move(prefix));
  };
  for (std::size_t y = 0; y < height; ++y)
    for (std::size_t a = 0; a < width; ++a)
      for (std::size_t b = a; b < width; ++b) extend({},y,a,b);
  for (std::size_t i = 0; i < result.size(); ++i) {
    auto y = result[i].back()/width;
    if (y+1 == height) continue;
    auto b = result[i].back()%width, a = b;
    for (auto it = result[i].rbegin(); it != result[i].rend() && *it/width == y; ++it)
      a = *it%width;
    for (std::size_t c = 0; c <= a; ++c)
      for (auto d = a; d <= b; ++d) extend(result[i],y+1,c,d);
  }
  std::sort(result.begin(),result.end(),[](const Support& a, const Support& b) {
    return a.size() != b.size() ? a.size() > b.size() : a < b;
  });
  return result;
}

struct Copies {
  std::vector<Morphism> inclusions, retractions;
  std::size_t multiplicity() const { return inclusions.size(); }
};

namespace impl {
inline GridModule restriction(GridModule a, const GridModule& mask) {
  for (std::size_t i = 0; i < a.dimensions.size(); ++i)
    if (!mask.dimensions[i]) a.dimensions[i] = 0;
  std::size_t x = 0, y = 0;
  arrows(a,[&](auto i, auto j, Grade, bool horizontal, const Map&) {
    auto& f = horizontal ? a.horizontal[x++] : a.vertical[y++];
    if (!a.dimensions[i] || !a.dimensions[j]) f = zero_map(a.dimensions[i],a.dimensions[j]);
  });
  return a;
}

// A composite I -> M -> I is scalar, constant throughout the interval.
inline bool paired(const Morphism& section, const Morphism& dual, std::size_t i) {
  return !z::image(dual.at[i],section.at[i].columns[0]).empty();
}

inline Copies pairing(const GridModule& g, const GridModule& mask, std::size_t anchor, Limits limits) {
  const auto in = hom(mask,g,limits);
  if (in.empty()) return {};
  auto out = hom(g,mask,limits);
  product(in.size(),out.size(),limits.basis_storage);
  z::Echelon e(out.size());
  for (std::size_t j = 0; j < in.size(); ++j) {
    Column column, label{j};
    for (std::size_t i = 0; i < out.size(); ++i)
      if (paired(in[j],out[i],anchor)) column.push_back(i);
    e.insert(std::move(column),label);
  }
  Copies result;
  // Each pivot gives a split pair. Visit in ascending order so all later
  // retractions already annihilate the previous inclusions.
  for (std::size_t i = 0; i < out.size(); ++i) {
    if (e.value(i).empty()) continue;
    auto f = combination(in,e.label(i));
    for (std::size_t j = 0; j < result.multiplicity(); ++j)
      if (paired(f,result.retractions[j],anchor)) add(f,result.inclusions[j]);
    result.inclusions.push_back(std::move(f));
    result.retractions.push_back(std::move(out[i]));
  }
  return result;
}
} // namespace impl

// The number of split copies of this interval in the original module.
// Boundary arrows constrain both sections and retractions.
inline Copies split_copies(const GridModule& g, const Support& s, Limits limits = {}) {
  auto mask = interval(g.width,g.height,s,limits);
  return impl::pairing(g,mask,s.front(),limits);
}

// The rank of limit -> colimit over s. Restrict first, so boundary arrows
// impose no constraints. This can *exceed* the global multiplicity.
inline std::size_t generalized_rank(const GridModule& g, const Support& s, Limits limits = {}) {
  impl::size(g,limits);
  auto mask = interval(g.width,g.height,s,limits);
  auto local = impl::restriction(g,mask);
  return impl::pairing(local,mask,s.front(),limits).multiplicity();
}

struct Term {
  Support support;
  std::size_t rank;
  std::int64_t weight;       // signed Mobius inversion of the generalized rank
  std::size_t multiplicity;  // actual number of interval summands of this type
};

inline std::vector<Term> diagram(const GridModule& g, Limits limits = {}) {
  impl::size(g,limits);
  std::vector<Term> terms;
  for (auto& support : intervals(g.width,g.height,limits)) {
    if (std::any_of(support.begin(),support.end(),[&](auto i) { return !g.dimensions[i]; })) continue;
    auto rank = generalized_rank(g,support,limits);
    using Z = std::int64_t;
    constexpr auto low = std::numeric_limits<Z>::min(), high = std::numeric_limits<Z>::max();
    if (rank > std::size_t(high)) throw std::overflow_error("grid: signed rank overflow");
    auto weight = Z(rank);
    for (const auto& term : terms) {
      if (!term.weight || !std::includes(term.support.begin(),term.support.end(),support.begin(),support.end()))
        continue;
      if ((term.weight > 0 && weight < low + term.weight) || (term.weight < 0 && weight > high + term.weight))
        throw std::overflow_error("grid: signed weight overflow");
      weight -= term.weight;
    }
    const auto count = rank ? split_copies(g,support,limits).multiplicity() : 0;
    // Keep zero-rank rows as well when required for rank cancellation.
    if (rank || weight) terms.push_back({std::move(support),rank,weight,count});
  }
  return terms;
}
} // namespace morphe::topology::grid
