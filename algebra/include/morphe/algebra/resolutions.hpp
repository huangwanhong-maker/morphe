// Minimal standard-graded free resolutions of cokernels over Q[x_1,...,x_n].
// Matrices act on columns. Each free summand R(-j) has its generator in
// nonnegative internal degree j. See ../../../resolutions.md.
#pragma once

#include <morphe/algebra/graded.hpp>
#include <morphe/algebra/polynomial_modules.hpp>

#include <algorithm>
#include <cstddef>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

namespace morphe::algebra::ideals {

using Shifts = std::vector<std::size_t>;

struct FreeResolution {
  Ring ring{0};
  std::vector<Shifts> shifts;           // F_i = direct sum R(-j) for j in shifts[i]
  std::vector<ModuleMap> differentials; // entry i is F_{i+1} -> F_i
  ModuleMap projection, section;        // original generators <-> F_0, inducing inverse maps on cokernels
};

struct BettiTable {
  std::vector<std::map<std::size_t, std::size_t>> degrees; // [homological degree][internal degree]
  std::size_t at(std::size_t i, std::size_t j) const {
    if (i >= degrees.size()) return 0;
    const auto it = degrees[i].find(j);
    return it == degrees[i].end() ? 0 : it->second;
  }
  std::size_t rank(std::size_t i) const {
    std::size_t total = 0;
    if (i < degrees.size())
      for (const auto& [j, m] : degrees[i]) {
        if (m > std::numeric_limits<std::size_t>::max() - total) throw std::overflow_error("Betti rank overflow");
        total += m;
      }
    return total;
  }
  bool operator==(const BettiTable&) const = default;
};

struct GradedInvariants {
  BettiTable betti;
  std::optional<std::size_t> projective_dimension, regularity, depth;
  HilbertSeries hilbert;
};

namespace resolution_detail {
using module_detail::require;

inline ModuleMap identity(Ring r, std::size_t rank) {
  ModuleMap f{r, rank, {}};
  for (std::size_t j = 0; j < rank; ++j)
    f.columns.push_back(module_detail::unit(r, rank, j));
  return f;
}

inline std::optional<std::size_t> degree(const Polys& x, const Shifts& target) {
  require(x.size() == target.size(), "resolution: incompatible target shifts");
  std::optional<std::size_t> result;
  for (std::size_t j = 0; j < x.size(); ++j)
    for (const auto& [m, c] : x[j].terms()) {
      const auto d = total_degree(m);
      if (d > std::numeric_limits<std::size_t>::max() - target[j]) throw std::overflow_error("resolution: shift overflow");
      const auto shifted = d + target[j];
      require(!result || *result == shifted, "resolution: column is not homogeneous in the stated grading");
      result = shifted;
    }
  return result;
}

inline Shifts check_presentation(const ModuleMap& f, Shifts target) {
  module_detail::check(f);
  if (target.empty()) target.resize(f.rows, 0);
  require(f.rows == target.size(), "resolution: expected one shift per target generator");
  for (const auto& x : f.columns)
    degree(x, target);
  return target;
}

inline bool has_constant(const Polynomial& x) { return !x.is_zero() && total_degree(x.terms().begin()->first) == 0; }

inline void graded_map(const ModuleMap& f, Ring r, const Shifts& source, const Shifts& target, bool minimal) {
  module_detail::check(f);
  require(f.ring == r && f.rows == target.size() && f.columns.size() == source.size(),
          "resolution: unequal map dimensions or rings");
  for (std::size_t j = 0; j < source.size(); ++j) {
    const auto d = degree(f.columns[j], target);
    require(!d || *d == source[j], "resolution: wrong source degree");
    if (minimal) {
      require(d.has_value(), "resolution: zero column");
      for (const auto& p : f.columns[j])
        require(!has_constant(p), "resolution: constant differential entry");
    }
  }
}

// A homogeneous relation with a nonzero constant c in row i eliminates
// that target generator. Substitute its expression into all remaining
// relations and into the images of every original generator.
inline void eliminate_units(ModuleMap& f, FreeResolution& out) {
  std::size_t j = 0;
  while (j < f.columns.size()) {
    const auto& v = f.columns[j];
    const auto it = std::find_if(v.begin(), v.end(), has_constant);
    if (it == v.end()) {
      ++j;
      continue;
    }
    const auto i = static_cast<std::size_t>(it - v.begin());
    const Q reciprocal = Q(1) / it->leading().second;
    const auto substitute = [&](Polys& x) {
      if (!x[i].is_zero()) {
        const auto factor = reciprocal * x[i];
        for (std::size_t k = 0; k < f.rows; ++k)
          if (k != i && !v[k].is_zero()) x[k] = x[k] - factor * v[k];
      }
      x.erase(x.begin() + static_cast<std::ptrdiff_t>(i));
    };
    for (std::size_t k = 0; k < f.columns.size(); ++k)
      if (k != j) substitute(f.columns[k]);
    for (auto& x : out.projection.columns)
      substitute(x);
    f.columns.erase(f.columns.begin() + static_cast<std::ptrdiff_t>(j));
    --f.rows;
    --out.projection.rows;
    out.section.columns.erase(out.section.columns.begin() + static_cast<std::ptrdiff_t>(i));
    out.shifts.front().erase(out.shifts.front().begin() + static_cast<std::ptrdiff_t>(i));
    j = 0;
  }
}

// In increasing shifted degree, a column survives precisely if it is
// nonzero modulo the submodule already generated. Complete all new pairs
// before testing the next candidate. The actual differential retains the
// original homogeneous columns, without auxiliary Gröbner generators.
inline std::pair<ModuleMap, Shifts> minimal_generators(ModuleMap candidates, const Shifts& target, ModuleOptions options) {
  std::vector<std::pair<std::size_t, std::size_t>> sorted;
  for (std::size_t i = 0; i < candidates.columns.size(); ++i)
    if (auto d = degree(candidates.columns[i], target)) sorted.emplace_back(*d, i);
  std::sort(sorted.begin(), sorted.end());
  const auto r = candidates.ring;
  ModuleMap kept{r, candidates.rows, {}};
  Shifts shifts;
  module_detail::Builder test(r, candidates.rows, 0, options);
  for (const auto& [d, i] : sorted) {
    const auto first = test.basis.elements.columns.size();
    if (!test.insert(candidates.columns[i], {})) continue;
    test.complete(first);
    kept.columns.push_back(std::move(candidates.columns[i]));
    shifts.push_back(d);
  }
  return {std::move(kept), std::move(shifts)};
}

inline void check_structure(const FreeResolution& r) {
  require(!r.shifts.empty() && r.shifts.size() - 1 == r.differentials.size() && r.differentials.size() <= r.ring.variables,
          "resolution: invalid length");
  for (std::size_t i = 0; i < r.differentials.size(); ++i) {
    require(!r.shifts[i + 1].empty(), "resolution: trailing or interior empty term");
    graded_map(r.differentials[i], r.ring, r.shifts[i + 1], r.shifts[i], true);
  }
}

inline bool belongs(const ModuleMap& x, const ModuleBasis& b) {
  for (const auto& v : x.columns)
    if (!module_detail::zero(b.reduce(v).remainder)) return false;
  return true;
}

inline ModuleMap minus_identity(ModuleMap f) {
  require(f.rows == f.columns.size(), "resolution: expected endomorphism");
  for (std::size_t j = 0; j < f.rows; ++j)
    f.columns[j][j] = f.columns[j][j] - Polynomial(f.ring, 1);
  return f;
}
} // namespace resolution_detail

inline ModuleMap ideal_presentation(Ring r, const Polys& generators) {
  ModuleMap f{r, 1, {}};
  for (const auto& p : generators)
    f.columns.push_back({p});
  module_detail::check(f);
  return f;
}

inline FreeResolution minimal_resolution(ModuleMap presentation, Shifts target = {}, ModuleOptions options = {}) {
  using namespace resolution_detail;
  module_detail::check(options.order);
  target = check_presentation(presentation, std::move(target));
  const auto r = presentation.ring;
  auto id = identity(r, presentation.rows);
  FreeResolution result{r, {std::move(target)}, {}, id, id};
  eliminate_units(presentation, result);
  auto candidates = std::move(presentation);
  while (!candidates.columns.empty()) {
    auto [f, shifts] = minimal_generators(std::move(candidates), result.shifts.back(), options);
    if (shifts.empty()) break;
    if (result.differentials.size() >= r.variables)
      throw std::logic_error("resolution: minimal length exceeds Hilbert syzygy bound");
    graded_map(f, r, shifts, result.shifts.back(), true);
    candidates = module_syzygies(f, options);
    result.differentials.push_back(std::move(f));
    result.shifts.push_back(std::move(shifts));
  }
  return result;
}

inline FreeResolution quotient_resolution(Ring r, const Polys& generators, ModuleOptions options = {}) {
  return minimal_resolution(ideal_presentation(r, generators), {}, options);
}

// Check the augmentation isomorphism on cokernels, every degree and
// composition, and that the full computed kernel of each differential
// reduces to zero modulo the image of the next differential.
inline bool verify_resolution(const FreeResolution& r, const ModuleMap& presentation, Shifts target = {},
                              ModuleOptions options = {}) {
  using namespace resolution_detail;
  try {
    target = check_presentation(presentation, std::move(target));
    check_structure(r);
    if (r.ring != presentation.ring) return false;
    const auto& initial = r.shifts.front();
    graded_map(r.projection, r.ring, target, initial, false);
    graded_map(r.section, r.ring, initial, target, false);
    const ModuleMap empty{r.ring, initial.size(), {}};
    const auto& first = r.differentials.empty() ? empty : r.differentials.front();
    const auto input = module_groebner(presentation, options);
    auto current = module_groebner(first, options);
    if (!belongs(module_compose(r.projection, presentation), current) ||
        !belongs(module_compose(r.section, first), input) ||
        !belongs(minus_identity(module_compose(r.projection, r.section)), current) ||
        !belongs(minus_identity(module_compose(r.section, r.projection)), input))
      return false;
    for (std::size_t i = 0; i < r.differentials.size(); ++i) {
      const auto& d = r.differentials[i];
      const ModuleMap end{r.ring, d.columns.size(), {}};
      const auto& next = i + 1 < r.differentials.size() ? r.differentials[i + 1] : end;
      for (const auto& v : module_compose(d, next).columns)
        if (!module_detail::zero(v)) return false;
      const auto kernel = module_detail::kernel(d, current, options);
      current = module_groebner(next, options);
      if (!belongs(kernel, current)) return false;
    }
    return true;
  } catch (const std::invalid_argument&) {
    return false;
  }
}

// Invariants of a minimal resolution. Call verify_resolution before using
// data supplied by another implementation. Empty F_0 denotes the zero module.
inline GradedInvariants graded_invariants(const FreeResolution& r, std::size_t max_degree = 100000) {
  resolution_detail::check_structure(r);
  GradedInvariants result;
  if (r.shifts.front().empty()) return result;
  const auto length = r.differentials.size();
  result.projective_dimension = length;
  result.depth = r.ring.variables - length;
  result.regularity = 0;
  auto& p = result.hilbert.numerator;
  for (std::size_t i = 0; i < r.shifts.size(); ++i) {
    auto& row = result.betti.degrees.emplace_back();
    for (auto j : r.shifts[i]) {
      module_detail::require(j >= i, "resolution: invalid minimal shift");
      if (j > max_degree || j >= p.max_size()) throw std::length_error("resolution: Hilbert numerator degree limit");
      if (p.size() <= j) p.resize(j + 1);
      ++row[j];
      p[j] += i % 2 ? -1 : 1;
      result.regularity = std::max(*result.regularity, j - i);
    }
  }
  while (!p.empty() && p.back().is_zero())
    p.pop_back();
  module_detail::require(!p.empty(), "resolution: vanishing Hilbert numerator for a nonzero module");
  std::size_t dimension = r.ring.variables;
  while (dimension && std::accumulate(p.begin(), p.end(), Z(0)).is_zero()) {
    std::partial_sum(p.begin(), p.end(), p.begin());
    p.pop_back();
    --dimension;
  }
  result.hilbert.dimension = dimension;
  return result;
}

} // namespace morphe::algebra::ideals
