// Comparison theorem for the graded free resolutions in graded_modules.hpp.
// Lift a degree-preserving morphism and witness uniqueness up to homotopy.
#pragma once

#include <morphe/algebra/graded_modules.hpp>

namespace morphe::algebra::ideals {

using Comparison = std::vector<ModuleMap>;         // component i takes source F_i to target F_i
using ComparisonHomotopy = std::vector<ModuleMap>; // component i raises homological degree by one

namespace graded_detail {
inline ModuleMap factor(const ModuleMap& d, const ModuleMap& x, ModuleOptions options) {
  if (d.columns.empty()) {
    require(std::all_of(x.columns.begin(), x.columns.end(), module_detail::zero),
            "comparison: nonzero image past last term");
    return empty(d.ring, 0, x.columns.size());
  }
  return lift(d, x, {d.ring, d.rows, {}}, options);
}
} // namespace graded_detail

inline Comparison lift_morphism(const GradedResolution& a, const GradedResolution& b, const ModuleMap& f,
                                ModuleOptions options = {}) {
  check_morphism(a.input(), b.input(), f, options);
  Comparison maps{module_compose(b.normalized().projection, module_compose(f, a.normalized().section))};
  for (std::size_t i = 1; i <= a.length(); ++i) {
    auto x = module_compose(maps.back(), a.differential(i));
    maps.push_back(graded_detail::factor(b.differential(i), x, options));
  }
  return maps;
}

inline bool verify_comparison(const GradedResolution& a, const GradedResolution& b, const ModuleMap& f,
                              const Comparison& maps, ModuleOptions options = {}) {
  try {
    if (maps.size() != a.length() + 1 || a.input().ring() != b.input().ring()) return false;
    for (std::size_t i = 0; i < maps.size(); ++i) {
      graded_detail::map_shape(maps[i], a.input().ring(), a.degrees(i), b.degrees(i));
      if (i && module_compose(b.differential(i), maps[i]) != module_compose(maps[i - 1], a.differential(i))) return false;
    }
    auto g = module_compose(b.normalized().section, module_compose(maps.front(), a.normalized().projection));
    return same_morphism(a.input(), b.input(), f, g, options);
  } catch (const std::invalid_argument&) {
    return false;
  }
}

// If u and v both lift f, solve d' h_i = u_i - v_i - h_{i-1} d_i.
// The residual lies in the image of d' by exactness (augmentation for i=0).
inline ComparisonHomotopy comparison_homotopy(const GradedResolution& a, const GradedResolution& b, const ModuleMap& f,
                                              const Comparison& u, const Comparison& v, ModuleOptions options = {}) {
  module_detail::require(verify_comparison(a, b, f, u, options) && verify_comparison(a, b, f, v, options),
                         "comparison: lifts must represent the same morphism");
  ComparisonHomotopy h;
  for (std::size_t i = 0; i < u.size(); ++i) {
    auto residual = graded_detail::difference(u[i], v[i]);
    if (i) residual = graded_detail::difference(std::move(residual), module_compose(h.back(), a.differential(i)));
    h.push_back(graded_detail::factor(b.differential(i + 1), residual, options));
  }
  return h;
}

inline bool verify_comparison_homotopy(const GradedResolution& a, const GradedResolution& b, const ModuleMap& f,
                                       const Comparison& u, const Comparison& v, const ComparisonHomotopy& h,
                                       ModuleOptions options = {}) {
  if (!verify_comparison(a, b, f, u, options) || !verify_comparison(a, b, f, v, options) || h.size() != u.size())
    return false;
  try {
    for (std::size_t i = 0; i < h.size(); ++i) {
      graded_detail::map_shape(h[i], a.input().ring(), a.degrees(i), b.degrees(i + 1));
      auto residual = graded_detail::difference(u[i], v[i]);
      if (i) residual = graded_detail::difference(std::move(residual), module_compose(h[i - 1], a.differential(i)));
      if (residual != module_compose(b.differential(i + 1), h[i])) return false;
    }
    return true;
  } catch (const std::invalid_argument&) {
    return false;
  }
}
} // namespace morphe::algebra::ideals
