// Intersections over a standard graded polynomial ring over Q.
// See derived.md for the geometric hypotheses of the Tor formula.
#pragma once

#include <morphe/algebra/derived.hpp>

namespace morphe::algebra::ideals {

struct FirstTorIntersection {
  GradedSubquotient first_tor;
  GradedSubquotient intersection_mod_product;
  ModuleMap forward, inverse;
};

// Tor_1(R/I,R/J) = (I intersect J)/(I J). A cycle represented by
// a in F_1 maps to d_1(a) in I intersect J. Lifts differ by syzygies.
inline FirstTorIntersection first_tor_intersection(Ring r, const Polys& i, const Polys& j, ModuleOptions options = {}) {
  DerivedComplex tensor(Derived::tor, graded_quotient(r, i), graded_quotient(r, j), options);
  auto t = tensor.at(1);
  const auto& res = tensor.first();
  auto image = module_compose(res.normalized().section, res.differential(1));
  auto common = module_intersection(ideal_presentation(r, i), ideal_presentation(r, j), options);
  ModuleMap product{r, 1, {}};
  for (const auto& a : i)
    for (const auto& b : j)
      if (!a.is_zero() && !b.is_zero()) product.columns.push_back({a * b});
  GradedSubquotient excess(graded_free(r, {0}), common.elements, product, options);
  auto f = excess.classes_of(module_compose(image, t.representatives()));
  auto lifts = graded_detail::lift(image, excess.representatives(), {r, 1, {}}, options);
  auto g = t.classes_of(lifts);
  const auto source = t.module(), target = excess.module();
  check_morphism(source, target, f, options);
  check_morphism(target, source, g, options);
  if (!same_morphism(source, source, module_compose(g, f), source.identity(), options) ||
      !same_morphism(target, target, module_compose(f, g), target.identity(), options))
    throw std::logic_error("Tor intersection: invalid comparison");
  return {std::move(t), std::move(excess), std::move(f), std::move(g)};
}

struct IntersectionEuler {
  std::vector<Z> lengths;
  Z alternating_sum = 0;
};

// Only for tensor homology supported at the homogeneous origin or empty.
// Finite-dimensional graded modules here have length equal to Q-dimension.
inline IntersectionEuler intersection_euler(GradedModule m, GradedModule n, ModuleOptions options = {},
                                            std::size_t max_degree = 100000) {
  DerivedComplex d(Derived::tor, std::move(m), std::move(n), options);
  IntersectionEuler result;
  for (std::size_t i = 0; i <= d.length(); ++i) {
    auto h = d.at(i);
    auto series = graded_invariants(h.resolution().normalized(), max_degree).hilbert;
    if (series.dimension && *series.dimension != 0)
      throw std::domain_error("Tor formula: homology must have finite length");
    result.lengths.push_back(series.multiplicity());
    result.alternating_sum += i % 2 ? -result.lengths.back() : result.lengths.back();
  }
  return result;
}

} // namespace morphe::algebra::ideals
