#include "resolution_common.hpp"
#include <morphe/algebra/derived_intersection.hpp>

namespace {
bool inverse_maps(const FirstTorIntersection& result) {
  const auto a = result.first_tor.module(), b = result.intersection_mod_product.module();
  return same_morphism(a, a, module_compose(result.inverse, result.forward), a.identity()) &&
         same_morphism(b, b, module_compose(result.forward, result.inverse), b.identity());
}
} // namespace

int main() {
  Suite s;
  Ring r{3};
  auto x = Polynomial::variable(r, 0), y = Polynomial::variable(r, 1), z = Polynomial::variable(r, 2),
       one = Polynomial(r, 1);
  auto lines = first_tor_intersection(r, {x, y}, {x, z});
  const auto& h = lines.intersection_mod_product;
  s.require("two axes in affine three-space have one excess class",
            h.dimension_at(1) == 1 && h.dimension_at(2) == 0 && h.module().generators() == 1 && inverse_maps(lines));
  s.require("common equation survives", !zero_vector(h.class_of({x})));
  s.require("product equation dies", zero_vector(h.class_of({y * z})));
  s.require("nonintersection rejected", rejects([&] { h.class_of({y}); }));
  auto diag = first_tor_intersection(r, {x, y, z}, {x, y, z});
  s.require("self-intersection of origin gives cotangent space", diag.first_tor.dimension_at(1) == 3 &&
                                                                     diag.intersection_mod_product.dimension_at(1) == 3 &&
                                                                     inverse_maps(diag));
  auto conic = first_tor_intersection(r, {x * z - y * y}, {x - y, y - z});
  s.require("line on the quadratic cone", conic.first_tor.dimension_at(1) == 0 && conic.first_tor.dimension_at(20) == 1 &&
                                              !zero_vector(conic.intersection_mod_product.class_of({x * z - y * y})) &&
                                              inverse_maps(conic));
  auto symmetric = first_tor_intersection(r, {x - y, y - z}, {x * z - y * y}, {ModuleOrder::position_first});
  s.require("same geometric class when arguments swap",
            !zero_vector(symmetric.intersection_mod_product.class_of({x * z - y * y})) && inverse_maps(symmetric));
  auto trivial = first_tor_intersection(r, {one}, {x, y});
  s.require("unit ideal", trivial.first_tor.is_zero() && trivial.intersection_mod_product.is_zero());
  s.require("zero ideal", first_tor_intersection(r, {}, {x, y}).first_tor.is_zero());
  s.require("transverse intersection", first_tor_intersection(r, {x}, {y}).intersection_mod_product.is_zero());

  auto axes = intersection_euler(graded_quotient(r, {x, y}), graded_quotient(r, {x, z}));
  s.require("excess intersection correction", axes.lengths == std::vector<Z>{1, 1, 0} && axes.alternating_sum == 0);
  auto origin = graded_quotient(r, {x, y, z});
  auto self = intersection_euler(origin, origin);
  s.require("exterior powers cancel", self.lengths == std::vector<Z>{1, 3, 3, 1} && self.alternating_sum == 0);
  s.require("line meets transverse plane once",
            intersection_euler(graded_quotient(r, {x, y}), graded_quotient(r, {z})).alternating_sum == 1);
  s.require("thickened transverse axes",
            intersection_euler(graded_quotient(r, {x * x, y * y * y}), graded_quotient(r, {z * z})).alternating_sum == 12);
  s.require(
      "intersection length unaffected by shifts",
      intersection_euler(graded_quotient(r, {z * z}, -4), graded_quotient(r, {x * x, y * y * y}, 10)).alternating_sum ==
          12);
  s.require("positive-dimensional support rejected",
            rejects<std::domain_error>([&] { intersection_euler(graded_quotient(r, {x}), graded_quotient(r, {y})); }));
  s.require("empty intersection gives zero", intersection_euler(graded_quotient(r, {one}), origin).alternating_sum == 0);
  return s.done();
}
