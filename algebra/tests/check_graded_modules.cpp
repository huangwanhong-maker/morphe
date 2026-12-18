#include "resolution_common.hpp"
#include <morphe/algebra/comparison.hpp>

namespace {
void signed_degrees(Suite& s) {
  Ring r{2};
  auto x = Polynomial::variable(r, 0), y = Polynomial::variable(r, 1), o = Polynomial(r), one = Polynomial(r, 1);
  GradedModule mixed({r, 2, {{x * x, one}, {y, o}}}, {-3, -1});
  GradedResolution a(mixed);
  s.require("restore negative degrees after cancellation",
            a.offset() == -3 && a.degrees(0) == Degrees{-3} && a.degrees(1) == Degrees{-2});
  s.require("translated certificate", verify_resolution(a.normalized(), mixed.relations(), {0, 2}));
  s.require("lift eliminated generator", a.normalized().projection.columns[1] == Polys{o - x * x});
  s.require("Hilbert function at signed internal degree",
            a.dimension_at(-4) == 0 && a.dimension_at(-3) == 1 && a.dimension_at(30) == 1);
  s.require("zero-padded resolution", a.rank(2) == 0 && a.degrees(2).empty() && a.differential(2) == ModuleMap{r, 1, {}});
  s.require("zero outgoing from F0", a.differential(0) == ModuleMap{r, 0, {{}}});
  auto zero = GradedResolution(graded_quotient(r, {one}, -3));
  s.require("unit ideal has zero minimal module", zero.minimal() == graded_free(r, {}) && zero.dimension_at(3) == 0);

  auto sub = graded_quotient(r, {x}, 1), middle = graded_quotient(r, {x * x}), quotient = graded_quotient(r, {x});
  ModuleMap f{r, 1, {{x}}}, g{r, 1, {{one}}}, z{r, 1, {{o}}};
  s.require("multiplication by x identifies kernel modulo x squared", exact_at(sub, middle, quotient, f, g));
  s.require("vanishing composition can miss exactness", !exact_at(sub, middle, quotient, z, g));
  s.require("reject nonzero composition in exactness", !exact_at(middle, middle, quotient, g, g));
  s.require("same morphism modulo quotient relations", same_morphism(sub, quotient, f, z));
  s.require("distinct morphisms modulo target relations", !same_morphism(sub, middle, f, z));
  s.require("reject non-descending map", rejects([&] { check_morphism(quotient, middle, g); }));
  s.require("reject change of degree", rejects([&] { check_morphism(sub, middle, g); }));
  s.require("reject inhomogeneous polynomial relation", rejects([&] { graded_quotient(r, {x + y * y}); }));
  s.require("reject incompatible generator shifts", rejects([&] { GradedModule({r, 2, {{x, y}}}, {1, 2}); }));
  s.require("reject bad degree vector length", rejects([&] { GradedModule({r, 2, {}}, {1}); }));
  s.require("reject vector with foreign ring", rejects([&] { graded_quotient(r, {Polynomial({1}, 1)}); }));
  constexpr auto lo = std::numeric_limits<Degree>::min(), hi = std::numeric_limits<Degree>::max();
  s.require("reject overflow adding monomial degree", rejects<std::overflow_error>([&] { graded_quotient(r, {x}, hi); }));
  s.require("reject excessive shift span",
            rejects<std::overflow_error>([&] { GradedResolution(graded_free(r, {lo, hi})); }));
}

void subquotients(Suite& s) {
  Ring r{2};
  auto x = Polynomial::variable(r, 0), y = Polynomial::variable(r, 1), o = Polynomial(r), one = Polynomial(r, 1);
  auto ambient = graded_quotient(r, {x * x}, -2);
  ModuleMap cycles{r, 1, {{x}, {x * x}, {x * y}}}, boundaries{r, 1, {{x * y}}};
  GradedSubquotient h(ambient, cycles, boundaries);
  s.require("cycles and ambient relations",
            h.module().degrees() == Degrees{-1} && h.dimension_at(-1) == 1 && h.dimension_at(0) == 0);
  s.require("cycle coordinates survive introduced relations", h.class_of({x + x * x * y}) == Polys{one});
  s.require("class representative returns same class", h.class_of(module_image(h.representatives(), {one})) == Polys{one});
  s.require("ambient relation is zero class", zero_vector(h.class_of({x * x})));
  s.require("nonboundary has no filling", !h.filling({x}));
  auto v = Polys{x * y * y + x * x};
  auto cert = h.filling(v);
  s.require("filling uses boundary and ambient relation", cert && module_image({r, 1, {{x * y}, {x * x}}}, *cert) == v);
  s.require("reject noncycle in class map", rejects([&] { h.class_of({y}); }));
  s.require("reject noncycle among boundaries", rejects([&] { GradedSubquotient(ambient, cycles, {r, 1, {{y}}}); }));
  s.require("reject cycles missing ambient relation",
            rejects([&] { GradedSubquotient(ambient, {r, 1, {{y}}}, {r, 1, {}}); }));
  s.require("wrong cycle dimension", rejects([&] { h.classes_of({r, 2, {}}); }));
  auto free = graded_free(r, {0});
  GradedSubquotient maximal(free, {r, 1, {{x}, {y}}}, {r, 1, {}});
  s.require("syzygies inside cycle module are retained", maximal.module().generators() == 2 &&
                                                             maximal.module().relations().columns.size() == 1 &&
                                                             maximal.dimension_at(2) == 3);
  s.require("relation among representatives",
            zero_map(module_compose(maximal.representatives(), maximal.module().relations())));
  GradedSubquotient empty(ambient, cycles, cycles);
  s.require("all cycles removed by units", empty.is_zero() && empty.class_of({x}).empty() && empty.filling({x}));
  s.require("respect module completion budget", rejects<std::length_error>([&] {
              GradedSubquotient(free, {r, 1, {{x}, {y}}}, {r, 1, {}}, {ModuleOrder::term_first, 1});
            }));
}

void comparisons(Suite& s) {
  Ring r{3};
  auto x = Polynomial::variable(r, 0), y = Polynomial::variable(r, 1), z = Polynomial::variable(r, 2), o = Polynomial(r),
       one = Polynomial(r, 1);
  GradedResolution a(graded_quotient(r, {x, y, z}, 1)), b(graded_quotient(r, {x, y, z}));
  ModuleMap zero{r, 1, {{o}}}, mul{r, 1, {{x}}};
  auto u = lift_morphism(a, b, zero);
  auto v = lift_morphism(a, b, mul);
  auto scalar = u;
  for (auto& d : scalar)
    for (std::size_t i = 0; i < d.rows; ++i)
      d.columns[i][i] = x;
  s.require("scalar comparison on Koszul resolution", verify_comparison(a, b, zero, scalar));
  s.require("distinct lifts of zero", u != v && verify_comparison(a, b, zero, v) && verify_comparison(a, b, mul, u));
  auto h = comparison_homotopy(a, b, zero, u, scalar);
  s.require("Koszul nullhomotopy in every degree",
            h.size() == 4 && !zero_map(h[0]) && verify_comparison_homotopy(a, b, mul, u, scalar, h));
  h.front().columns[0][0] = h.front().columns[0][0] + one;
  s.require("tampered homotopy rejected", !verify_comparison_homotopy(a, b, zero, u, scalar, h));
  scalar[2].columns[0][0] = o;
  s.require("tampered comparison rejected", !verify_comparison(a, b, zero, scalar));
  s.require("homotopy refuses invalid lift", rejects([&] { comparison_homotopy(a, b, zero, u, scalar); }));
  u.pop_back();
  s.require("truncated lift rejected", !verify_comparison(a, b, zero, u));
  auto c = GradedResolution(graded_quotient(r, {x}));
  auto to = lift_morphism(c, b, b.input().identity());
  s.require("comparison into longer resolution", verify_comparison(c, b, b.input().identity(), to));
  auto shorter = lift_morphism(a, c, zero);
  s.require("comparison into shorter resolution", shorter[2].rows == 0 && verify_comparison(a, c, zero, shorter));
  auto e = GradedResolution(GradedModule({r, 2, {{x, one}, {y, o}}}, {0, 1}));
  auto self = lift_morphism(e, e, e.input().identity());
  s.require("comparison with changed minimal basis",
            self[0] == e.minimal().identity() && verify_comparison(e, e, e.input().identity(), self));
  s.require("reject wrong augmentation despite chain map", !verify_comparison(e, e, {r, 2, {{o, o}, {o, o}}}, self));
}
} // namespace

int main() {
  Suite s;
  signed_degrees(s);
  subquotients(s);
  comparisons(s);
  return s.done();
}
