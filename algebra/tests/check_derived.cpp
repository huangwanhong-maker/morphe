#include "resolution_common.hpp"
#include <morphe/algebra/derived.hpp>
#include <array>
#include <limits>

namespace {
void formulas(Suite& s) {
  Ring r{3};
  auto x = Polynomial::variable(r, 0), y = Polynomial::variable(r, 1), z = Polynomial::variable(r, 2);
  auto k = graded_quotient(r, {x, y, z}), free = graded_free(r, {0});
  std::array<std::size_t, 4> ranks{1, 3, 3, 1};
  bool tensor = true, dual = true, differentials = true;
  DerivedComplex t(Derived::tor, k, k), e(Derived::ext, k, k);
  for (std::size_t i = 0; i <= 3; ++i) {
    auto h = t.at(i), g = e.at(i);
    auto j = static_cast<Degree>(i);
    tensor &=
        h.module().degrees() == Degrees(ranks[i], j) && h.dimension_at(j) == Z(ranks[i]) && h.dimension_at(j + 1) == 0;
    dual &=
        g.module().degrees() == Degrees(ranks[i], -j) && g.dimension_at(-j) == Z(ranks[i]) && g.dimension_at(1 - j) == 0;
    if (i)
      differentials &= zero_map(module_compose(t.differential(i - 1), t.differential(i))) &&
                       zero_map(module_compose(e.differential(i), e.differential(i - 1)));
  }
  s.require("residue field Tor is exterior with positive degrees", tensor);
  s.require("residue field Ext is exterior with negative degrees", dual);
  s.require("tensor and Hom compositions vanish", differentials);
  s.require("regular ring top Ext", ext(3, k, free).dimension_at(-3) == 1);
  s.require("regular ring lower Ext vanishes",
            ext(0, k, free).is_zero() && ext(1, k, free).is_zero() && ext(2, k, free).is_zero());
  s.require("free second argument kills positive Tor", tor(1, k, free).is_zero() && tor(3, k, free).is_zero());
  s.require("free first argument kills positive Ext", ext(1, free, k).is_zero());
  auto zero = graded_quotient(r, {Polynomial(r, 1)});
  s.require("zero on either side", tor(0, zero, k).is_zero() && tor(0, k, zero).is_zero() && ext(0, k, zero).is_zero() &&
                                       ext(0, zero, k).is_zero());
  s.require("indices past the resolution",
            t.at(4).is_zero() && e.at(5).is_zero() && e.at(std::numeric_limits<std::size_t>::max()).is_zero());
  auto a = graded_quotient(r, {x * x}, -3);
  auto b = graded_quotient(r, {x * x * x}, 2);
  auto u = tor(1, a, b), v = ext(0, a, b), w = ext(1, a, b);
  // In R/(x^3), ann(x^2)=(x), with annihilator (x^2).
  s.require("principal Tor annihilator", u.module().degrees() == Degrees{2} && u.dimension_at(4) == 5);
  s.require("principal Hom annihilator", v.module().degrees() == Degrees{6} && v.dimension_at(8) == 5);
  s.require("principal Ext quotient", w.module().degrees() == Degrees{3} && w.dimension_at(5) == 5);
  s.require("principal cycle represented by x", u.representatives().columns == std::vector<Polys>{{x}});
  s.require("cycle vanishes by coefficient relation", zero_vector(u.class_of({x * x * x})));
  s.require("noncycle rejected", rejects([&] { u.class_of({Polynomial(r, 1)}); }));
  s.require("principal class killed by x squared",
            zero_vector(u.class_of({x * x * x})) && !zero_vector(u.class_of({x * x})));
  s.require("Hilbert function of positive dimensional quotient", u.dimension_at(102) == 201);
  auto a1 = graded_quotient(r, {x}), b1 = graded_quotient(r, {y});
  s.require("transverse hypersurfaces", tor(1, a1, b1).is_zero() && tor(0, a1, b1).dimension_at(20) == 1);
  s.require("self-intersection has excess Tor", tor(1, a1, a1).dimension_at(20) == 20);
  auto shifted = tor(0, graded_free(r, {-3, 2}), graded_free(r, {4, -2}));
  s.require("free tensor shifts", shifted.module().degrees() == Degrees{1, -5, 6, 0});
  s.require("free internal Hom shifts",
            ext(0, graded_free(r, {-3, 2}), graded_free(r, {4, -2})).module().degrees() == Degrees{7, 1, 2, -4});
  auto field = graded_free({0}, {-2, 1});
  s.require("zero variables give ordinary vector spaces",
            tor(0, field, field).dimension_at(-1) == 2 && ext(0, field, field).dimension_at(0) == 2);
}

void functoriality(Suite& s) {
  Ring r{2};
  auto x = Polynomial::variable(r, 0), y = Polynomial::variable(r, 1), one = Polynomial(r, 1), o = Polynomial(r);
  auto a = graded_quotient(r, {x * x * x}), b = graded_quotient(r, {x * x}), c = graded_quotient(r, {x});
  auto quotient = c.identity();
  bool composition = true, identity = true;
  for (auto op : {Derived::tor, Derived::ext}) {
    auto direction = op == Derived::tor;
    DerivedComplex d(op, direction ? a : c, a), e(op, b, b), f(op, direction ? c : a, c);
    for (std::size_t i = 0; i <= 2; ++i) {
      auto u = derived_map(d, e, i, quotient, quotient), v = derived_map(e, f, i, quotient, quotient);
      auto w = derived_map(d, f, i, quotient, quotient);
      composition &= same_morphism(w.source, w.target, w.matrix, module_compose(v.matrix, u.matrix));
      auto id = derived_map(d, d, i, d.first().input().identity(), d.second().identity());
      identity &= same_morphism(id.source, id.target, id.source.identity(), id.matrix);
    }
  }
  s.require("composition in both arguments including variance", composition);
  s.require("identity on all derived modules", identity);
  DerivedComplex t(Derived::tor, b, b), t2(Derived::tor, c, b);
  auto f = derived_map(t, t2, 1, quotient, b.identity());
  s.require("quotient induces nonzero Tor of degree one", f.apply({one}) == Polys{one});
  s.require("Tor map has a kernel", zero_vector(f.apply({x})));
  DerivedComplex e(Derived::ext, c, b), e2(Derived::ext, b, b);
  auto g = derived_map(e, e2, 1, quotient, b.identity());
  s.require("contravariant pullback in Ext is multiplication by x", g.apply({one}) == Polys{x});
  s.require("Ext pullback respects the source relation", zero_vector(g.apply({x})));
  auto left = graded_quotient(r, {x, y}, 1), right = graded_quotient(r, {x, y});
  DerivedComplex src(Derived::tor, left, a), dst(Derived::tor, right, a);
  ModuleMap zero{r, 1, {{o}}}, mul{r, 1, {{x}}};
  auto h = lift_morphism(src.first(), dst.first(), mul);
  bool independent = true;
  for (std::size_t i = 0; i <= 2; ++i) {
    auto m = induced_from_lift(src, dst, i, zero, a.identity(), h);
    independent &= zero_map(m.matrix);
  }
  s.require("nullhomotopic comparison induces zero", independent);
  h[1].columns[0][0] = one;
  s.require("reject tampered comparison map", rejects([&] { induced_from_lift(src, dst, 0, zero, a.identity(), h); }));
  s.require("reject mixing Tor and Ext", rejects([&] { derived_map(t, e, 0, quotient, quotient); }));
  s.require("Ext rejects wrong first-slot direction", rejects([&] { derived_map(e2, e, 1, quotient, b.identity()); }));
  s.require("reject mismatched rings", rejects([&] { tor(0, c, graded_free({1}, {0})); }));
  s.require("reject generator degree sum overflow", rejects<std::overflow_error>([&] {
              tor(0, graded_free(r, {std::numeric_limits<Degree>::max()}), graded_free(r, {1}));
            }));
  s.require("reject generator degree difference overflow", rejects<std::overflow_error>([&] {
              ext(0, graded_free(r, {std::numeric_limits<Degree>::min()}), graded_free(r, {0}));
            }));
}
} // namespace

int main() {
  Suite s;
  formulas(s);
  functoriality(s);
  return s.done();
}
