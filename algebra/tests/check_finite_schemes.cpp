#include <morphe/algebra/finite_schemes.hpp>
#include <morphe/check.hpp>
using namespace morphe::algebra::ideals;

int main() {
  morphe::Suite s;
  auto rejects = [&](const char* name, auto f) {
    try {
      f();
      s.require(name, false);
    } catch (const std::exception&) {
      s.require(name, true);
    }
  };
  Ring r{2};
  Polynomial one(r, 1), z(r);
  const auto x = Polynomial::variable(r, 0), y = Polynomial::variable(r, 1);
  const Polys circle{x * x + y * y - one, x - y};
  const Polys cube{x * y - one, y * y - x, z, Q(3) * (x * y - one)};
  const Polys multiple{(x - one) * (x - one) * (x + one) * (x * x + one), y - x * x};
  const Polys grid{x * x - x, y * y - y};
  for (const Polys& inputs : {circle, cube, multiple, grid, Polys{x, x - one}, Polys{x * x, x * y, y * y},
                              Polys{x * x - y * y, y * y * y - one}}) {
    auto start = groebner(r, inputs);
    auto f = fglm(start, inputs, Order::lex);
    auto changed = reorder(inputs, Order::lex);
    s.require("order conversion agrees with direct lex computation", f.elements == groebner(f.ring, changed).elements);
    s.require("certificates in new term order", verify(f, changed));
    auto back = fglm(f, changed, r.order);
    s.require("return to grevlex with original generators", back.elements == start.elements && verify(back, inputs));
  }
  auto bad = groebner(r, grid);
  bad.certificates.front().front() = bad.certificates.front().front() + one;
  rejects("witness corruption", [&] { fglm(bad, grid, Order::lex); });
  FiniteScheme g(groebner(r, grid));
  s.require("square corners", g.counts() == PointCounts{4, 4, 4});
  for (int a = -2; a <= 2; ++a)
    for (int b = -2; b <= 2; ++b) {
      auto h = Q(a) * x + Q(b) * y + x * y;
      Signs expected{};
      for (int i : {0, 1})
        for (int j : {0, 1}) {
          auto sign = h.evaluate({i, j}).sign();
          if (sign > 0)
            ++expected.positive;
          else if (sign < 0)
            ++expected.negative;
          else
            ++expected.zero;
        }
      s.require("exact sign partition against explicit points", g.signs(h) == expected);
    }
  rejects("projection collision", [&] { g.parameterize({1, 1}); });
  auto grid_rep = g.parameterize({1, 2});
  for (int i = 0; i < 4; ++i)
    s.require("grid point recovery", grid_rep.equation.evaluate({i}).is_zero() &&
                                         grid_rep.coordinates[0].evaluate({i}) == Q(i % 2) &&
                                         grid_rep.coordinates[1].evaluate({i}) == Q(i / 2));
  FiniteScheme m(groebner(r, multiple));
  s.require("nonreduced scheme with two real and two conjugate points", m.counts() == PointCounts{5, 4, 2});
  s.require("multiplicity does not bias signs", m.signs(x) == Signs{1, 1, 0} && m.signs(x - one) == Signs{0, 1, 1});
  s.require("positive weight vanishes on both real points", m.signs(y - one) == Signs{0, 0, 2});
  s.require("nilpotent in the radical of the trace pairing",
            !m.multiplication(y * y - one).is_zero() && m.hermite(y * y - one).is_zero());
  const Ring line{1, Order::lex};
  auto t = Polynomial::variable(line, 0);
  auto rep = m.parameterize({1, 0});
  s.require("square-free equation", rep.equation == t * t * t * t - Polynomial(line, 1));
  s.require("coordinates of reduced support", rep.coordinates == Polys{t, t * t});
  FiniteScheme c(groebner(r, circle));
  s.require("irrational real points", c.counts() == PointCounts{2, 2, 2} && c.signs(x) == Signs{1, 1, 0});
  s.require("matrix powering modulo the ideal",
            c.multiplication(Polynomial::term(r, {20, 0})) == Q(1, 1024) * RationalMatrix::identity(2));
  FiniteScheme nil(groebner(r, {x * x, x * y, y * y}));
  s.require("fat point", nil.counts() == PointCounts{3, 1, 1} && nil.signs(x) == Signs{0, 0, 1});
  FiniteScheme empty(groebner(r, {one}));
  s.require("empty support", empty.counts() == PointCounts{0, 0, 0} && empty.signs(x) == Signs{} &&
                                 empty.parameterize({1, 0}).equation == Polynomial(line, 1));
  FiniteScheme singleton(groebner(Ring{0}, {}));
  s.require("empty tuple support", singleton.counts() == PointCounts{1, 1, 1} && singleton.parameterize({}).equation == t);
  FiniteScheme pair(groebner(r, {x * x + one, y}));
  s.require("purely imaginary support", pair.counts() == PointCounts{2, 2, 0} && pair.signs(x) == Signs{});
  rejects("wrong ring", [&] { m.signs(t); });
  rejects("wrong projection arity", [&] { m.parameterize({}); });
  rejects("positive dimension", [&] { FiniteScheme v(groebner(r, {x * y})); });
  rejects("dense limit", [&] { FiniteScheme v(groebner(r, multiple), 4); });
  RationalMatrix a(4, 4);
  a(0, 1) = a(1, 0) = 1;
  a(2, 1) = a(1, 2) = 2;
  s.require("isotropic pivot and radical", inertia(a) == Inertia{1, 1, 2});
  a(3, 3) = -Q(1, 4);
  s.require("permuted symmetric pivot", inertia(a) == Inertia{1, 2, 1});
  a(0, 1) = 0;
  rejects("asymmetric form", [&] { inertia(a); });
  auto cr = c.parameterize({1, 0});
  auto points = isolate(cr.equation, Q(1, 128));
  s.require("two isolating intervals", points.size() == 2 && points[0].upper <= points[1].lower);
  for (size_t i = 0; i < points.size(); ++i) {
    auto range = points[i];
    s.require("requested width", range.upper - range.lower <= Q(1, 128));
    s.require("endpoint exactness", sign_at(cr, range, x - Polynomial(r, range.upper)) < 0 &&
                                        sign_at(cr, range, x - Polynomial(r, range.lower)) > 0);
    s.require("irrational signs", sign_at(cr, range, x) == (i ? 1 : -1) && sign_at(cr, range, x - y) == 0 &&
                                      sign_at(cr, range, Q(2) * y * y - one) == 0 && sign_at(cr, range, x * y) > 0);
  }
  auto corners = isolate(grid_rep.equation, Q(1, 64));
  s.require("avoid dyadic endpoint roots", corners.size() == 4 && sign_at(grid_rep, corners.at(0), x) == 0 &&
                                               sign_at(grid_rep, corners.at(2), y - x) == 1 &&
                                               sign_at(grid_rep, corners.at(3), y - x) == 0);
  s.require("repeated and nonreal roots", isolate(t * t * (t * t + Polynomial(line, 1))).size() == 1);
  s.require("Sturm query with shared repeated factor",
            morphe::algebra::complex_geometry::sturm_tarski({0, 0, -1, 1}, {0, 1}, -2, 2) == 1);
  s.require("constant has no roots", isolate(Polynomial(line, 1)).empty());
  rejects("invalid width", [&] { isolate(t, Q(0)); });
  rejects("cut budget", [&] { isolate(t, Q(1, 64), 1); });
  rejects("not isolating", [&] { sign_at(cr, {-1, 1}, y); });
  rejects("zero equation", [&] { isolate(Polynomial(line)); });
  rejects("multivariate equation", [&] { isolate(y); });
  return s.done();
}
