#include <morphe/algebra/complex_geometry.hpp>
#include <morphe/check.hpp>
using namespace morphe::algebra::complex_geometry;
int main() {
  morphe::Suite s;
  static_assert(!std::constructible_from<Gaussian, double>);
  const long long wide = 1LL << 32;
  s.equal("wide coefficient cannot narrow to zero", rectangle_roots({Gaussian(-wide), 1}, {-1, -1}, {1, 1}), 0);
  s.require("full unsigned range", Gaussian(~0ULL).re == Q::parse("18446744073709551615"));
  auto rejects = [&](const char* name, auto f) {
    try {
      f();
      s.require(name, false);
    } catch (const std::exception&) {
      s.require(name, true);
    }
  };
  Projective a(1), b(0), c(Gaussian{1, 2}), d(1, 0);
  Mobius h({1, 1}, 2, 1, 0);
  s.require("pole and infinity", h(b) == d && h(d) == Projective(Gaussian{1, 1}));
  s.require("inverse", h.inverse()(h(c)) == c);
  s.require("cross ratio under projective action", cross_ratio(a, b, c, d) == cross_ratio(h(a), h(b), h(c), h(d)));
  s.require("metric cocycle at pole", h.inverse().metric_ratio(h(b)) * h.metric_ratio(b) == 1);
  s.require("chordal square rescales exactly",
            chordal_squared(c, a) * chordal_squared(c, a) * h.metric_ratio(c) * h.metric_ratio(a) ==
                chordal_squared(h(c), h(a)) * chordal_squared(h(c), h(a)));
  Mobius unitary({1, 1}, 2, -2, {1, -1});
  s.require("unitary action",
            unitary.metric_ratio(c) == 1 && chordal_squared(c, d) == chordal_squared(unitary(c), unitary(d)));
  rejects("singular matrix", [] { Mobius(1, 2, 2, 4); });
  s.equal("distinct real roots of (x-1)^2(x+1)", distinct_roots({1, -1, -1, 1}, -2, 2), 2);
  rejects("Sturm endpoint", [] { distinct_roots({0, 1}, 0, 2); });
  Poly f{1, 0, 0, 0, 1};
  s.equal("two upper zeros", rectangle_roots(f, {-2, 0}, {2, 2}), 2);
  s.equal("one quadrant", rectangle_roots(f, {0, 0}, {2, 2}), 1);
  s.equal("empty box", rectangle_roots(f, {1, 1}, {2, 2}), 0);
  s.equal("multiple root", rectangle_roots({1, -4, 6, -4, 1}, {0, -2}, {3, 2}), 4);
  s.equal("constant real image", rectangle_roots({2}, {0, 0}, {1, 1}), 0);
  s.equal("constant imaginary image", rectangle_roots({{0, 2}}, {0, 0}, {1, 1}), 0);
  rejects("irrational root on edge", [] { rectangle_roots({-2, 0, 1}, {0, 0}, {2, 1}); });
  rejects("tangency at repeated root", [] { rectangle_roots({1, -2, 1}, {0, 0}, {2, 1}); });
  rejects("corner root", [] { rectangle_roots({0, 1}, {0, 0}, {2, 1}); });
  auto w = winding({0, 1}, {{-1, 0}, {0, 1}, {1, 0}, {0, -1}});
  s.require("clockwise with horizontal-axis vertices", w.turns == -1 && w.shear != 0);
  Q eps = morphe::arithmetic::pow(Q(2), -135);
  s.equal("separate two roots closer than double resolution", rectangle_roots({1 - eps * eps, -2, 1}, {1, -1}, {2, 1}), 1);
  // Independent oracle from factorizations. Include repeated and nonreal roots.
  Poly p{1};
  int count = 0;
  for (int j = 0; j < 9; j++) {
    Gaussian z(Q((j * 3) % 7 - 3, 2), Q((j * 5) % 7 - 3, 3));
    Poly q(p.size() + 1);
    for (size_t k = 0; k < p.size(); k++) {
      q[k] = q[k] - z * p[k];
      q[k + 1] = q[k + 1] + p[k];
    }
    p = std::move(q);
    if (z.re > Q(-4, 3) && z.re < Q(2, 3) && z.im > Q(-3, 4) && z.im < Q(7, 8)) count++;
    s.equal("factorized Gaussian polynomial", rectangle_roots(p, {Q(-4, 3), Q(-3, 4)}, {Q(2, 3), Q(7, 8)}), count);
  }
  return s.done();
}
