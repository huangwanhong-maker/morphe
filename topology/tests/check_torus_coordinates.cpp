#include <morphe/topology/torus_coordinates.hpp>
#include "circle_common.hpp"

#include <random>

namespace {
using namespace circle_tests;

void wedge(Suite& s) {
  auto k = SimplicialComplex::from_facets({{0, 1}, {1, 2}, {0, 2}, {0, 3}, {3, 4}, {4, 5}, {0, 5}});
  auto x = zero_cochain(k, 1), y = x;
  x[k.find({0, 2})] = -1;
  y[k.find({0, 5})] = -1;
  auto pair = reduce_pair(k, x, y);
  s.require("order two independent cycles by their reciprocal lengths",
            verify_pair(k, x, y, pair) && pair.overlap == 0 && pair.axes[0].energy == Rational(1, 4) &&
                pair.axes[1].energy == Rational(1, 3) && pair.index == 1);
  s.require("unimodular swap preserves winding",
            winding(k, pair.axes[0], Simplex{0, 3, 4, 5, 0}) == 1 && winding(k, pair.axes[1], Simplex{0, 1, 2, 0}) == 1);
  auto p = cochain_add(x, y), q = cochain_sub(x, y);
  auto diagonal = reduce_pair(k, p, q);
  s.require("two individually primitive classes can span an index two sublattice",
            verify_pair(k, p, q, diagonal) && diagonal.index == 2 && smooth(k, p).multiplicity == 1 &&
                smooth(k, q).multiplicity == 1);
  auto a = cochain_scale(3, x), b = cochain_scale(5, y);
  auto larger = reduce_pair(k, a, b);
  s.require("reduction keeps a nonsaturated sublattice", larger.index == 15 && verify_pair(k, a, b, larger) &&
                                                             larger.axes[0].multiplicity == 3 &&
                                                             larger.axes[1].multiplicity == 5);
  Integer scale("-109481277673729847382947846528476364");
  auto c = cochain_add(cochain_scale(scale, x), y);
  auto huge = reduce_pair(k, x, c);
  s.require("large shear recovered in integer arithmetic", verify_pair(k, x, c, huge) && huge.index == 1 &&
                                                               huge.change(0, 0) == -scale && huge.overlap == 0 &&
                                                               huge.axes[0].energy == Rational(1, 4));
  auto copy = pair;
  copy.index = 2;
  s.require("wrong saturation index", !verify_pair(k, x, y, copy));
  copy = pair;
  copy.change(0, 1) = 2;
  s.require("non-unimodular change", !verify_pair(k, x, y, copy));
  copy = pair;
  copy.change.a.clear();
  s.require("malformed change matrix", !verify_pair(k, x, y, copy));
  copy = pair;
  copy.axes[0] = smooth(k, cochain_scale(-1, y));
  s.require("axis outside stated change", !verify_pair(k, x, y, copy));
  copy = pair;
  copy.overlap = 1;
  s.require("wrong inner product", !verify_pair(k, x, y, copy));
  auto exact = coboundary(k, 0, Cochain{0, -4, 5, 2, 1, 6});
  s.require("dependence tested in cohomology",
            rejected([&] { reduce_pair(k, x, cochain_add(exact, cochain_scale(-11, x))); }) &&
                rejected([&] { reduce_pair(k, exact, y); }));
  auto graph = SimplicialComplex::from_facets({{0, 1}, {1, 2}, {0, 2}, {0, 3}, {3, 4}, {0, 4}, {0, 5}, {5, 6}, {0, 6}});
  auto generators = integral_basis(graph);
  // Period columns (2,0,1), (0,3,1) have minors 6, 2, -3.
  auto r = cochain_add(cochain_scale(2, generators[0].dual), generators[2].dual);
  auto t = cochain_add(cochain_scale(3, generators[1].dual), generators[2].dual);
  auto sat = reduce_pair(graph, r, t);
  s.require("all minors considered when the ambient rank exceeds two", sat.index == 1 && verify_pair(graph, r, t, sat));
}

void torus(Suite& s) {
  auto k = torus_7();
  auto b = integral_basis(k);
  auto& a = b[0].dual;
  auto& c = b[1].dual;
  auto pair = reduce_pair(k, a, cochain_add(cochain_scale(307, a), c));
  s.require("regular torus gives the hexagonal Gram form",
            pair.axes[0].energy == 2 && pair.axes[1].energy == 2 && morphe::arithmetic::abs(pair.overlap) == 1);
  std::mt19937 rng(205184);
  bool checked = true, lower = true, equality = true;
  for (int trial = 0; trial < 20; ++trial) {
    Cochain w(a.size());
    for (auto& g : w)
      g = 1 + rng() % 20;
    auto x = a, y = c;
    for (int j = 0; j < 9; ++j) {
      x = cochain_add(x, cochain_scale(int(rng() % 9) - 4, y));
      std::swap(x, y);
    }
    auto q = reduce_pair(k, x, y, w);
    checked &= verify_pair(k, x, y, q, w) && q.index == 1;
    auto u = smooth(k, a, w), v = smooth(k, c, w);
    // Compare with direct enumeration in the original unskewed coordinates.
    Rational dot = 0;
    for (Index i = 0; i < w.size(); ++i)
      dot += Rational(w[i]) * u.increments[i] * v.increments[i];
    bool attained = false;
    for (int i = -4; i <= 4; ++i)
      for (int j = -4; j <= 4; ++j) {
        if (std::gcd(i, j) != 1) continue;
        auto norm = i * i * u.energy + 2 * i * j * dot + j * j * v.energy;
        lower &= norm >= q.axes[0].energy;
        for (int l = -4; l <= 4; ++l)
          for (int m = -4; m <= 4; ++m)
            if (std::abs(i * m - j * l) == 1) {
              auto other = l * l * u.energy + 2 * l * m * dot + m * m * v.energy;
              lower &= std::max(norm, other) >= q.axes[1].energy;
              attained |= norm == q.axes[0].energy && other == q.axes[1].energy;
            }
      }
    equality &= attained;
  }
  s.require("twenty weighted reductions after repeated signed shears and swaps", checked);
  s.require("no smaller successive minima among short primitive vectors and unimodular pairs", lower);
  s.require("enumerated bases attain both reported minima", equality);
}
} // namespace

int main() {
  morphe::Suite s;
  wedge(s);
  torus(s);
  return s.done();
}
