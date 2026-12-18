#include <morphe/topology/circle_coordinates.hpp>
#include "circle_common.hpp"

#include <random>

namespace {
using namespace circle_tests;

void weighted(Suite& s) {
  auto k = square();
  Cochain z{0, -1, 0, 0}, weights{1, 3, 2, 6};
  auto c = smooth(k, z, weights);
  s.require("weighted cycle has a verified harmonic lift", verify_circle(k, c, weights) && c.multiplicity == 1);
  s.require("four resistors in series", c.energy == Rational(1, 2) &&
                                            c.increments == Values{{1, 2}, {-1, 6}, {1, 4}, {1, 12}} &&
                                            c.phase == Values{0, {1, 2}, {3, 4}, {5, 6}});
  auto scale = smooth(k, z, cochain_scale(5, weights));
  s.require("common scaling changes only the energy",
            scale.energy == 5 * c.energy && scale.phase == c.phase && scale.increments == c.increments);
  s.require("oriented periods", winding(k, c, Simplex{0, 1, 2, 3, 0}) == 1 && winding(k, c, Simplex{0, 3, 2, 1, 0}) == -1);
  s.require("retraced path", winding(k, c, Simplex{0, 0, 1, 2, 1, 0}) == 0);
  s.require("seam interpolation", interpolate(k, c, Simplex{0, 3}, Values{2, 2}) == Rational(11, 12));
  auto turns = smooth(k, cochain_scale(5, z));
  s.require("vertex values can hide multiple windings", turns.phase == smooth(k, z).phase && turns.multiplicity == 5 &&
                                                            winding(k, turns, Simplex{2, 3, 0, 1, 2}) == 5 &&
                                                            turns.energy == Rational(25, 4));
  s.require("interpolation preserves long arcs", interpolate(k, turns, Simplex{0, 1}, Values{1, 1}) == Rational(5, 8));
  s.require("wrong metric", !verify_circle(k, c));
  auto forged = c;
  forged.energy = 0;
  s.require("wrong objective value", !verify_circle(k, forged, weights));
  forged = c;
  for (auto& v : forged.potential)
    v += 1;
  s.require("roots are pinned before wrapping", !verify_circle(k, forged, weights));
  forged = c;
  forged.phase[0] = 1;
  s.require("phase range", !verify_circle(k, forged, weights));
  forged = c;
  forged.increments[0] += 1;
  s.require("wrong increment", !verify_circle(k, forged, weights));
  forged = c;
  // A genuine representative with the stated energy, but nonzero divergence.
  forged.potential.assign(4, 0);
  forged.phase.assign(4, 0);
  forged.increments = {0, -1, 0, 0};
  forged.energy = 3;
  s.require("non-optimal solution rejected", !verify_circle(k, forged, weights));
  s.require("zero, negative or missing weights refused", rejected([&] { smooth(k, z, Cochain{1, 2, 0, 4}); }) &&
                                                             rejected([&] { smooth(k, z, Cochain{-1, 1, 1, 1}); }) &&
                                                             rejected([&] { smooth(k, z, Cochain{1}); }));
  s.require("walk must close and use the graph", rejected([&] { winding(k, c, Simplex{0, 3}); }) &&
                                                     rejected([&] { winding(k, c, Simplex{0, 2, 0}); }) &&
                                                     rejected([&] { winding(k, c, Simplex{4}); }));
  s.require("interpolation needs a simplex", rejected([&] { interpolate(k, c, Simplex{0, 1, 2}, Values{1, 2, 3}); }) &&
                                                 rejected([&] { interpolate(k, c, Simplex{0, 0}, Values{1, 2}); }));
  s.require("interpolation needs nonnegative mass",
            rejected([&] { interpolate(k, c, Simplex{0}, Values{0}); }) &&
                rejected([&] { interpolate(k, c, Simplex{1, 2}, Values{2, -1}); }));
  s.require("bounded dense solve",
            rejected([&] { smooth(k, z, {}, 11); }) && smooth(k, z, {}, 12).energy == Rational(1, 4));
}

void branches(Suite& s) {
  auto k = SimplicialComplex::from_facets({{0, 1, 4}, {1, 2}, {2, 3}, {0, 3}, {5, 6}}, 8);
  auto z = zero_cochain(k, 1);
  z[k.find({0, 3})] = -1;
  z[k.find({5, 6})] = 11;
  auto c = smooth(k, z);
  s.require("one ground per component and exact cancellation on a tree",
            verify_circle(k, c) && c.potential[5] == 0 && c.potential[6] == -11 && c.potential[7] == 0 && c.phase[6] == 0);
  s.require("parallel paths of lengths one and two",
            c.energy == Rational(3, 11) && c.phase[1] == Rational(2, 11) && c.phase[4] == Rational(1, 11));
  s.require("barycentric order and base independence",
            interpolate(k, c, Simplex{0, 1, 4}, Values{1, 2, 3}) == Rational(7, 66) &&
                interpolate(k, c, Simplex{4, 0, 1}, Values{3, 1, 2}) == Rational(7, 66));
  s.require("triangle orientation closes exactly", winding(k, c, Simplex{4, 1, 0, 4}) == 0);
  z[k.find({0, 1})] = 1;
  s.require("open input refused", rejected([&] { smooth(k, z); }));
  auto points = SimplicialComplex::from_facets({}, 4);
  auto zero = smooth(points, {}, {}, 0);
  s.require("isolated vertices have phase zero",
            verify_circle(points, zero) && zero.phase == Values(4) && zero.multiplicity == 0);
}

void perturbations(Suite& s) {
  auto k = torus_7();
  auto b = integral_basis(k);
  std::mt19937_64 rng(1052);
  bool invariance = true, orthogonal = true;
  for (int trial = 0; trial < 20; ++trial) {
    auto z = cochain_add(cochain_scale(trial - 10, b[0].dual), b[1].dual);
    Cochain weights(k.count(1)), p(k.vertices);
    for (auto& a : weights)
      a = 1 + rng() % 20;
    for (auto& a : p)
      a = Integer(rng()) - Integer(rng());
    auto pert = coboundary(k, 0, p);
    auto c = smooth(k, z, weights);
    auto other = smooth(k, cochain_add(z, pert), weights);
    invariance &= verify_circle(k, other, weights) && c.phase == other.phase && c.increments == other.increments &&
                  c.energy == other.energy;
    for (Index i = 0; i < p.size(); ++i)
      invariance &= other.potential[i] == c.potential[i] + Rational(p[0] - p[i]);
    Rational energy = 0;
    Integer delta = 0;
    for (Index i = 0; i < z.size(); ++i) {
      auto r = c.increments[i] + Rational(pert[i], 7);
      energy += Rational(weights[i]) * r * r;
      delta += weights[i] * pert[i] * pert[i];
    }
    orthogonal &= energy == c.energy + Rational(delta, 49);
  }
  s.require("twenty integral gauge changes including large negative representatives", invariance);
  s.require("exact Pythagorean decomposition under rational perturbations", orthogonal);
}
} // namespace

int main() {
  morphe::Suite s;
  weighted(s);
  branches(s);
  perturbations(s);
  return s.done();
}
