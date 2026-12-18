#include <morphe/topology/integral_one.hpp>
#include <morphe/topology/presentation_space.hpp>
#include "circle_common.hpp"

#include <random>

namespace {
using namespace circle_tests;
void torsion(Suite& s) {
  auto rp = projective_plane_6();
  auto f = integral_basis(rp);
  s.require("real projective plane has exact order two", f.size() == 1 && f[0].order == 2 && verify_basis(rp, f));
  auto wrong = f;
  wrong[0].filling[0] += 1;
  s.require("false filling refused", !verify_basis(rp, wrong));
  wrong = f;
  wrong[0].dual = zero_cochain(rp, 1);
  s.require("missing dual refused", !verify_basis(rp, wrong));
  s.require("missing torsion refused", !verify_basis(rp, {}));
  auto bar = persistence(rp, constant(rp), 2);
  Index alive = 0;
  while (alive < bar.bars.size() && !bar.bars[alive].alive(0))
    ++alive;
  auto slice = at(rp, constant(rp), bar, alive, 0);
  auto z = integer_lift(slice);
  s.require("the persistent mod-two class has a certified obstruction",
            std::holds_alternative<NoLift>(z) && verify_lift(rp, slice.cocycle, 2, z));
  auto bad = std::get<NoLift>(z);
  bad.witness.assign(rp.count(2), 0);
  s.require("zero obstruction refused", !verify_lift(rp, slice.cocycle, 2, bad));
  bad = std::get<NoLift>(z);
  bad.witness[0] += 1;
  s.require("broken modular cycle refused", !verify_lift(rp, slice.cocycle, 2, bad));
  auto nine = operations::presentation_space({1, {morphe::algebra::Word(9, 1)}, {}});
  auto& k = nine.complex;
  auto& a = nine.duals[0];
  auto primary = operations::bockstein(operations::Ring(k, 3), 1, a);
  s.require("Moore class lifts through the first Bockstein", primary.lift && is_cocycle(k, 1, *primary.lift, 9));
  auto result = integer_lift(k, a, 3);
  s.require("the same class cannot lift to integers", std::holds_alternative<NoLift>(result) &&
                                                          std::get<NoLift>(result).divisor == 9 &&
                                                          verify_lift(k, a, 3, result));
  s.require("marked relator disc independently proves obstruction", verify_lift(k, a, 3, NoLift{9, nine.discs[0]}));
  auto factors = integral_basis(k);
  s.require("Moore chain and dual have exact order nine",
            verify_basis(k, factors) && factors.size() == 1 && factors[0].order == 9);
}

void mixed(Suite& s) {
  // The two abelian relations are 4x + 2y = 0, 6y = 0. Gcd of entries is 2,
  // gcd of maximal minors is 24. The third generator is free.
  auto model = operations::presentation_space({3, {{1, 1, 1, 1, 2, 2}, {2, 2, 2, 2, 2, 2}}, {}});
  auto& k = model.complex;
  auto factors = integral_basis(k);
  s.require("mixed presentation invariant factors from determinantal divisors",
            verify_basis(k, factors) && factors.size() == 3 && factors[0].order == 2 && factors[1].order == 12 &&
                factors[2].order == 0);
  s.require("free dual pairs trivially with both original torsion loops",
            cochain_eval(factors.back().dual, model.loops[0]) == 0 &&
                cochain_eval(factors.back().dual, model.loops[1]) == 0 &&
                morphe::arithmetic::abs(cochain_eval(factors.back().dual, model.loops[2])) == 1);
  bool valid = true, obstructed = true;
  int cases = 0;
  for (int a = 0; a < 6; ++a)
    for (int b = 0; b < 6; ++b) {
      auto z = cochain_add(cochain_scale(a, model.duals[0]), cochain_scale(b, model.duals[1]));
      z = cochain_add(z, model.duals[2]);
      z[0] -= 12;
      if ((4 * a + 2 * b) % 6) {
        valid &= rejected([&] { integer_lift(k, z, 6); });
        continue;
      }
      ++cases;
      auto answer = integer_lift(k, z, 6);
      valid &= verify_lift(k, z, 6, answer);
      obstructed &= std::holds_alternative<NoLift>(answer) == bool(a || b);
    }
  s.require("composite modulus tests all 36 assignments to the torsion letters", valid && cases == 12);
  s.require("integer lifts annihilate both finite generators", obstructed);
}

void lifts(Suite& s) {
  auto k = SimplicialComplex::from_facets({{0, 1, 2}, {2, 3}, {3, 4}, {2, 4}});
  Cochain a{1, -1, 1, 0, 0, 1};
  auto result = integer_lift(k, a, 3);
  s.require("centered residues need a nontrivial correction",
            !is_cocycle(k, 1, a) && std::holds_alternative<Cochain>(result) && verify_lift(k, a, 3, result));
  auto z = std::get<Cochain>(result);
  s.require("unit loop survives triangular correction", content(periods(k, z)) == 1);
  s.require("incongruent integral cocycle refused", !verify_lift(k, a, 3, zero_cochain(k, 1)));
  s.require("invalid modulus refused", rejected([&] { integer_lift(k, a, 1); }));
  s.require("malformed cochain refused", rejected([&] { integer_lift(k, {}, 3); }));
  s.require("Smith storage limits checked first",
            rejected([&] { integer_lift(k, a, 3, 3); }) && rejected([&] { integral_basis(k, 3); }));
  s.require("already closed integral cochain needs no dense matrix", std::get<Cochain>(integer_lift(k, z, 3, 0)) == z);
  auto x = cochain_add(cochain_scale(15, z), coboundary(k, 0, Cochain{6, 3, 2, 1, 1}));
  s.require("content sees through a primitive gradient",
            content(periods(k, x)) == 15 && primitive(k, x) == primitive(k, z));
  s.require("negative class keeps its sign", primitive(k, cochain_scale(-2, x)) == cochain_scale(-1, primitive(k, z)));
  s.require("trivial or open class has no primitive direction",
            rejected([&] { primitive(k, coboundary(k, 0, Cochain{2, 3, 4, 5, 6})); }) && rejected([&] { periods(k, a); }));
  auto tor = torus_7();
  auto basis = integral_basis(tor);
  s.require("two free duals on the seven vertex torus",
            basis.size() == 2 && basis[0].order == 0 && verify_basis(tor, basis));
  std::mt19937_64 gen(6613);
  Integer m("1844674407370955161600007");
  bool exact = true;
  for (int j = 0; j < 12; ++j) {
    auto source = cochain_add(cochain_scale(j, basis[0].dual), basis[1].dual);
    for (auto& coeff : source)
      coeff += m * (Integer(gen()) - Integer(gen()));
    auto r = integer_lift(tor, source, m);
    exact &= std::holds_alternative<Cochain>(r) && verify_lift(tor, source, m, r);
  }
  s.require("arbitrary precision modulus and random representative changes", exact);
}
} // namespace

int main() {
  using namespace circle_tests;
  Suite s;
  auto points = SimplicialComplex::from_facets({}, 5);
  s.require("isolated points have no first homology",
            verify_basis(points, integral_basis(points)) && integral_basis(points).empty());
  s.require("a filled triangle has no first homology", integral_basis(simplex(2)).empty());
  torsion(s);
  mixed(s);
  lifts(s);
  return s.done();
}
