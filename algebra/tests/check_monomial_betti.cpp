#include "resolution_common.hpp"

#include <morphe/algebra/monomial_betti.hpp>

#include <algorithm>
#include <random>

namespace {
Polys variables(Ring ring) {
  Polys x;
  for (std::size_t i = 0; i < ring.variables; ++i)
    x.push_back(Polynomial::variable(ring, i));
  return x;
}

void triangle(Suite& s) {
  Ring r{3};
  const auto x = variables(r);
  Polys edges{x[0] * x[1], x[1] * x[2], x[2] * x[0]};
  const auto b = monomial_betti(r, edges);
  s.require("three minimal generators", b.minimal_generators.size() == 3 && b.subsets == 8);
  s.require("unit face contributes F0", b.by_multidegree.at({0, 0, 0}).at(0) == 1);
  s.require("edge degree", b.by_multidegree.at({1, 1, 0}).at(1) == 1);
  s.require("repeated lcm leaves two independent classes", b.by_multidegree.at({1, 1, 1}).at(2) == 2);
  s.require("no redundant third syzygy", b.graded.rank(3) == 0);
  s.require("linear resolution", b.graded.at(1, 2) == 3 && b.graded.at(2, 3) == 2);
  s.require("Taylor and lifted kernel agreement", b.graded == graded_invariants(quotient_resolution(r, edges)).betti);
  auto noisy = edges;
  noisy.push_back(Polynomial(r));
  noisy.push_back(Q(-3) * edges[1]);
  noisy.push_back(edges[0] * x[2]);
  std::reverse(noisy.begin(), noisy.end());
  const auto clean = monomial_betti(r, noisy);
  s.require("antichain normalization",
            clean.minimal_generators == b.minimal_generators && clean.by_multidegree == b.by_multidegree);
  const auto free = monomial_betti(r, {});
  s.require("empty ideal", free.subsets == 1 && free.graded.at(0, 0) == 1 && free.by_multidegree.size() == 1);
  const auto zero = monomial_betti(r, {x[0], Polynomial(r, -2)});
  s.require("unit ideal", zero.by_multidegree.empty() && zero.graded.degrees.empty());
  s.require("field in zero variables", monomial_betti({0}, {}).graded.at(0, 0) == 1);
  s.require("nonmonomial rejected", rejects([&] { monomial_betti(r, {x[0] + x[1]}); }));
  s.require("foreign generator", rejects([&] { monomial_betti(r, {Polynomial({4})}); }));
  s.require("subset bound", rejects<std::length_error>([&] { monomial_betti(r, edges, {7, 100}); }));
  s.require("matrix bound", rejects<std::length_error>([&] { monomial_betti(r, edges, {8, 2}); }));
  Ring large{std::numeric_limits<std::size_t>::digits};
  s.require("bit mask overflow avoided", rejects<std::length_error>([&] { monomial_betti(large, variables(large)); }));
}

void examples(Suite& s) {
  const Ring r{5};
  auto x = variables(r);
  Polys cycle;
  for (std::size_t i = 0; i < 5; ++i)
    cycle.push_back(x[i] * x[(i + 1) % 5]);
  const auto t = monomial_betti(r, cycle);
  const auto resolution = quotient_resolution(r, cycle);
  const auto v = graded_invariants(resolution);
  s.require("five-cycle higher relation", t.by_multidegree.at({1, 1, 1, 1, 1}).at(3) == 1);
  s.require("five-cycle Betti table",
            t.graded.at(0, 0) == 1 && t.graded.at(1, 2) == 5 && t.graded.at(2, 3) == 5 && t.graded.at(3, 5) == 1);
  s.require("five-cycle resolution", v.betti == t.graded && verify_resolution(resolution, ideal_presentation(r, cycle)));
  s.require("five-cycle Hilbert series", v.hilbert.dimension == 2 && v.hilbert.numerator == std::vector<Z>{1, 3, 1});
  s.require("five-cycle regularity and depth", v.regularity == 2 && v.depth == 2 && v.projective_dimension == 3);
  s.require("five-cycle monomials of degree six", v.hilbert.at(6) == 30);

  const auto residue = monomial_betti(r, x);
  s.require("Koszul ranks", residue.graded.rank(0) == 1 && residue.graded.rank(1) == 5 && residue.graded.rank(2) == 10 &&
                                residue.graded.rank(3) == 10 && residue.graded.rank(4) == 5 &&
                                residue.graded.rank(5) == 1);
  s.require("Koszul strands distinct", residue.by_multidegree.size() == 32);
  const Ring q{3};
  x = variables(q);
  const Polys complete{x[0] * x[0], x[1] * x[1] * x[1], x[2] * x[2] * x[2] * x[2]};
  const auto full = monomial_betti(q, complete);
  s.require("complete intersection top class", full.by_multidegree.at({2, 3, 4}).at(3) == 1);
  s.require("complete intersection shift", full.by_multidegree.at({2, 0, 4}).at(2) == 1);
  Polys cube;
  for (unsigned i = 0; i <= 3; ++i)
    for (unsigned j = 0; j <= 3 - i; ++j)
      cube.push_back(Polynomial::term(q, {i, j, 3 - i - j}));
  const auto power = monomial_betti(q, cube);
  s.require("third power Taylor size", power.subsets == 1024);
  s.require("third power minimal ranks",
            power.graded.rank(1) == 10 && power.graded.rank(2) == 15 && power.graded.rank(3) == 6);
  const auto power_r = quotient_resolution(q, cube);
  s.require("third power independent computation", power.graded == graded_invariants(power_r).betti);
  s.require("third power colength", graded_invariants(power_r).hilbert.multiplicity() == 10);
}

void random(Suite& s) {
  std::mt19937 rng(214);
  bool ranks = true, witness = true, dimension = true, permutation = true;
  for (int trial = 0; trial < 25; ++trial) {
    const Ring r{3, trial % 2 ? Order::grevlex : Order::lex};
    Polys generators;
    for (int j = 0; j < 6; ++j) {
      Monomial m(3);
      for (auto& a : m)
        a = rng() % 4;
      generators.push_back(Polynomial::term(r, m));
    }
    const auto t = monomial_betti(r, generators);
    const auto resolution = quotient_resolution(r, generators);
    const auto v = graded_invariants(resolution);
    ranks &= v.betti == t.graded;
    witness &= verify_resolution(resolution, ideal_presentation(r, generators));
    const auto direct = hilbert_series(groebner(r, generators));
    dimension &= v.hilbert.dimension == direct.dimension && v.hilbert.numerator == direct.numerator;
    std::shuffle(generators.begin(), generators.end(), rng);
    permutation &= t.by_multidegree == monomial_betti(r, generators).by_multidegree;
  }
  s.require("25 independent Taylor comparisons", ranks);
  s.require("random resolution exactness", witness);
  s.require("random Hilbert series agreement", dimension);
  s.require("multigrading invariant under permutation", permutation);
}
} // namespace
int main() {
  Suite s;
  triangle(s);
  examples(s);
  random(s);
  return s.done();
}
