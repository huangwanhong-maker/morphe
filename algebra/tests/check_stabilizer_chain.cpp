#include <morphe/algebra/stabilizer_chain.hpp>
#include <morphe/check.hpp>
#include <random>
using namespace morphe::algebra;
using morphe::arithmetic::Integer;
int main() {
  morphe::Suite s;
  StabilizerChain empty(0, {});
  s.require("trivial empty action", empty.order() == 1 && empty.contains({}) && empty.element(0).empty());
  Permutation cycle(25), swap(25);
  std::iota(swap.begin(), swap.end(), 0);
  cycle = swap;
  std::rotate(cycle.begin(), cycle.begin() + 1, cycle.end());
  std::swap(swap[0], swap[1]);
  StabilizerChain sn(25, {cycle, swap});
  Integer factorial = 1;
  for (int i = 2; i <= 25; i++)
    factorial *= i;
  s.equal("S25 without enumeration", sn.order(), factorial);
  auto stab = sn.stabilizer({17, 9, 3});
  s.equal("three-point stabilizer", stab.order(), factorial / (25 * 24 * 23));
  s.equal("fixed points and one orbit", stab.point_orbits().size(), size_t(4));
  for (auto i : {Integer(0), Integer(1), factorial / 3, factorial - 1}) {
    auto g = sn.element(i);
    s.require("large index roundtrip", sn.index_of(g) == i);
    auto fs = sn.factors(g);
    auto p = sn.element(0);
    for (auto j = fs->rbegin(); j != fs->rend(); j++)
      for (auto& x : p)
        x = (*j)[x];
    s.require("transversal certificate", p == g);
  }
  auto triple = sn.element(0);
  triple[0] = 1;
  triple[1] = 2;
  triple[2] = 0;
  StabilizerChain an(25, {cycle, triple}, {15, 4});
  s.require("A25 rejects odd generators",
            an.order() == factorial / 2 && !an.contains(swap) && !an.index_of(swap) && !an.factors(swap));
  StabilizerChain disjoint(5, {{1, 0, 2, 3, 4}, {0, 1, 3, 4, 2}, {0, 1, 3, 4, 2}});
  s.require("two disjoint cycles",
            disjoint.order() == 6 && disjoint.point_orbits() == std::vector<Permutation>{{0, 1}, {2, 3, 4}});
  std::mt19937 rng(221);
  bool match = true, roundtrip = true;
  for (size_t n = 2; n <= 5; n++)
    for (int t = 0; t < 20; t++) {
      Permutation a(n);
      std::iota(a.begin(), a.end(), 0);
      auto b = a;
      std::shuffle(a.begin(), a.end(), rng);
      std::shuffle(b.begin(), b.end(), rng);
      auto table = permutation_group({a, b}, n, "small");
      StabilizerChain g(n, {a, b}, b);
      match &= g.order() == Integer(table.group.order());
      Permutation p(n);
      std::iota(p.begin(), p.end(), 0);
      do {
        auto found = std::find(table.elements.begin(), table.elements.end(), p) != table.elements.end();
        auto i = g.index_of(p);
        match &= g.contains(p) == found && i.has_value() == found;
        if (i) roundtrip &= g.element(*i) == p;
      } while (std::next_permutation(p.begin(), p.end()));
    }
  s.require("80 random small groups vs Cayley tables, all permutations", match);
  s.require("mixed-radix enumeration", roundtrip);
  auto rejects = [](auto f) {
    try {
      f();
      return false;
    } catch (const std::exception&) {
      return true;
    }
  };
  s.require("invalid images", rejects([] { StabilizerChain(2, {{0, 0}}); }) && rejects([&] { sn.contains({1, 0}); }));
  s.require("invalid indices and bases", rejects([&] { sn.element(-1); }) && rejects([&] { sn.element(factorial); }) &&
                                             rejects([&] { sn.stabilizer({3, 3}); }));
  return s.done();
}
