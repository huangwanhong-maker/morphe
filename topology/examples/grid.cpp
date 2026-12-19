// Whitespace-separated results for two network filtrations and algebraic
// controls. No external data. Pass --diamonds for the exhaustive comparison.
#include "grid_models.hpp"
#include <iostream>
#include <string_view>

using namespace grid_examples;

static unsigned mask(const Column& support) {
  unsigned code = 0;
  for (auto i : support) code |= 1u << i;
  return code;
}

static void network(bool quad) {
  auto h = stations(quad);
  const auto& m = h.module;
  auto ks = g::decompose(m);
  auto obs = g::obstruction(m,rim);
  std::cout << "network " << quad << ' ' << g::hom(m,m).size() << ' ' << ks.factors.size() << ' '
            << ks.interval_decomposable() << ' ' << bool(obs) << ' ' << g::generalized_rank(m,outer) << '\n';
  if (obs) {
    if (!g::verify(m,rim,*obs)) throw std::logic_error("bad obstruction");
    std::cout << "witness " << mask(obs->a) << ' ' << mask(obs->b) << ' ' << mask(obs->c) << ' '
              << mask(obs->functional) << '\n';
  }
  for (auto p : rim.leaves) {
    auto cycle = h.cycle(p,{0});
    std::cout << "loop " << quad << ' ' << m.index(p);
    for (auto edge : cycle) std::cout << ' ' << edge[0] << edge[1];
    std::cout << '\n';
  }
  for (const auto& term : g::diagram(m))
    std::cout << "interval " << quad << ' ' << mask(term.support) << ' ' << term.rank << ' ' << term.weight
              << ' ' << term.multiplicity << '\n';
}

int main(int argc, char** argv) {
  network(false);
  network(true);
  for (unsigned kind = 0; kind < 3; ++kind) {
    const Map matrices[]{{2,{{1},{0,1}}},{2,{{0},{0,1}}},{2,{{0},{1}}}};
    auto m = four_planes(matrices[kind]);
    auto decomposition = g::decompose(m);
    std::cout << "planes " << kind << ' ' << g::hom(m,m).size() << ' ' << decomposition.factors.size();
    for (auto k : decomposition.class_of) std::cout << ' ' << k;
    std::cout << '\n';
  }
  if (argc > 1 && std::string_view(argv[1]) == "--diamonds")
    for (const auto& [code,m] : diamonds()) {
      auto ks = g::decompose(m);
      std::cout << "diamond " << code << ' ' << g::hom(m,m).size() << ' ' << ks.factors.size();
      Column supports;
      for (const auto& f : ks.factors) {
        if (!g::is_interval(f.module)) throw std::logic_error("unexpected noninterval diamond");
        Column support;
        for (std::size_t i = 0; i < 4; ++i)
          if (f.module.dimensions[i]) support.push_back(i);
        supports.push_back(mask(support));
      }
      std::sort(supports.begin(),supports.end());
      for (auto x : supports) std::cout << ' ' << x;
      std::cout << '\n';
    }
}
