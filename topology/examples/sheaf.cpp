#include "sheaf_models.hpp"
#include <iostream>
#include <string_view>

using namespace sheaf_examples;

static void emit(const std::vector<Q>& values) {
  for (auto& x : values)
    std::cout << ' ' << x.str();
}

static void cases(std::string_view name, const Tower& tower, bool all) {
  for (Index q = 0; q < tower.stages.front().metric.size(); ++q) {
    auto bars = s::barcode(tower, q);
    if (!s::verify(tower, bars)) throw std::logic_error("invalid interval certificate");
    for (auto& bar : bars.intervals)
      std::cout << "interval " << name << ' ' << q << ' ' << bar.begin << ' ' << bar.end << '\n';
    if (!all) continue;
    for (Index i = 0; i < tower.stages.size(); ++i)
      for (Index j = i; j < tower.stages.size(); ++j) {
        auto p = s::laplacian(tower, i, j, q);
        auto f = s::restrict_to(tower, i, j);
        if (!s::verify(tower.stages[j], tower.stages[i], f, q, p) || p.betti() != bars.ranks[i][j])
          throw std::logic_error("invalid persistent Laplacian certificate");
        std::cout << "pair " << name << ' ' << q << ' ' << i << ' ' << j << ' ' << p.betti() << ' ' << p.metric.rows;
        emit(p.metric.a);
        emit(p.up().a);
        emit(p.down.a);
        emit(p.split.harmonic.a);
        emit(p.spectrum().characteristic());
        std::cout << '\n';
      }
  }
}

int main(int argc, char** argv) {
  bool all = argc == 2 && std::string_view(argv[1]) == "--all";
  if (argc != 1 && !all) return 2;
  auto sites = sensors();
  cases("sensors", sites, all);
  cases("square", square(), all);
  cases("compression", compression(), all);
  cases("mixed", mixed(), all);
  if (!all) {
    for (Index j : {1, 2}) {
      auto f = s::restrict_to(sites, 0, j);
      auto l = s::laplacian(sites, 0, j, 0);
      auto trial = s::extend(sites.stages[j], sites.stages[0], f, 0, row({1, 1}).transpose());
      std::cout << "sensors stage " << j << ", boundary (1,1), energy " << trial.energy->str() << ", ambiguity "
                << l.source.ambiguity.cols << ", characteristic coefficients";
      emit(l.spectrum().characteristic());
      std::cout << '\n';
    }
    auto spectrum = s::laplacian(sites, 0, 2, 0).spectrum();
    auto root = spectrum.bracket(0, 12);
    std::cout << "least eigenvalue in [" << root.lower.str() << ", " << root.upper.str() << "]\n";
  }
}
