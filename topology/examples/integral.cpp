// The default report compares a strip with and without a half-twist,
// a differential that needs a correction and a nonsplit extension.
#include <morphe/topology/filtered_maps.hpp>
#include <morphe/topology/integral_intervals.hpp>
#include <morphe/topology/constructions.hpp>
#include "integral_cases.hpp"

#include <iostream>
#include <string_view>

using namespace integral_examples;

static void describe(const AbelianGroup& group) {
  auto inv = group.invariants();
  std::cout << " Z^" << inv.free_rank;
  for (auto d : inv.torsion)
    std::cout << " + Z/" << d.str();
  std::cout << '\n';
}

static void table(std::string_view name, const FilteredChains& c) {
  for (Index k = 0; k <= c.dimension(); ++k) {
    Persistence module(c, k);
    auto result = decompose(module);
    if (!verify(module, result)) throw std::logic_error("invalid decomposition");
    auto emit = [&](std::string_view tag, Index i, Index j, const AbelianGroup& g) {
      auto inv = g.invariants();
      std::cout << name << ' ' << k << ' ' << tag << ' ' << i << ' ' << j << ' ' << inv.free_rank;
      for (auto d : inv.torsion)
        std::cout << ' ' << d.str();
      std::cout << '\n';
    };
    for (Index i = 1; i <= c.length(); ++i) {
      for (Index j = i; j <= c.length(); ++j) {
        auto arrow = module.arrow(i, j);
        emit("kernel", i, j, arrow.map.kernel().group);
        emit("image", i, j, arrow.map.image());
        emit("cokernel", i, j, arrow.map.cokernel());
        if (j > i) emit("piece", i, j, module.piece(i, j).group);
      }
      emit("piece", i, 0, module.piece(i, {}).group);
      for (Index r = 0; r <= c.length(); ++r) {
        auto window = page(c, r, i, k);
        emit("term", r, i, window.center.group);
        emit("differential", r, i, window.outgoing.map.image());
      }
    }
  }
}

int main(int argc, char** argv) {
  if (argc == 2 && std::string_view(argv[1]) == "--audit") {
    table("mobius", band(true));
    table("cylinder", band(false));
    table("extension", extension());
    table("correction", correction());
    table("padded", correction({10, 12, 20, 25, 30}));
    table("projective", FilteredChains(real_projective_space(4), Filtration{{0}, {1}, {2}, {{3}, {4}}}));
    auto a = FilteredChains(circle(1), Filtration{{0}, {1}, {}, {}});
    auto b = FilteredChains(circle(1), Filtration{{0}, {0}, {}, {}}, {0, 1});
    auto three = Matrix::identity(1);
    three(0, 0) = 3;
    table("cone", FilteredMap(a, b, {Matrix::identity(1), three}).cone());
    return 0;
  }

  for (bool twist : {false, true}) {
    auto c = band(twist);
    auto h = Persistence(c, 1);
    auto answer = decompose(h);
    if (!verify(h, answer)) return 1;
    std::cout << (twist ? "Möbius band" : "Cylinder") << '\n';
    std::cout << "  perimeter image";
    describe(h.arrow(1, 3).map.image());
    std::cout << "  perimeter cokernel";
    describe(h.arrow(1, 3).map.cokernel());
    if (auto* bars = std::get_if<Barcode>(&answer)) {
      std::cout << "  verified free intervals " << bars->size() << '\n';
      for (const auto& bar : *bars) {
        std::cout << "    [" << c.events().at(bar.birth - 1) << ", ";
        if (bar.death)
          std::cout << c.events().at(*bar.death - 1);
        else
          std::cout << "infinity";
        std::cout << ")\n";
      }
    } else {
      const auto& o = std::get<Obstruction>(answer);
      std::cout << "  verified obstruction of order " << o.order.str() << " from prefix " << o.from << " to " << o.to
                << '\n';
    }
  }
  auto c = correction();
  auto step = turn(c, 1, 3, 2);
  Matrix old(2, 1);
  old(1, 0) = 1;
  auto z = step.source.cycles * step.backward * step.target.coordinates(old);
  auto dz = c.boundary(2) * z;
  std::cout << "Corrected face (" << z(0, 0).str() << ", " << z(1, 0).str() << ") has boundary (" << dz(0, 0).str() << ", "
            << dz(1, 0).str() << ")\n";
  auto h = Persistence(extension(), 1);
  std::cout << "Two stable pieces\n";
  for (Index p = 1; p <= 2; ++p)
    describe(stable(h, p).source.group);
  std::cout << "Total first homology";
  describe(h.level(2).group);
}
