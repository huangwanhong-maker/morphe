// Batch driver for arrangement_reference.py. The optional oracle is kept
// outside the default check set so core builds have no Python dependency.
#include <morphe/algebra/chamber_algebra.hpp>
#include <morphe/algebra/resonance.hpp>

#include <cstddef>
#include <iostream>
#include <stdexcept>
#include <string>

using namespace morphe::algebra::arrangements;

int main() {
  std::size_t m, d;
  auto read = [] {
    std::string token;
    if (!(std::cin >> token)) throw std::invalid_argument("incomplete oracle case");
    return Q::parse(token);
  };
  while (std::cin >> m >> d) {
    if (m > 6 || d > 4) throw std::invalid_argument("oracle accepts small arrangements only");
    Matrix normals(m, d);
    for (auto& x : normals.a)
      x = read();
    Vector weights(m);
    for (auto& x : weights)
      x = read();
    Vector direction(m);
    for (auto& x : direction)
      x = read();
    const Arrangement a(normals);
    const Fan fan(a);
    const ChamberAlgebra vg(a);
    const OrlikSolomon os(a);
    std::cout << "faces";
    for (const auto& f : fan.faces()) {
      if (a.signs(f.point) != f.signs || a.conflict(f.signs)) throw std::logic_error("invalid witness");
      std::cout << ' ' << f.signs.positive << ' ' << f.signs.negative << ' ' << f.dimension;
    }
    std::cout << "\nchi";
    for (const auto& z : a.characteristic())
      std::cout << ' ' << z.str();
    std::cout << "\nbetti";
    for (auto k : a.betti())
      std::cout << ' ' << k;
    std::cout << "\naomoto";
    for (auto k : os.aomoto(weights).dimensions())
      std::cout << ' ' << k;
    const AomotoLine line(os, weights, direction);
    std::cout << "\ngeneric";
    for (auto n : line.generic_dimensions())
      std::cout << ' ' << n;
    for (std::size_t k = 0; k <= a.rank(); ++k)
      for (std::size_t h = 1; h <= a.basis(k).size(); ++h) {
        std::cout << "\njump " << k << ' ' << h;
        const auto g = line.jump(k, h);
        for (const auto& c : g.coefficients())
          std::cout << ' ' << c.str();
      }
    std::cout << "\nbasis";
    for (auto b : vg.basis())
      std::cout << ' ' << b;
    std::cout << "\n";
    for (Mask mask = 0; mask <= a.all(); ++mask) {
      const auto form = os.reduce(Form::blade(m, mask));
      std::cout << "blade " << mask;
      for (const auto& [b, c] : form.terms())
        std::cout << ' ' << b << ' ' << c.str();
      std::cout << "\nvg";
      for (const auto& c : vg.indicator({mask, 0}))
        std::cout << ' ' << c.str();
      std::cout << "\n";
    }
    std::cout << "end\n";
  }
}
