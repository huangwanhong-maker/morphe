#include <morphe/algebra/graded.hpp>
#include <morphe/check.hpp>
using namespace morphe::algebra::ideals;
int main() {
  morphe::Suite s;
  Ring r{4};
  auto a = Polynomial::variable(r, 0), b = Polynomial::variable(r, 1), c = Polynomial::variable(r, 2),
       d = Polynomial::variable(r, 3);
  Polys twisted{a * c - b * b, a * d - b * c, b * d - c * c};
  auto gb = groebner(r, twisted);
  auto h = hilbert_series(gb);
  s.require("twisted cubic cone", h.dimension == 2 && h.multiplicity() == 3 && h.numerator == std::vector<Z>{1, 2});
  bool match = true;
  for (int n = 0; n <= 50; n++)
    match &= h.at(n) == 3 * n + 1;
  s.require("Hilbert function 3n+1", match);
  auto rows = syzygies(gb, twisted);
  s.require("nontrivial syzygies", rows.size() >= 2);
  for (auto& row : rows)
    s.require("twisted cubic relation", combine(row, twisted, r).is_zero());
  auto extra = twisted;
  extra.push_back(Polynomial(r));
  extra.push_back(Q(2) * twisted[0]);
  auto more = syzygies(groebner(r, extra), extra);
  s.require("redundant and zero generators", more.size() >= 4);
  for (auto& row : more)
    s.require("lifted syzygy", combine(row, extra, r).is_zero());
  Polys thick{a * a, b * b, b * c, c * c, d};
  auto fat = groebner(r, thick);
  auto hf = hilbert_series(fat);
  s.require("finite quotient", hf.dimension == 0 && hf.numerator == std::vector<Z>{1, 3, 2} && hf.at(3) == 0 &&
                                   hf.multiplicity() == Z(quotient(fat).standard.size()));
  auto poly = hilbert_series(groebner(r, {}));
  s.require("free polynomial algebra", poly.dimension == 4 && poly.at(5) == 56 && poly.at(0) == 1);
  auto empty = hilbert_series(groebner(r, {Polynomial(r, 1)}));
  s.require("zero ring", !empty.dimension && empty.at(0) == 0 && empty.multiplicity() == 0);
  auto p = a + b + c;
  auto cert = radical_member(thick, p);
  auto test = [&](auto& witness, const Polynomial& x, const Polys& generators) {
    if (!witness) return false;
    Polynomial base(x.ring(), 1);
    for (unsigned k = 0; k < witness->exponent; k++)
      base = base * x;
    return base == combine(witness->coefficients, generators, x.ring());
  };
  s.require("radical power certificate",
            test(cert, p, thick) && cert->exponent >= 3 && !fat.reduce(p).remainder.is_zero());
  s.require("outside radical", !radical_member({a * b}, a));
  auto unit = radical_member({a, Polynomial(r, 1) - a}, b);
  s.require("unit ideal", test(unit, b, {a, Polynomial(r, 1) - a}));
  auto zero = radical_member({}, Polynomial(r));
  s.require("zero polynomial", test(zero, Polynomial(r), {}));
  Ring lex{1, Order::lex};
  auto x = Polynomial::variable(lex, 0);
  auto rejects = [](auto f) {
    try {
      f();
      return false;
    } catch (const std::exception&) {
      return true;
    }
  };
  s.require("reject inhomogeneous lex", rejects([&] { hilbert_series(groebner(lex, {x * x - x})); }));
  s.require("bounded lcm lattice", rejects([&] { hilbert_series(gb, 1); }));
  s.require("bounded numerator", rejects([&] { hilbert_series(gb, 100, 1); }));
  Ring two{2};
  auto u = Polynomial::variable(two, 0), v = Polynomial::variable(two, 1);
  Basis invalid{two, 2, {u * u + v * v, u * v}, {}};
  s.require("reject incomplete basis", rejects([&] { hilbert_series(invalid); }));
  auto corrected = hilbert_series(groebner(two, invalid.elements));
  s.require("complete intersection", corrected.dimension == 0 && corrected.at(3) == 0 && corrected.multiplicity() == 4);
  return s.done();
}
