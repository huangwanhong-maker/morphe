#include "matroid_cases.hpp"
#include <morphe/algebra/matroid_simplicial.hpp>

static void criterion(Suite& s) {
  std::mt19937 rng(202612);
  for (auto& m : models()) {
    Chow ring(m);
    bool match = true;
    for (int i = 0; i < 50; ++i) {
      Flag sets;
      std::vector<Heights> powers;
      for (Index j = 0; j < m.dimension(); ++j) {
        sets.push_back(1 + rng() % m.all());
        powers.push_back(simplex(m, sets.back()));
      }
      auto witness = transversals(m, sets);
      match = match && verify(m, sets, witness) && ring.integrate(powers) == Q(witness.unit_degree() ? 1 : 0);
      if (i < 2) match = match && integral(m, powers) == ring.integrate(powers);
    }
    s.require("simplicial degree from ranks, bases and products", match);
    s.require("top simplex", ring.divisor(simplex(m, m.all())) == ring.divisor(alpha(m)));
    s.require("point simplex vanishes", ring.divisor(simplex(m, 1)).zero());
  }
  auto m = Matroid::uniform(5, 4);
  auto w = transversals(m, {3, 3, 31});
  s.require("two equal rank-two constraints", w.obstruction == 3 && verify(m, {3, 3, 31}, w));
  w.obstruction = 1;
  s.require("false obstruction", !verify(m, {3, 3, 31}, w));
  w.obstruction = 64;
  s.require("malformed obstruction", !verify(m, {3, 3, 31}, w));
  Flag sets{3, 5, 9};
  auto good = transversals(m, sets);
  s.require("star of three edges", good.unit_degree() && verify(m, sets, good));
  auto bad = good;
  bad.choices.front()[0] = 0;
  s.require("forbidden label reused", !verify(m, sets, bad));
  bad = good;
  bad.choices.front()[0] = 4;
  s.require("label outside set", !verify(m, sets, bad));
  bad = good;
  bad.choices.clear();
  s.require("missing matchings", !verify(m, sets, bad));
  rejects(s, "missing simplices", [&] { transversals(m, {3, 5}); });
  rejects(s, "empty simplex", [&] { simplex(m, 0); });
}

static void families(Suite& s) {
  for (auto& m : models()) {
    Chow r(m);
    Q t(2, 3);
    for (auto mode : {Family::corank, Family::complement, Family::all_subsets}) {
      auto fitted = r.divisor(polarization(m, t, mode));
      auto expected = r.zero(1);
      for (Mask f = 1; f <= m.all(); ++f)
        if (mode == Family::all_subsets || m.flat(f)) {
          auto exp = mode == Family::corank ? m.rank() - m.rank(f) : m.labels() - std::popcount(f);
          expected = r.add(expected, r.divisor(simplex(m, f)), morphe::arithmetic::pow(t, exp));
        }
      s.require("direct simplex sum agrees", expected == fitted);
      // The full degree-one signature for the large Vámos example is
      // checked separately. For the three fractional parameter choices,
      // also compare their positive volumes by the fan calculation.
      if (r.dimension(1) > 50) {
        auto degree = r.degree(r.power(fitted, r.dimension()));
        s.require("positive volume by both algorithms",
                  degree.sign() > 0 &&
                      degree == integral(m, std::vector<Heights>(m.dimension(), polarization(m, t, mode))));
      } else if (m.dimension() >= 2) {
        s.require("positive polarization", hodge(r, 1, fitted).relations());
      }
    }
    auto flats = r.divisor(polarization(m, t, Family::complement));
    auto all = r.divisor(polarization(m, t, Family::all_subsets));
    if (m.rank() == m.labels()) s.require("Boolean agreement", flats == all);
  }
  auto m = braid(4);
  Chow r(m);
  s.require("nonflat contributions matter",
            r.divisor(polarization(m, 1, Family::complement)) != r.divisor(polarization(m, 1, Family::all_subsets)));
  rejects(s, "singular parameter", [&] { polarization(m, 0); });
}
int main() {
  Suite s;
  criterion(s);
  families(s);
  return s.done();
}
