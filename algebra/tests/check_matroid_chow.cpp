#include "matroid_cases.hpp"

static void ring(Suite& s) {
  for (auto& m : models()) {
    Chow r(m);
    bool standard = true;
    for (Index q = 0; q <= m.dimension(); ++q)
      for (Index j = 0; j < r.dimension(q); ++j) {
        auto& word = r.basis(q)[j];
        standard = standard && r.monomial(word) == r.generator(q, j);
        Mask lower = 0;
        for (Index a = 0, b = 0; a < word.size(); a = b) {
          b = a + 1;
          while (b < word.size() && word[b] == word[a])
            ++b;
          standard = standard && b - a < m.rank(word[a]) - m.rank(lower);
          lower = word[a];
        }
      }
    s.require("standard basis", standard);
    bool linear = true, pairs = true;
    auto alpha0 = r.divisor(alpha(m));
    auto beta0 = r.divisor(beta(m));
    for (Index i = 0; i < m.labels(); ++i) {
      auto sum = r.zero(1);
      for (auto f : m.flats())
        if (f & (Mask(1) << i)) sum = r.add(sum, r.monomial({f}));
      linear = linear && sum.zero() && r.divisor(alpha(m, i)) == alpha0 && r.divisor(beta(m, i)) == beta0;
    }
    s.require("linear ideal", linear);
    for (auto a : m.flats())
      for (auto b : m.flats())
        if ((a & b) != a && (a & b) != b) pairs = pairs && r.product(r.monomial({a}), r.monomial({b})).zero();
    s.require("incomparables", pairs);
    s.require("degree of alpha", r.degree(r.power(alpha0, m.dimension())) == Q(1));
    s.require("vanishing above top", r.power(beta0, m.rank()).zero());
    s.require("empty product", r.monomial({}) == r.unit() && r.power(alpha0, 0) == r.unit());
    auto top = fundamental(m);
    bool flags = true;
    for (auto& [flag, w] : top.cones)
      flags = flags && r.degree(r.monomial(flag)) == w;
    s.require("all maximal flags have degree one", flags);
    auto powers = reduced_degrees(r);
    auto mu = m.reduced_numbers();
    bool right = true;
    for (Index i = 0; i < powers.size(); ++i)
      right = right && powers[i] == Q(mu[i]);
    s.require("characteristic from products", right);
    auto test = r.divisor(test_divisor(m)), a = r.divisor(ample(m));
    s.require("associativity", r.product(r.product(a, test), beta0) == r.product(a, r.product(test, beta0)));
    s.require("reversed mixed products", r.product(a, test) == r.product(test, a));
    auto vol = mixed(r, a, test);
    s.require("degree zero divisor graded", r.product(r.unit(), test) == test);
    std::vector<Heights> h(m.dimension(), ample(m));
    for (Index k = 0; k <= m.dimension(); ++k) {
      s.require("independent signed products", vol.degrees[k] == integral(m, h));
      if (k < m.dimension()) h[k] = test_divisor(m);
    }
  }
}

static void exhaustive(Suite& s) {
  auto m = Matroid::uniform(5, 4);
  Chow r(m);
  // Compare direct straightening against all choices of two-factor
  // subproduct. This exercises newly introduced incomparable factors.
  bool same = true;
  for (auto a : m.flats())
    if (a)
      for (auto b : m.flats())
        if (b)
          for (auto c : m.flats())
            if (c) {
              auto word = r.monomial({a, b, c});
              same = same && r.product(r.monomial({b}), r.monomial({c, a})) == word;
            }
  s.require("triple product confluence", same);
  s.require("U45 Hilbert", r.hilbert() == Sizes({1, 21, 21, 1}));
  s.require("Vámos Hilbert", Chow(vamos()).hilbert() == Sizes({1, 70, 70, 1}));
  s.require("Boolean Eulerian dimensions", Chow(Matroid::uniform(5, 5)).hilbert() == Sizes({1, 26, 66, 26, 1}));
  s.require("Fano Hilbert", Chow(fano()).hilbert() == Sizes({1, 8, 1}));
}

static void guards(Suite& s) {
  auto m = braid(4);
  Chow r(m);
  rejects(s, "empty flat", [&] { r.monomial({0}); });
  rejects(s, "nonflat", [&] { r.monomial({3}); });
  rejects(s, "degree mismatch", [&] { r.add(r.unit(), r.zero(1)); });
  rejects(s, "malformed vector", [&] { r.product(r.unit(), {1, {}}); });
  rejects(s, "wrong top", [&] { r.degree(r.unit()); });
  rejects(s, "invalid pairing", [&] { r.pairing(3); });
  rejects<std::length_error>(s, "degree overflow", [&] { r.product(r.zero(Index(-1)), r.zero(1)); });
  rejects<std::length_error>(s, "basis limit", [&] { Chow ring(m, {1}); });
  rejects<std::length_error>(s, "memo limit", [&] {
    Chow ring(m, {100, 0});
    ring.monomial({1});
  });
  rejects<std::length_error>(s, "term limit", [&] {
    Chow ring(m, {100, 100, 0});
    ring.monomial({1});
  });
  rejects<std::length_error>(s, "dense matrix limit", [&] {
    Chow ring(m, {100, 100, 100, 1});
    ring.pairing(1);
  });
  rejects<std::length_error>(s, "flat traversal limit", [&] { Chow ring(m, {100, 100, 100, 100, 1}); });
}
int main() {
  Suite s;
  ring(s);
  exhaustive(s);
  guards(s);
  return s.done();
}
