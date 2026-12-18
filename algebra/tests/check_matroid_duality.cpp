#include "matroid_cases.hpp"

static void correspondence(Suite& s) {
  for (auto& m : models()) {
    Chow r(m);
    auto top = fundamental(m);
    s.require("unit fundamental class", cycle_of(r, r.unit()) == top && class_of(r, top) == r.unit());
    auto point = Cycle{0, {{{}, Q(-2, 7)}}};
    s.require("signed zero-cycle", r.degree(class_of(r, point)) == Q(-2, 7));
    auto empty = Cycle{0, {}};
    s.require("empty zero-cycle", class_of(r, empty).zero());
    if (!m.dimension()) continue;
    auto h = ample(m);
    auto expected = intersect(m, top, h);
    auto e = r.divisor(h);
    s.require("fan and divisor class", cycle_of(r, e) == expected);
    s.require("coordinate recovery", class_of(r, expected) == e);
    if (m.dimension() >= 2) {
      auto x = test_divisor(m);
      auto product = r.product(e, r.divisor(x));
      auto cycle = intersect(m, expected, x);
      s.require("intersection action", cycle_of(r, product) == cycle);
      s.require("signed pairing recovery", class_of(r, cycle) == product);
    }
  }
}
static void arbitrary(Suite& s) {
  Chow r(Matroid::uniform(4, 4));
  for (Index q = 0; q <= r.dimension(); ++q) {
    auto x = r.zero(q);
    for (Index j = 0; j < x.coefficients.size(); ++j)
      x.coefficients[j] = Q(static_cast<int>(j) - 3, static_cast<int>(j) + 1);
    auto c = cycle_of(r, x);
    s.require("balanced arbitrary class", balanced(r.matroid(), c));
    s.require("arbitrary rational round trip", class_of(r, c) == x);
  }
  auto bad = fundamental(r.matroid());
  bad.cones.erase(bad.cones.begin());
  rejects(s, "unbalanced sparse input", [&] { class_of(r, bad); });
  rejects(s, "negative dimension", [&] { cycle_of(r, r.zero(5)); });
  rejects<std::length_error>(s, "insufficient cone budget", [&] { cycle_of(r, r.unit(), {1}); });
  rejects<std::length_error>(s, "inverse too large", [&] {
    Chow limited(Matroid::uniform(4, 4), {1000, 1000, 10000, 200});
    class_of(limited, Cycle{2, {}});
  });
}
int main() {
  Suite s;
  correspondence(s);
  arbitrary(s);
  return s.done();
}
