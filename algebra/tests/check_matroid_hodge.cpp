#include "matroid_cases.hpp"

static void theorem(Suite& s) {
  auto batch = models();
  batch.push_back(Matroid::uniform(5, 5));
  for (auto& m : batch) {
    Chow r(m);
    auto e = r.divisor(ample(m));
    for (Index q = 0; q <= m.dimension() / 2; ++q) {
      auto h = hodge(r, q, e);
      s.require("Poincare perfect pairing", h.duality() && h.pairing == r.pairing(m.dimension() - q).transpose());
      s.require("hard Lefschetz", h.hard());
      s.require("Hodge-Riemann", h.positive() && h.relations());
      s.require("full certificate", verify(r, e, h));
      auto l = r.power(e, m.dimension() - 2 * q + 1);
      auto next = r.multiplication(l, q);
      s.require("primitive kernel", next.rank() + h.primitive.cols == next.cols && (next * h.primitive).is_zero());
      s.require("expected primitive dimension", h.primitive.cols == r.dimension(q) - (q ? r.dimension(q - 1) : 0));
      s.require("positive primitive rank",
                h.primitive_inertia == morphe::algebra::ideals::Inertia{h.primitive.cols, 0, 0});
    }
    auto a = r.divisor(alpha(m)), b = r.divisor(beta(m));
    auto x = mixed(r, a, b);
    s.require("log concave reduced coefficients", x.log_concave() && x.degrees == reduced_degrees(r));
    Q value = 0, t = 1;
    for (auto& c : x.volume) {
      value += c * t;
      t *= Q(3, 2);
    }
    auto combined = r.add(a, b, Q(3, 2));
    s.require("binomial expansion", value == r.degree(r.power(combined, m.dimension())));
  }
}

static void mixed_signatures(Suite& s) {
  auto m = Matroid::uniform(5, 5);
  Chow r(m);
  auto e = r.divisor(ample(m));
  auto g = r.divisor(permutahedral(m, {0, 1, 3, 7, 15}));
  auto h = hodge(r, 1, r.product(g, e), g);
  s.require("mixed primitive positivity", h.relations() && verify(r, r.product(g, e), g, h));
  auto two = hodge(r, 2, e);
  s.require("middle signature", two.inertia == morphe::algebra::ideals::Inertia{41, 25, 0});
  s.require("middle primitive", two.primitive.cols == 40);
  auto unsigned_class = r.divisor(alpha(m));
  auto weak = hodge(r, 1, unsigned_class);
  s.require("nef boundary may fail Lefschetz", !weak.hard() && verify(r, unsigned_class, weak));
  auto zero = hodge(r, 1, r.zero(1));
  s.require("zero polarizer", !zero.hard() && !zero.positive() && !zero.relations() && verify(r, r.zero(1), zero));
  auto other = Chow(Matroid::uniform(4, 4));
  auto neg = other.add(other.zero(1), other.divisor(ample(other.matroid())), -1);
  auto wrong = hodge(other, 0, neg);
  s.require("negative polarization", wrong.hard() && !wrong.positive() && verify(other, neg, wrong));
  auto signed_degrees = mixed(other, neg, neg);
  s.require("negative sequence", !signed_degrees.log_concave());
}

static void guards(Suite& s) {
  auto m = braid(4);
  Chow r(m);
  auto e = r.divisor(ample(m));
  auto h = hodge(r, 1, e);
  auto bad = h;
  bad.primitive.a.clear();
  s.require("malformed kernel", !verify(r, e, bad));
  bad = h;
  bad.primitive(0, 0) += 1;
  s.require("incorrect kernel coordinates", !verify(r, e, bad));
  bad = h;
  bad.form(0, 0) += 1;
  s.require("tampered Gram", !verify(r, e, bad));
  bad = h;
  bad.inertia.positive = 100;
  s.require("incorrect signature", !verify(r, e, bad));
  bad = h;
  bad.lefschetz(0, 0) = 0;
  s.require("incorrect power", !verify(r, e, bad));
  bad = h;
  bad.grade = 99;
  s.require("wrong degree", !verify(r, e, bad));
  rejects(s, "outside lower half", [&] { hodge(r, 2, e); });
  rejects(s, "invalid multiplier", [&] { hodge(r, 1, e, e); });
  rejects(s, "invalid polarizer", [&] { hodge(r, 0, r.unit()); });
  rejects<std::length_error>(s, "matrix budget", [&] {
    Chow limited(m, {100, 1000, 10000, 20});
    hodge(limited, 1, e);
  });
}

int main() {
  Suite s;
  theorem(s);
  mixed_signatures(s);
  guards(s);
  return s.done();
}
