#include <morphe/algebra/exterior.hpp>
#include <morphe/check.hpp>
using namespace morphe::algebra::exterior;
using M = Multivector;

int main() {
  morphe::Suite s;
  auto rejects = [&](auto f) {
    try {
      f();
      return false;
    } catch (const std::exception&) {
      return true;
    }
  };
  Matrix g(3, 3);
  g(0, 1) = g(1, 0) = 1;
  g(2, 2) = Q(3, 2);
  g(0, 2) = g(2, 0) = -1;
  Clifford c(g);
  auto x = M::basis(3, 0), y = M::basis(3, 1), z = M::basis(3, 2), I = M::blade(3, 7);
  auto xy = wedge(x, y), yz = wedge(y, z);
  s.require("basis orientation", xy == M::blade(3, 3) && wedge(y, x) == Q(-1) * xy && wedge(xy, z) == I);
  s.require("alternation", wedge(x + y, x + y).is_zero());
  s.require("regressive meet", regressive(xy, yz) == y);
  s.require("isotropic pair", c.product(x, x).is_zero() && c.product(x, y) == xy + M(3, 1));
  s.require("graded Leibniz rule", c.contract(x, yz) == z + y);
  s.require("sheared frame", c.product(xy, z) == I + y);
  s.require("Gram determinant on bivectors", c.pairing(xy, xy) == Q(-1));
  s.require("volume square", c.product(I, I) == M(3, -g.determinant()));
  auto normal = x + y;
  s.require("reflection swaps null lines", c.reflect(normal, x) == Q(-1) * y);
  s.require("reflect on all grades", c.reflect(normal, xy) == Q(-1) * xy && c.reflect(normal, I) == Q(-1) * I);
  auto mixed = x + xy + I;
  s.require("reverse involution", mixed.reverse().reverse() == mixed && mixed.reverse() == x - xy - I);
  s.require("grading involution", mixed.involute() == xy - x - I && mixed.grade(2) == xy);
  s.require("two reflections", c.reflect(normal, c.reflect(normal, mixed)) == mixed);
  s.require("reject null normal", rejects([&] { c.reflect(x, z); }));
  s.require("contraction grade", rejects([&] { c.contract(xy, x); }));
  s.require("space mismatch", rejects([&] { wedge(I, M(2)); }));
  Matrix singular(3, 3);
  singular(0, 0) = 1;
  singular(0, 1) = singular(1, 0) = 1;
  singular(1, 1) = 1;
  for (const auto& gram : {g, Matrix::identity(3), singular, Matrix(3, 3)}) {
    Clifford a(gram);
    bool associative = true, anti = true, pairing = true, dual = true, sym = true, complements = true;
    for (unsigned i = 0; i < 8; ++i) {
      auto p = M::blade(3, i);
      complements = complements && complement(complement(p), true) == p && wedge(p, complement(p)) == I;
      dual = dual && a.hodge(a.hodge(p)) == gram.determinant() * p;
      for (unsigned j = 0; j < 8; ++j) {
        auto q = M::blade(3, j);
        auto pq = a.product(p, q);
        if (p.homogeneous(1) && q.homogeneous(1))
          sym = sym && pq + a.product(q, p) == M(3, Q(2) * gram(std::countr_zero(i), std::countr_zero(j)));
        anti = anti && pq.reverse() == a.product(q.reverse(), p.reverse());
        if (std::popcount(i) == std::popcount(j)) pairing = pairing && wedge(p, a.hodge(q)) == a.pairing(p, q) * I;
        for (unsigned k = 0; k < 8; ++k) {
          auto r = M::blade(3, k);
          associative = associative && a.product(pq, r) == a.product(p, a.product(q, r));
        }
      }
    }
    s.require("Clifford relations", sym);
    s.require("all basis triples associate", associative);
    s.require("reversion reverses order", anti);
    s.require("Hodge duality", pairing);
    s.require("Hodge square", dual);
    s.require("oriented complements", complements);
  }
  Matrix f(4, 3);
  f(0, 0) = 2;
  f(1, 0) = -3;
  f(2, 1) = 4;
  f(3, 0) = 5;
  f(3, 1) = 7;
  f(0, 2) = 2;
  f(1, 2) = 1;
  s.require("induced map preserves wedge", exterior_power(f, xy) == wedge(exterior_power(f, x), exterior_power(f, y)));
  s.require("composition",
            exterior_power(f.transpose(), exterior_power(f, mixed)) == exterior_power(f.transpose() * f, mixed));
  s.require("top exterior power", exterior_power(g, I) == g.determinant() * I);
  Clifford target(Matrix::identity(4)), source(f.transpose() * f);
  s.require("metric pullback intertwines Clifford products",
            exterior_power(f, source.product(mixed, x + yz)) ==
                target.product(exterior_power(f, mixed), exterior_power(f, x + yz)));
  for (unsigned i = 0; i < 16; ++i) {
    auto a = M::blade(4, i);
    unsigned k = std::popcount(i);
    s.require("Euclidean star square", target.hodge(target.hodge(a)) == Q((k * (4 - k)) % 2 ? -1 : 1) * a);
  }
  auto u = exterior_power(f, xy), w = exterior_power(f, I);
  s.require("recover nonconsecutive pivot chart",
            factor(u) && factor(u)->recompose() == u && factor(u)->columns.cols == 2);
  s.require("trivector factors", factor(w) && factor(w)->recompose() == w);
  s.require("Grassmann quadric", !factor(M::blade(4, 3) + M::blade(4, 12)));
  s.require("nonprojective inputs", !factor(M(4)) && !factor(mixed));
  s.require("scalar blade", factor(M(4, 3))->recompose() == M(4, 3));
  const auto top = M::basis(64, 63);
  s.require("highest bit", wedge(top, M::basis(64, 0)).coefficient((Mask(1) << 63) | 1) == Q(-1));
  s.require("64 dimensional complement", complement(complement(top), true) == top);
  s.require("too many generators", rejects([] { M m(65); }));
  s.require("bad bit index", rejects([] { M::basis(65, 64); }));
  s.require("blade mask outside dimension", rejects([] { M::blade(3, 8); }));
  g(0, 1) = 0;
  s.require("asymmetric metric", rejects([&] { Clifford bad(g); }));
  s.require("nonsquare metric", rejects([&] { Clifford bad(f); }));
  f.a.pop_back();
  s.require("truncated coefficients", rejects([&] { exterior_power(f, xy); }));
  return s.done();
}
