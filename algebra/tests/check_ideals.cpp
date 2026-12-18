#include <morphe/algebra/ideals.hpp>
#include <morphe/check.hpp>
using namespace morphe::algebra::ideals;

int main() {
  morphe::Suite s;
  auto rejects = [&](const char* name, auto f) {
    try {
      f();
      s.require(name, false);
    } catch (const std::exception&) {
      s.require(name, true);
    }
  };
  for (auto order : {Order::lex, Order::grevlex}) {
    Ring r{2, order};
    Polynomial one(r, 1), z(r);
    auto x = Polynomial::variable(r, 0), y = Polynomial::variable(r, 1);
    Polys eq{x * y - one, y * y - x, z, Q(2) * (x * y - one)};
    auto b = groebner(r, eq);
    s.require("all critical pairs and both ideal inclusions", verify(b, eq));
    if (order == Order::lex) {
      s.require("lex basis, triangular shape", b.elements == Polys{x - y * y, y * y * y - one});
      auto a = Polynomial::variable({1, Order::lex}, 0);
      s.require("eliminate x", eliminate_prefix(b, 1, Order::lex) == Polys{a * a * a - Polynomial(a.ring(), 1)});
    } else
      s.require("grevlex basis", b.elements == Polys{x * x - y, x * y - one, y * y - x});
    auto target = Q(3, 7) * (x * x * x - one) + y * y * y - one;
    auto d = b.reduce(target);
    s.require("ideal witness in original coordinates", d.remainder.is_zero() && combine(d.coefficients, eq, r) == target);
    auto e = b.reduce(y * target + x);
    s.require("remainder plus witness",
              !e.remainder.is_zero() && combine(e.coefficients, eq, r) + e.remainder == y * target + x);
    auto q = quotient(b);
    s.equal("degree of intersection", q.standard.size(), size_t(3));
    auto X = q.variables[0], Y = q.variables[1];
    s.require("quotient multiplication satisfies equations", X * Y == X.identity(3) && Y * Y == X && X * Y == Y * X);
    s.require("saturation removes entire component", saturate({x * x * y, x * y * y}, x) == Polys{y});
    s.require("saturation by zero", saturate({x}, z) == Polys{one});
    auto cusp = y * y - x * x * x;
    s.equal("tangent at cusp", tangent_dimension({cusp}, {0, 0}), size_t(2));
    s.equal("tangent away from cusp", tangent_dimension({cusp}, {1, -1}), size_t(1));
    auto singular = singular_hypersurface(cusp);
    s.require("nonreduced singular scheme",
              singular.elements == Polys{x * x, y} && quotient(singular).standard.size() == 2);
    s.require("smooth conic", singular_hypersurface(y * y + x * x - one).elements == Polys{one});
    auto no = groebner(r, {x * y - one, x});
    s.require("inconsistent equations have a unit certificate",
              verify(no, {x * y - one, x}) && no.elements == Polys{one} && quotient(no).standard.empty());
    rejects("positive dimension", [&] { quotient(groebner(r, {x * y})); });
    rejects("dimension guard", [&] { quotient(b, 2); });
    rejects("off variety", [&] { tangent_dimension({cusp}, {1, 0}); });
    rejects("exponent overflow", [&] { (void)(Polynomial::term(r, {~0U, 0}) * x); });
    rejects("zero divisor", [&] { divide(x, {z}); });
    b.certificates[0][0] = b.certificates[0][0] + one;
    s.require("reject tampered proof", !verify(b, eq));
  }
  Ring r{3, Order::lex};
  auto x = Polynomial::variable(r, 0), y = Polynomial::variable(r, 1), z = Polynomial::variable(r, 2);
  Polys eq{x * x - y, x * x * x - z};
  auto b = groebner(r, eq);
  auto u = Polynomial::variable({2}, 0), v = Polynomial::variable({2}, 1);
  s.require("implicitize parametrized cusp", verify(b, eq) && eliminate_prefix(b, 1) == Polys{u * u * u - v * v});
  b.certificates[0][0] = u;
  s.require("reject different ring in witness", !verify(b, eq));
  s.require("reject different ring in inputs", !verify(groebner(r, eq), {u, v}));
  rejects("invalid basis for quotient", [&] { quotient(Basis{{1}, 0, {Polynomial::variable({65}, 64)}, {}}); });
  rejects("invalid basis for elimination",
          [&] { eliminate_prefix(Basis{{65, Order::lex}, 0, {Polynomial({1, Order::lex}, 1)}, {}}, 65); });
  return s.done();
}
