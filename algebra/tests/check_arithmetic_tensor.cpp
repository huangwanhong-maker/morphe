#include <morphe/algebra/arithmetic_tensor.hpp>
#include <morphe/check.hpp>
#include <cmath>
using namespace morphe::algebra::tensor;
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
  Placement triangle{{0, 0}, {3, 0}, {0, 4}};
  SharedIndices y(triangle, {{{0, 1, 2}, 2}}), u(triangle, {{{0, 1}, 2}, {{0, 2}, 2}, {{1, 2}, 2}});
  auto t = y.expand();
  s.require("shared bit cost on 3-4-5 triangle", y.cost().lo == 6 && y.cost().hi == 6);
  s.require("matrix multiplication form", u.cost().lo == 12 && u.expand().norm_squared() == 8);
  s.require("copying a wire charges the detour", y.cost().lo - SharedIndices(triangle, {{{1, 2}, 2}}).cost().hi == 1);
  s.require("degenerate hull", delta({{1, 1}, {1, 2}, {1, 2}, {1, 5}}).lo == 4 && delta({{2, 2}}).hi == 0);
  s.require("interior point", delta({{0, 0}, {3, 0}, {0, 4}, {1, 1}}).lo == 6);
  s.require("non-binary logarithm", log_bounds(3).lo < Q::parse("15849625007214/10000000000000") &&
                                        log_bounds(3).hi > Q::parse("15849625007210/10000000000000"));
  bool ok = true;
  for (int k = 1; k <= 120; k++) {
    Q x(k + 7, 7);
    auto d = root_bounds(x, 20);
    auto a = log_bounds(x, 8);
    ok &= d.lo * d.lo <= x && x <= d.hi * d.hi &&
          morphe::arithmetic::pow(Q(2), (a.lo * 256).numerator().to_int64()) <= morphe::arithmetic::pow(x, 256) &&
          morphe::arithmetic::pow(Q(2), (a.hi * 256).numerator().to_int64()) >= morphe::arithmetic::pow(x, 256);
  }
  s.require("rational square and logarithm bounds by powering", ok);
  auto wires = u.expand();
  for (Shape cut : std::vector<Shape>{{0}, {1}, {2}, {0, 2}, {2, 1}, {}, {0, 1, 2}}) {
    s.require("symbolic cut agrees with dense elimination", Z(wires.flatten(cut).rank()) == u.cut_rank(cut));
  }
  auto labels = std::vector<Diagonal>(98, {{0, 2}, 2});
  SharedIndices big(triangle, labels);
  s.require("symbolic capacities exceed machine range", big.cut_rank({0}) == binary_unit(98) && big.cost().lo == 392);
  rejects("dense overflow", [&] { big.expand(); });
  rejects("budget guard", [&] { u.expand(63); });
  rejects("repeated site", [&] { SharedIndices(triangle, {{{0, 0}, 4}}); });
  auto c = grouped_product(t, t);
  auto sum = direct_sum(t, t);
  s.require("site grouping and block diagonal", c == sum && sum == SharedIndices(triangle, {{{0, 1, 2}, 4}}).expand());
  Matrix merge(2, 4);
  merge(0, 0) = merge(1, 3) = 1;
  s.require("joint local restriction", c.restrict_by({merge, merge, merge}) == t);
  Matrix mix(3, 2);
  mix.a = {1, 0, 0, 1, 1, -1};
  s.require("rectangular mode map", t.map(1, mix).flatten({1}) == mix * t.flatten({1}));
  s.require("multi-leg contraction", contract(t, t, {2, 0}, {1, 2}) == Tensor({2, 2}, {1, 0, 0, 1}));
  s.require("scalar contraction", contract(t, t, {0, 1, 2}, {0, 1, 2})[0] == 2);
  rejects("duplicate mode", [&] { t.flatten({1, 1}); });
  rejects("wrong map", [&] { t.map(0, merge); });
  // U and Y in section 1.2 have identical one-site ranks.
  Tensor small({3, 3, 3});
  for (size_t i = 1; i < 3; i++)
    small.at({i, i, 0}) = small.at({i, 0, i}) = small.at({0, i, i}) = 1;
  for (size_t i = 0; i < 3; i++)
    s.equal("little CW one-site rank", small.flatten({i}).rank(), size_t(3));
  SharedIndices line({{0, 0}, {1, 0}}, {{{0, 1}, 8}});
  Tensor z = line.expand(), g(z.shape());
  auto exact = two_errors(line, z, g, 0, 4);
  s.require("equation 1.1", exact.alpha.hi == 0 && exact.beta == 0 && exact.spectral_lower &&
                                *exact.spectral_lower == 3 - log_bounds(3).hi);
  g[0] = 64;
  z[0] -= 64;
  z[1] = Q(1, 4);
  auto finite = two_errors(line, z, g, 2, 6);
  s.require("separate congruence and norm errors",
            finite.relative_squared == Q(1, 128) && finite.beta == Q(1, 4) && finite.spectral_lower.has_value());
  rejects("grid violation", [&] { two_errors(line, z, g, 1, 6); });
  rejects("divisibility violation", [&] { two_errors(line, z, g, 2, 7); });
  rejects("zero q", [&] { two_errors(line, z, g, 2, 0); });
  z[2] = 4;
  s.require("no inference when loss too large", !two_errors(line, z, g, 2, 6).spectral_lower);
  // Equal cut ranks for little CW and D(1024). The sum of the
  // three restricted wires has a strictly smaller spectral upper bound.
  std::vector<SharedIndices> sources;
  for (Shape edge : std::vector<Shape>{{0, 1}, {0, 2}, {1, 2}})
    sources.emplace_back(triangle, std::vector<Diagonal>{{edge, 1023}});
  s.require("cost separates equal cut ranks", sum_upper(sources) < SharedIndices(triangle, {{{0, 1, 2}, 1024}}).cost().lo);
  return s.done();
}
