#include <morphe/algebra/polynomial_matrix.hpp>
#include <morphe/check.hpp>
#include <random>

using namespace morphe::algebra::polynomial_matrix;

namespace {
template <class F> bool rejects(F f) {
  try {
    f();
  } catch (const std::exception&) {
    return true;
  }
  return false;
}
} // namespace
int main() {
  morphe::Suite s;
  const auto x = Poly::x();
  const auto a = x - 2, b = x + 3, c = x * x + 1;
  const auto f = 3 * a * b * b * c * c * c * c;
  const auto split = square_free(f);
  s.require("separate multiplicities", split.size() == 3 && split[0].first == a && split[0].second == 1 &&
                                           split[1].first == b && split[1].second == 2 && split[2].first == c &&
                                           split[2].second == 4);
  s.require("derivative repeated factors", gcd(f, f.derivative()) == b * c * c * c);
  s.require("square-free unit", square_free(3).empty());
  auto [q, r] = divide(x * x * x + 3, 2 * x + 1);
  s.require("Euclidean division", q * (2 * x + 1) + r == x * x * x + 3 && r == Q(23, 8));
  auto bez = extended_gcd((x + 1) * c, (x - 1) * c);
  s.require("Bezout coefficients", bez.gcd == c && bez.left * ((x + 1) * c) + bez.right * ((x - 1) * c) == c);
  s.require("Bezout boundary", extended_gcd(0, -2 * a).gcd == a && extended_gcd(0, 0).gcd.is_zero());
  s.require("exact quotient", exact_quotient(f, 3 * b * b * c * c * c * c) == a);
  s.require("evaluation", f.at(2).is_zero() && (x * x + x).at(Q(1, 3)) == Q(4, 9));
  const auto u = 3 * x * x * x * x * x + 2 * x * x - 7 * x + 5, v = x * x * x + 2 * x + 11;
  s.require("Sylvester resultant vs SymPy", resultant(u, v) == Q(2815492) && resultant(v, u) == Q(-2815492));
  s.require("nonmonic discriminant vs SymPy", discriminant(u) == Q(147649149));
  s.require("common root", resultant(a * b, a * c).is_zero() && discriminant(f).is_zero());
  s.require("constant resultant", resultant(3, v) == Q(27) && resultant(v, 2) == Q(8));
  s.require("linear discriminant", discriminant(4 * x + 7) == Q(1));
  s.require("division rejected", rejects([&] { divide(f, Poly{}); }) && rejects([&] { exact_quotient(f, x); }));
  s.require("no zero decomposition", rejects([] { square_free(0); }));
  PolynomialMatrix rectangular(3, 4);
  rectangular.a = {x * x + x, x + 1, x * x - 1, 1 + x, -x * x - 1, x - 1, x - 1, x * x + 3, x, x * x, 2 * x, x * x * x};
  const auto smith_rect = smith(rectangular);
  s.require("rectangular Smith certificate", verify(rectangular, smith_rect));
  s.require("invariant factors vs SymPy", smith_rect.rank == 3 && smith_rect.diagonal(0, 0) == 1 &&
                                              smith_rect.diagonal(1, 1) == 1 && smith_rect.diagonal(2, 2) == x * x + x);
  PolynomialMatrix input(3, 3);
  input(1, 1) = a;
  input(0, 0) = b;
  auto d = smith(input);
  s.require("non-dividing diagonal needs a second reduction", verify(input, d) && d.rank == 2 && d.diagonal(0, 0) == 1 &&
                                                                  d.diagonal(1, 1) == a * b && d.diagonal(2, 2).is_zero());
  auto bad = d;
  bad.rank = 1;
  s.require("false rank", !verify(input, bad));
  bad = d;
  bad.left_inverse(0, 0) += x;
  s.require("corrupted inverse", !verify(input, bad));
  bad = d;
  bad.diagonal(1, 0) = 1;
  s.require("off-diagonal corruption", !verify(input, bad));
  bad = d;
  bad.right.a.pop_back();
  s.require("malformed transform", !verify(input, bad));
  for (size_t n = 0; n <= 4; ++n) {
    PolynomialMatrix zero(0, n);
    s.require("zero dimension", verify(zero, smith(zero)) && verify(zero.transpose(), smith(zero.transpose())));
  }
  // Generate arbitrary presentations with known invariant factors via
  // elementary row and column operations over Q[x].
  std::mt19937 rng(124);
  bool ok = true;
  for (int trial = 0; trial < 80; ++trial) {
    PolynomialMatrix start(4, 5);
    start(0, 0) = a;
    start(1, 1) = a * b;
    start(2, 2) = a * b * c;
    auto m = start;
    for (int t = 0; t < 9; ++t) {
      unsigned i = rng() % 4, j = (i + 1 + rng() % 3) % 4;
      auto coefficient = Poly(Q(int(rng() % 7) - 3, 3)) + (rng() % 2 ? x : Poly{});
      if (t % 2)
        for (size_t k = 0; k < m.cols; ++k)
          m(i, k) += coefficient * m(j, k);
      else
        for (size_t k = 0; k < m.rows; ++k)
          m(k, j + 1) += coefficient * m(k, i + 1);
    }
    auto form = smith(m);
    ok &= verify(m, form) && form.diagonal == start;
  }
  s.require("80 singular rectangular presentations with known torsion", ok);
  return s.done();
}
