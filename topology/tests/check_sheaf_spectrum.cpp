#include "sheaf_cases.hpp"

static void generalized(Suite& suite) {
  auto t = square();
  auto spectrum = s::laplacian(t, 2, 3, 1).spectrum();
  auto pair = spectrum.count(2);
  suite.require("double eigenvalue", pair.below == 0 && pair.equal == 2 && pair.above == 2);
  suite.require("expected characteristic",
                spectrum.characteristic() == std::vector<Q>({1, Q(-64, 5), Q(292, 5), -112, Q(384, 5)}));
  std::vector<Q> roots = {2, 2, 4, Q(24, 5)};
  for (Index j = 0; j < 4; ++j) {
    auto b = spectrum.bracket(j, 15);
    suite.require("exact root enclosed", b.lower <= roots[j] && roots[j] <= b.upper);
    suite.require("contraction", b.upper - b.lower <= Q(64, 5 * 32768));
    suite.require("inertia certificate", spectrum.encloses(j, b));
    suite.require("rational point certificate", spectrum.encloses(j, {roots[j], roots[j]}));
  }
  suite.require("invalid bracket", !spectrum.encloses(0, {2, 1}) && !spectrum.encloses(0, {4, 4}));
  suite.require("invalid index", !spectrum.encloses(4, {0, 5}));
  rejects<std::out_of_range>(suite, "out of spectrum", [&] { spectrum.bracket(4); });
  auto a = s::laplacian(sensors(), 0, 1, 0).spectrum();
  suite.require("nullity", a.bracket(0).exact() && a.bracket(0).lower == Q(0));
  suite.require("trace exact for rank one", a.bracket(1).exact() && a.bracket(1).lower == Q(9, 5));
  auto b = s::laplacian(sensors(), 0, 2, 0).spectrum();
  suite.require("irrational pair", b.characteristic() == std::vector<Q>({1, Q(-107, 29), Q(12, 29)}));
  auto interval = b.bracket(0, 12);
  suite.require("smallest root", interval.lower == Q(107, 928) && interval.upper == Q(13803, 118784));
  suite.require("midpoint root", s::Spectrum(diagonal({2, 2}), Matrix::identity(2)).bracket(1, 1).exact());

  Q tiny = 1;
  for (int i = 0; i < 100; ++i)
    tiny /= 2;
  s::Spectrum small(diagonal({0, 2 * tiny, 3}), diagonal({2, 2, 3}));
  suite.require("strict positivity below floating-point resolution", small.nullity() == 1 && small.count(tiny).equal == 1);
  auto narrow = small.bracket(1, 110);
  suite.require("110-bit bracket separates", narrow.lower > Q(0) && narrow.lower <= tiny && tiny <= narrow.upper);
  s::Spectrum empty(Matrix(0, 0), Matrix(0, 0));
  suite.require("zero space",
                empty.nullity() == 0 && empty.characteristic() == std::vector<Q>{1} && empty.green().is_zero());
}

static void units(Suite& suite) {
  auto l = s::laplacian(compression(), 0, 1, 1);
  auto a = l.spectrum();
  auto basis = diagonal({1, 3, Q(1, 10)});
  basis(0, 1) = 2;
  basis(0, 2) = -3;
  basis(1, 2) = 4;
  s::Spectrum b(basis.transpose() * a.form() * basis, basis.transpose() * a.metric() * basis);
  suite.require("basis invariant", a.characteristic() == b.characteristic());
  suite.require("characteristic", b.characteristic() == std::vector<Q>({1, Q(-61, 12), Q(25, 4), 0}));
  suite.require("similarity", basis * b.action() == a.action() * basis);
  suite.require("Green covariance", basis * b.green() == a.green() * basis);
  suite.require("Green as restricted inverse", a.green() * a.action() == l.split.exact + l.split.coexact);
  suite.require("Green is symmetric for the inner product", b.metric() * b.green() == b.green().transpose() * b.metric());
  auto x = row({3, 1, 1}).transpose();
  auto load = a.form() * x;
  auto y = b.potential(basis.transpose() * load);
  suite.require("load covariance", y && basis * (*y) == (Matrix::identity(3) - l.split.harmonic) * x);
  suite.require("unbalanced load", !a.potential(a.metric() * row({-1, 3, 0}).transpose()));
  rejects(suite, "load shape", [&] { a.potential(load.transpose()); });
  rejects(suite, "negative energy", [&] { s::Spectrum bad(diagonal({2, -1}), Matrix::identity(2)); });
  auto nonsymmetric = Matrix::identity(2);
  nonsymmetric(0, 1) = 1;
  rejects(suite, "asymmetric energy", [&] { s::Spectrum bad(nonsymmetric, Matrix::identity(2)); });
}

static void schur(Suite& suite) {
  // K charges (x-y)^2. Fixing x+y leaves z free. A cross term in
  // the metric selects nonzero z in the minimum norm representative.
  auto u = row({1, -1, 0});
  auto k = u.transpose() * u, r = row({1, 1, 0}), g = diagonal({1, 1, 2});
  g(1, 2) = g(2, 1) = 1;
  auto w = s::shorten(k, g, r);
  suite.require("singular interior", w.ambiguity.cols == 1 && w.form.is_zero());
  suite.require("metric chooses free component", w.extension == row({Q(1, 2), Q(1, 2), Q(-1, 4)}).transpose());
  suite.require("certified minimizer", s::verify(k, g, r, w));
  auto fake = w;
  fake.extension(2, 0) = 0;
  suite.require("incorrect tie-break", !s::verify(k, g, r, fake));
  fake = w;
  fake.ambiguity = Matrix(3, 0);
  suite.require("missing ambiguity", !s::verify(k, g, r, fake));
  fake = w;
  fake.extension(0, 0) = 0;
  suite.require("violated constraint", !s::verify(k, g, r, fake));
  fake = w;
  fake.extension(0, 0) += 1;
  fake.extension(1, 0) -= 1;
  suite.require("nonstationary lift", !s::verify(k, g, r, fake));
  rejects(suite, "dependent constraints", [&] { s::shorten(k, g, Matrix(1, 3)); });
}

int main() {
  Suite suite;
  generalized(suite);
  units(suite);
  schur(suite);
  return suite.done();
}
