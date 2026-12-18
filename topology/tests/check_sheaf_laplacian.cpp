#include "sheaf_cases.hpp"

static void network(Suite& suite) {
  auto t = sensors();
  auto a = s::laplacian(t, 0, 1, 0);
  auto b = s::laplacian(t, 0, 2, 0);
  auto q = row({1, -1});
  suite.require("two conductances in series", a.up() == Q(6, 5) * (q.transpose() * q));
  suite.require("unobserved free directions", a.source.ambiguity.cols == 2 && b.source.ambiguity.cols == 1);
  suite.require("series interpolator", a.source.extension(2, 0) == Q(2, 5) && a.source.extension(2, 1) == Q(3, 5));
  suite.require("compatible sensor metrics", a.partial_isometry && b.partial_isometry);
  suite.require("lost section", a.betti() == 1 && b.betti() == 0);
  suite.require("stage two response", b.up().a == std::vector<Q>({Q(42, 29), Q(-54, 29), Q(-54, 29), Q(86, 29)}));
  suite.require("Loewner monotonicity", morphe::algebra::ideals::inertia(b.up() - a.up()).negative == 0);
  auto values = row({1, 1}).transpose();
  auto x = s::extend(t.stages[2], t.stages[0], s::restrict_to(t, 0, 2), 0, values);
  suite.require("incompatible measurements", x.energy == Q(20, 29) && !x.closed());
  suite.require("fitted state", x.lift->a == std::vector<Q>({1, 1, Q(25, 29), Q(9, 29), 0}));
  suite.require("dual energy", (values.transpose() * x.separator)(0, 0) == x.energy.value());
  auto y = s::extend(t.stages[1], t.stages[0], s::restrict_to(t, 0, 1), 0, values);
  suite.require("earlier compatible section", y.closed() && y.energy == Q(0));
  auto green = a.spectrum().potential(q.transpose());
  suite.require("weighted zero-mean potential", green && green->a == std::vector<Q>({Q(5, 18), Q(-5, 9)}));
  suite.require("effective resistance", green && (q * green.value())(0, 0) == Q(5, 6));
  suite.require("net source infeasible", !a.spectrum().potential(values));
}

static void polygon(Suite& suite) {
  auto t = square();
  auto l = s::laplacian(t, 2, 3, 1);
  auto p = row({1, 1, 1, 1});
  suite.require("face constraints collapse to one", l.up() == Q(6, 5) * (p.transpose() * p));
  suite.require("adjoint blocks annihilate", (l.up() * l.down).is_zero());
  suite.require("persistent Hodge ranks", l.up().rank() == 1 && l.down.rank() == 3 && l.betti() == 0);
  suite.require("exact projection", l.split.exact == Matrix::identity(4) - Q(1, 4) * (p.transpose() * p));
  suite.require("all coexact except exact", l.split.coexact == Q(1, 4) * (p.transpose() * p));
  auto c = s::laplacian(t, 2, 2, 1);
  suite.require("earlier harmonic equals later coexact", c.split.harmonic == l.split.coexact);
  auto diagonal = row({Q(2, 5), Q(2, 5), Q(-3, 5), Q(-3, 5)});
  for (Index i = 0; i < 4; ++i)
    suite.require("compatible value on diagonal", l.source.extension(4, i) == diagonal(0, i));
  // Reverse orientation of the late edge throughout the source.
  auto mirrored = t;
  auto flip = sheaf_examples::diagonal({1, 1, 1, 1, -1});
  auto& d = mirrored.stages[3].differential;
  d[0] = flip * d[0];
  d[1] = d[1] * flip;
  auto other = s::laplacian(mirrored, 2, 3, 1);
  suite.require("orientation invariant form", other.form() == l.form());
  suite.require("orientation covariant lift", flip * l.source.extension == other.source.extension);
}

static void maps(Suite& suite) {
  auto t = compression();
  auto l = s::laplacian(t, 0, 1, 1);
  auto& a = t.stages[1];
  auto& b = t.stages[0];
  auto& f = t.restrictions[0];
  suite.require("non-isometric metric", !l.partial_isometry);
  suite.require("rank-deficient map", l.image.cols == 3 && l.cycles.cols == 2 && l.metric.rows == 3);
  suite.require("liftable target boundaries only", l.down.rank() == 1 && b.incoming(1).rank() == 2);
  suite.require("nontrivial Hodge split", l.up().rank() == 1 && l.betti() == 1);
  auto h = row({-1, 3, 0}).transpose();
  suite.require("harmonic line", l.split.harmonic * h == h);
  suite.require("harmonic lift closed", (a.outgoing(1) * l.source.extension * h).is_zero());
  suite.require("harmonic lift realizes coordinates", f[1] * l.source.extension * h == l.image * h);
  suite.require("metric projector", l.split.harmonic.transpose() * l.metric == l.metric * l.split.harmonic);
  suite.require("verified", s::verify(a, b, f, 1, l));
  auto change = l;
  change.split.harmonic(0, 0) += 1;
  suite.require("detect projector corruption", !s::verify(a, b, f, 1, change));
  change = l;
  change.image.a.clear();
  suite.require("detect malformed image", !s::verify(a, b, f, 1, change));
  change = l;
  change.target.extension(0, 0) += 1;
  suite.require("detect target corruption", !s::verify(a, b, f, 1, change));
  change = l;
  change.source.form(0, 0) += 1;
  suite.require("detect source corruption", !s::verify(a, b, f, 1, change));
  change = l;
  change.cycles(0, 0) = 0;
  suite.require("detect false cycle basis", !s::verify(a, b, f, 1, change));
  change = l;
  change.split.basis.a.pop_back();
  suite.require("detect malformed basis", !s::verify(a, b, f, 1, change));
  change = l;
  change.partial_isometry = true;
  suite.require("detect spurious isometry", !s::verify(a, b, f, 1, change));
  auto zero = f;
  for (auto& m : zero)
    m = Q(0) * m;
  auto empty = s::laplacian(a, b, zero, 1);
  suite.require("zero map on nonzero groups",
                empty.betti() == 0 && empty.image.cols == 0 && s::verify(a, b, zero, 1, empty));
}

static void covariance(Suite& suite) {
  auto a = compression(), b = mixed();
  auto a1 = s::laplacian(a, 0, 1, 1), b1 = s::laplacian(b, 0, 1, 1);
  suite.require("channel covariance of spectrum", a1.spectrum().characteristic() == b1.spectrum().characteristic());
  auto change = source_basis();
  Matrix p(3, 3);
  for (Index i = 0; i < 3; ++i)
    for (Index j = 0; j < 3; ++j)
      p(i, j) = change(i, j);
  suite.require("image coordinates", target_change() * a1.image * p == b1.image);
  suite.require("pullback energy", p.transpose() * a1.form() * p == b1.form());
  suite.require("extension covariance", change * b1.source.extension == a1.source.extension * p);
  suite.require("harmonic covariance", p * b1.split.harmonic == a1.split.harmonic * p);
  for (auto y : {row({2, 1, 0, 0}), row({2, 1, 1, 0}), row({2, 1, 1, 1})}) {
    auto lift = [&](const Tower& t, const Matrix& v) {
      return s::extend(t.stages[1], t.stages[0], t.restrictions[0], 1, v);
    };
    auto x = lift(a, y.transpose()), z = lift(b, target_change() * y.transpose());
    suite.require("invariant extension energy", x.energy == z.energy);
    suite.require("covariant extension", x.lift ? (z.lift && *x.lift == change * (*z.lift)) : !z.lift);
    suite.require("contravariant separating functional", target_change().transpose() * z.separator == x.separator);
  }
}

int main() {
  Suite s;
  network(s);
  polygon(s);
  maps(s);
  covariance(s);
  return s.done();
}
