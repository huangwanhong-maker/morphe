#include <morphe/algebra/resonance.hpp>
#include <morphe/algebra/chamber_algebra.hpp>
#include <morphe/check.hpp>

#include <algorithm>
#include <array>
#include <numeric>

using namespace morphe::algebra::arrangements;
using Sizes = std::vector<std::size_t>;
namespace ext = morphe::algebra::exterior;

namespace {
template <class E, class F> bool rejects(F f) {
  try {
    f();
  } catch (const E&) {
    return true;
  }
  return false;
}

bool exact(const DeletionRestriction& seq) {
  const auto& a = seq.whole().geometry();
  for (std::size_t k = 0; k <= a.rank() + 1; k++) {
    const auto i = seq.inclusion(k);
    const auto p = seq.residue_map(k);
    if (!(p * i).is_zero() || i.rank() != i.cols || p.rank() != p.rows || i.cols + p.rows != a.basis(k).size())
      return false;
  }
  for (Mask m = 0; m <= a.all(); ++m) {
    const auto e = Form::blade(a.labels(), m);
    if (seq.residue(e) != seq.residue(seq.whole().reduce(e))) return false;
  }
  return true;
}

bool valid_representatives(const OrlikSolomon& ring, const Vector& weights, const Aomoto& a) {
  for (std::size_t k = 0; k < a.differential.size(); ++k) {
    const auto& d = a.differential[k];
    if (k && !(d * a.differential[k - 1]).is_zero()) return false;
    const auto p = k ? a.differential[k - 1].cols : 0;
    Matrix z(d.cols, p + a.representatives[k].size());
    for (std::size_t i = 0; i < d.cols; ++i)
      for (std::size_t j = 0; j < p; ++j)
        z(i, j) = a.differential[k - 1](i, j);
    for (std::size_t j = 0; j < a.representatives[k].size(); ++j) {
      const auto& f = a.representatives[k][j];
      if (!ring.product(Form::vector(weights), f).is_zero()) return false;
      const auto x = ring.coordinates(k, f);
      for (std::size_t i = 0; i < x.size(); ++i)
        z(i, p + j) = x[i];
    }
    const auto b = k ? a.differential[k - 1].rank() : 0;
    if (z.rank() != b + a.representatives[k].size() || z.rank() + d.rank() != d.cols) return false;
  }
  return true;
}
} // namespace

int main() {
  morphe::Suite s;
  Matrix walls(3, 2);
  walls.a = {1, 0, 0, 1, 1, 1};
  const OrlikSolomon pencil{Arrangement(walls)};
  const auto x = pencil.generator(0), y = pencil.generator(1), z = pencil.generator(2);
  s.require("Arnold relation", pencil.product(y, z) == ext::wedge(x, z) - ext::wedge(x, y));
  s.require("alternating signs", pencil.product(y, x) == Q(-1) * pencil.product(x, y) && pencil.product(z, z).is_zero());
  s.require("dependent monomials vanish", pencil.reduce(Form::blade(3, 7)).is_zero());
  s.require("unique NBC coordinates", pencil.coordinates(2, ext::wedge(y, z)) == Vector{-1, 1} &&
                                          pencil.form(2, Vector{-1, 1}) == pencil.product(y, z));
  const auto move = DeletionRestriction(pencil, 1);
  s.require("restriction identifies parallels", move.restriction().generator(0) == move.restriction().generator(1));
  s.require("residue moves deleted label first",
            move.residue(pencil.product(x, y)) == Q(-1) * move.restriction().generator(0));
  s.require("pencil deletion restriction", exact(move));
  s.require("local resonance", pencil.aomoto(Vector{1, -2, 1}).dimensions() == Sizes{0, 1, 1});
  s.require("nonresonant weights", pencil.aomoto(Vector{1, -2, 2}).dimensions() == Sizes{0, 0, 0});

  Matrix braid(6, 4);
  std::vector<std::pair<std::size_t, std::size_t>> edges;
  for (std::size_t i = 0; i < 4; i++)
    for (std::size_t j = i + 1; j < 4; j++) {
      braid(edges.size(), i) = 1;
      braid(edges.size(), j) = -1;
      edges.emplace_back(i, j);
    }
  const Arrangement a(braid);
  const OrlikSolomon os(a);
  const ChamberAlgebra vg(a);
  bool dr = true, embedding = true;
  for (std::size_t i = 0; i < a.labels(); ++i) {
    const auto seq = DeletionRestriction(os, i);
    dr &= exact(seq);
    const auto& frame = seq.parameterization();
    embedding &= frame.cols == 3 && frame.rank() == 3;
    for (std::size_t j = 0; j < frame.cols; j++)
      embedding &= frame(edges[i].first, j) == frame(edges[i].second, j);
    auto chi = seq.deletion().geometry().characteristic();
    const auto restricted = seq.restriction().geometry().characteristic();
    for (std::size_t j = 0; j < restricted.size(); j++)
      chi[j] -= restricted[j];
    dr &= chi == a.characteristic();
  }
  s.require("exact sequences and characteristic recurrence for every wall", dr);
  s.require("rational kernel parameterizations", embedding);
  bool ideal = true, associative = true;
  for (Mask m = 0; m <= a.all(); ++m) {
    const auto e = Form::blade(6, m);
    auto f = os.reduce(e);
    ideal &= os.reduce(f) == f && boundary(boundary(e)).is_zero() && os.reduce(boundary(e)) == os.reduce(boundary(f));
    for (std::size_t i = 0; i < 6; ++i) {
      const auto g = os.generator(i);
      ideal &= os.product(g, e) == os.product(g, f);
      for (std::size_t j = 0; j < 6; ++j)
        associative &= os.product(os.product(g, e), os.generator(j)) == os.product(g, os.product(e, os.generator(j)));
    }
  }
  s.require("exterior differential descends and products respect straightening", ideal);
  s.require("associativity on all pairs of generators around every blade", associative);
  const Vector net{1, 2, -3, -3, 2, 1}, generic{1, 2, 3, 4, 5, -15}, local{1, 2, 0, -3, 0, 0};
  s.require("full support (3,2)-net resonance", os.aomoto(net).dimensions() == Sizes{0, 1, 4, 3});
  s.require("generic projective weight", os.aomoto(generic).dimensions() == Sizes{0, 0, 2, 2});
  s.require("triple point resonance", os.aomoto(local).dimensions() == Sizes{0, 1, 4, 3});
  s.require("zero differential", os.aomoto(Vector(6)).dimensions() == a.betti());
  s.require("boundary contraction for nonzero total", os.aomoto(Vector(6, 1)).dimensions() == Sizes{0, 0, 0, 0});
  bool cocycles = true;
  for (const auto& w : {net, generic, local, Vector(6), Vector(6, 1)})
    cocycles &= valid_representatives(os, w, os.aomoto(w));
  s.require("independent representatives modulo exact forms", cocycles);
  s.require("another net vector is an explicit partner",
            os.product(Form::vector(net), Form::vector(Vector{1, -1, 0, 0, -1, 1})).is_zero());

  // Segment connecting a (3,2)-net to a local triangle. The two
  // endpoints have extra classes. Depth three in degree two detects
  // the multiplicities of the jumping ideal on this line.
  Vector direction = local;
  for (std::size_t i = 0; i < 6; i++)
    direction[i] -= net[i];
  const AomotoLine line(os, net, direction);
  const auto t = AomotoLine::Poly::x();
  const auto g = t * (t - 1);
  s.require("two exact resonance parameters", line.generic_dimensions() == Sizes{0, 0, 2, 2} && line.jump(1) == g);
  s.require("scheme multiplicity depends on depth", line.jump(2, 3) == g * g && line.jump(2, 4) == g);
  s.require("whole line and empty locus",
            line.jump(2, 2).is_zero() && line.jump(1, 2) == 1 && line.jump(1, 0).is_zero() && line.jump(3, 7) == 1);
  bool line_check = true;
  for (const auto& point : Vector{-3, 0, Q(2, 7), 1, 2}) {
    Vector w = net;
    for (std::size_t i = 0; i < 6; i++)
      w[i] += point * direction[i];
    line_check &= line.dimensions_at(point) == os.aomoto(w).dimensions();
  }
  s.require("specializations agree with direct cohomology", line_check);
  const AomotoLine radial(os, Vector(6), net);
  s.require("nonzero weights on a resonant line through origin",
            radial.generic_dimensions() == Sizes{0, 1, 4, 3} && radial.jump(1).is_zero() &&
                radial.jump(1, 2) == t * t * t * t * t && radial.dimensions_at(0) == a.betti());
  const AomotoLine stationary(os, net, Vector(6));
  s.require("constant families", stationary.dimensions_at(Q(3, 7)) == stationary.generic_dimensions() &&
                                     stationary.jump(1).is_zero() && stationary.jump(1, 2) == 1);
  s.require("line requires two weight vectors",
            rejects<std::invalid_argument>([&] { AomotoLine bad(os, Vector(1), net); }));
  s.require("bound polynomial elimination", rejects<std::length_error>([] {
              AomotoLine bad(OrlikSolomon(Arrangement(Matrix::identity(10))), Vector(10), Vector(10));
            }));
  s.require("grade beyond matroid rank", rejects<std::out_of_range>([&] { line.jump(4); }));

  // Adjacent swaps generate S4. The first two generate the S3 fixing
  // vertex 3. Divisor classes ignore signs, Heaviside classes do not.
  Sizes full_os, full_vg, mixed_os, mixed_vg;
  bool involutions = true;
  for (std::size_t k = 0; k <= a.rank(); k++) {
    std::vector<Matrix> complex, real;
    const auto n = a.basis(k).size();
    for (std::size_t swap = 0; swap < 3; swap++) {
      Sizes p{0, 1, 2, 3};
      std::swap(p[swap], p[swap + 1]);
      Sizes image;
      Mask negate = 0;
      Matrix linear(6, 6);
      for (const auto& [u, v] : edges) {
        auto i = p[u], j = p[v];
        if (i > j) {
          std::swap(i, j);
          negate |= Mask(1) << image.size();
        }
        const auto target = std::find(edges.begin(), edges.end(), std::pair{i, j}) - edges.begin();
        linear(target, image.size()) = 1;
        image.push_back(target);
      }
      complex.push_back(os.induced(os, linear, k));
      real.push_back(vg.graded_action(image, negate, k));
      for (auto f : {complex.back(), real.back()})
        involutions &= (f * f).a == Matrix::identity(n).a;
    }
    full_os.push_back(fixed_space(n, complex).cols);
    full_vg.push_back(fixed_space(n, real).cols);
    complex.pop_back();
    real.pop_back();
    mixed_os.push_back(fixed_space(n, complex).cols);
    mixed_vg.push_back(fixed_space(n, real).cols);
  }
  s.require("induced actions square to identity", involutions);
  s.require("unlabelled configurations", full_os == Sizes{1, 1, 0, 0} && full_vg == Sizes{1, 0, 0, 0});
  s.require("mixed configurations, Karn Proposition 14 and Theorem 1",
            mixed_os == Sizes{1, 2, 2, 1} && mixed_vg == Sizes{1, 1, 1, 1});
  Vector invariant(24);
  invariant[3] = invariant[5] = invariant[6] = 1;
  const auto cube = vg.product(invariant, vg.product(invariant, invariant, 0), 0);
  s.require("distinguished point invariant has nilpotency four",
            std::count(cube.begin(), cube.end(), Q(0)) < 24 && vg.product(cube, invariant, 0) == Vector(24));

  const OrlikSolomon trivial{Arrangement(Matrix(0, 0))};
  s.require("empty ambient space",
            trivial.aomoto(Vector{}).dimensions() == Sizes{1} && trivial.product(Form(0, 3), Form(0, 2)) == Form(0, 6));
  const OrlikSolomon single{Arrangement(Matrix::identity(1))};
  const DeletionRestriction seq(single, 0);
  s.require("last hyperplane", exact(seq) && seq.restriction().geometry().ambient() == 0);
  Matrix repeated(2, 1);
  repeated.a = {1, -1};
  const OrlikSolomon parallels{Arrangement(repeated)};
  s.require("parallel weights combine", parallels.aomoto(Vector{-1, 1}).dimensions() == Sizes{1, 1});
  s.require("delete distinct walls only", rejects<std::domain_error>([&] { DeletionRestriction bad(parallels, 0); }));
  s.require("kernel frame budget", rejects<std::length_error>([&] { DeletionRestriction bad(os, 0, 11); }));
  s.require("unknown deletion", rejects<std::out_of_range>([&] { DeletionRestriction bad(os, 6); }));
  s.require("wrong residue domain", rejects<std::invalid_argument>([&] { seq.residue(x); }));
  s.require("wrong weight count", rejects<std::invalid_argument>([&] { os.aomoto(Vector(5)); }));
  s.require("wrong exterior dimension", rejects<std::invalid_argument>([&] { pencil.reduce(Form(4)); }));
  s.require("wrong coordinate length", rejects<std::invalid_argument>([&] { pencil.form(2, Vector{}); }));
  s.require("wrong grade", rejects<std::invalid_argument>([&] { pencil.coordinates(1, x + Form(3, 1)); }));
  s.require("wrong generator matrix", rejects<std::invalid_argument>([&] { pencil.induced(os, Matrix(3, 6), 1); }));
  auto invalid = Matrix::identity(3);
  invalid(1, 1) = 2;
  s.require("generator map must respect circuit ideal even in degree one",
            rejects<std::domain_error>([&] { pencil.induced(pencil, invalid, 1); }));
  s.require("homomorphism budget", rejects<std::length_error>([&] { os.induced(os, Matrix::identity(6), 2, 120); }));
  s.require("kernel budget", rejects<std::length_error>([&] { os.aomoto(local, 170); }));
  s.require("residue budget", rejects<std::length_error>([&] { move.residue_map(1, 1); }));
  return s.done();
}
