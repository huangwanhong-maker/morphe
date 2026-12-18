#include <morphe/algebra/chamber_algebra.hpp>
#include <morphe/check.hpp>

#include <algorithm>
#include <bit>
#include <limits>

using namespace morphe::algebra::arrangements;
using Sizes = std::vector<std::size_t>;

namespace {
template <class E, class F> bool rejects(F f) {
  try {
    f();
  } catch (const E&) {
    return true;
  }
  return false;
}

bool zero(const Vector& v) {
  return std::all_of(v.begin(), v.end(), [](const auto& x) { return x.is_zero(); });
}
} // namespace

int main() {
  morphe::Suite s;
  // Type A3 in its natural 4-coordinate realization.
  Matrix braid(6, 4);
  std::size_t row = 0;
  for (std::size_t i = 0; i < 4; i++)
    for (std::size_t j = i + 1; j < 4; j++) {
      braid(row, i) = 1;
      braid(row++, j) = -1;
    }
  const Arrangement a(braid);
  const Fan fan(a);
  s.require("partition lattice", a.rank() == 3 && a.ambient() == 4 && a.flats().size() == 15);
  s.require("two triangles along edge 01", a.closure(3) == 11 && a.closure(5) == 21);
  s.require("ambient characteristic polynomial", a.characteristic() == std::vector<Z>{0, -6, 11, -6, 1});
  s.require("increasing forests", a.betti() == Sizes{1, 6, 11, 6});
  s.require("subgraphs and spanning trees", a.tutte(2, 2) == 64 && a.tutte(1, 1) == 16);
  s.require("acyclic orientations", a.tutte(2, 0) == 24 && fan.chambers().size() == 24);
  bool matroid = true;
  for (const auto& f : a.flats()) {
    Z mu = 0;
    for (const auto& g : a.flats())
      if ((g.labels & f.labels) == g.labels) mu += g.mobius;
    matroid &= mu == (f.labels ? 0 : 1) && a.closure(f.labels) == f.labels;
  }
  for (Mask x = 0; x <= a.all(); ++x) {
    const auto z = a.closure(x);
    matroid &= (x & z) == x && a.closure(z) == z && a.rank(x) == a.rank(z);
    for (Mask y = 0; y <= a.all(); ++y)
      matroid &= a.rank(x) + a.rank(y) >= a.rank(x | y) + a.rank(x & y);
  }
  s.require("Mobius recursion, closure and submodularity", matroid);
  Sizes circuits(5);
  bool dependencies = true;
  for (const auto& c : a.circuits()) {
    auto labels = c.signs.support();
    circuits[std::popcount(labels)]++;
    for (std::size_t j = 0; j < a.ambient(); ++j) {
      Q v = 0;
      for (std::size_t i = 0; i < a.labels(); ++i)
        v += c.coefficients[i] * braid(i, j);
      dependencies &= v.is_zero();
    }
    dependencies &= a.rank(labels) + 1 == std::size_t(std::popcount(labels));
    for (auto t = labels; t; t &= t - 1)
      dependencies &= a.rank(labels ^ (t & -t)) == a.rank(labels);
  }
  s.require("minimal signed dependencies", dependencies && circuits == Sizes{0, 0, 0, 4, 3});
  s.require("positive triangle obstructs 0>1>2>0", a.conflict({9, 2}).has_value() && !fan.contains({9, 2}));
  bool alternatives = true;
  for (Mask x = 0; x <= a.all(); ++x)
    for (Mask y = 0; y <= a.all(); ++y)
      if (!(x & y)) {
        const auto conflict = a.conflict({x, y});
        alternatives &= fan.contains({x, y}) == !conflict;
        if (conflict) {
          const auto t = a.circuits()[*conflict].signs;
          const Mask plus = (t.positive & x) | (t.negative & y), minus = (t.negative & x) | (t.positive & y);
          alternatives &= (plus == 0) != (minus == 0);
        }
      }
  s.require("all 729 ternary sign assignments have witnesses or signed certificates", alternatives);
  Sizes faces(5);
  bool witness = true, semigroup = true;
  for (const auto& x : fan.faces()) {
    const Signs p = x.signs;
    faces[x.dimension]++;
    witness &= a.signs(x.point) == p && fan.face(p.opposite()).dimension == x.dimension;
    for (const auto& y : fan.faces()) {
      const auto z = p.compose(y.signs);
      semigroup &= fan.contains(z) && p.below(z) && z.compose(p) == z && p.compose(p) == p;
    }
  }
  s.require("ordered partitions by number of blocks", faces == Sizes{0, 1, 14, 36, 24});
  s.require("lineality and face witnesses", witness && fan.face({}).dimension == 1);
  s.require("face semigroup is a left regular band", semigroup);

  bool paths = true, meets = true;
  for (const auto& x : fan.chambers())
    for (const auto& y : fan.chambers()) {
      const auto path = fan.gallery(x, y);
      paths &=
          path.front() == x && path.back() == y && path.size() == 1 + std::size_t(std::popcount(x.positive ^ y.positive));
      for (std::size_t i = 1; i < path.size(); ++i)
        paths &= fan.meet(path[i - 1], path[i]).dimension == 3;
      const auto z = fan.meet(x, y).signs;
      for (const auto& f : fan.faces())
        meets &= f.signs.below(z) == (f.signs.below(x) && f.signs.below(y));
    }
  s.require("minimal galleries for all 576 chamber pairs", paths);
  s.require("closure intersection is the greatest common face", meets);
  s.require("gallery rejects lower-dimensional faces", rejects<std::invalid_argument>([&] { fan.gallery({}, {}); }));
  s.require("meet rejects infeasible signs", rejects<std::invalid_argument>([&] { fan.meet({9, 2}, {}); }));
  Matrix triple(3, 2);
  triple.a = {1, 0, 0, 1, 1, 1};
  const Fan three{Arrangement(triple)};
  s.require("retaining only matching signs can be infeasible",
            three.meet({5, 2}, {6, 1}).dimension == 0 && !three.contains({4, 0}));

  // Q arithmetic must distinguish an arbitrarily close pair of directions.
  const Q eps = Q::parse("1/1000000000000000000000000000000");
  Matrix near(3, 2);
  near.a = {1, 1, 1, 1 + eps, 1, 1 - eps};
  const Arrangement thin(near);
  const Fan slim(thin);
  s.require("narrow sectors", thin.rank() == 2 && slim.chambers().size() == 6 &&
                                  thin.circuits().at(0).coefficients == Vector{1, Q(-1, 2), Q(-1, 2)});
  bool narrow = true;
  for (const auto& x : slim.faces())
    narrow &= thin.signs(x.point) == x.signs;
  s.require("narrow sector exact witnesses", narrow);

  Matrix repeats(3, 2);
  repeats.a = {1, 0, -2, 0, 0, 1};
  const Arrangement copy(repeats);
  const ChamberAlgebra dup(copy);
  s.require("cross coincident labels together", Fan(copy).gallery({5, 2}, {6, 1}).size() == 2);
  const auto h = dup.indicator({1}), opposite = dup.indicator({2});
  s.require("opposite normals", copy.circuits().at(0).signs == Signs{3, 0} &&
                                    copy.circuits()[0].coefficients == Vector{1, Q(1, 2), 0} && copy.closure(1) == 3);
  s.require("opposite oriented halfspaces", h == Vector{0, 1, 0, 0} && opposite == Vector{1, -1, 0, 0});
  s.require("empty chamber query", zero(dup.indicator({3})) && zero(dup.product(h, opposite)));
  s.require("zeros may be wildcards in indicator", copy.conflict({1}) && !zero(h));
  s.require("reorientation reverses generator in associated graded",
            dup.graded_action(Sizes{1, 0, 2}, 0, 1).a == Vector{-1, 0, 0, 1});

  const ChamberAlgebra vg(a);
  Vector v, w, z;
  for (int i = 0; i < 24; i++) {
    v.emplace_back(i % 5 - 2);
    w.emplace_back(i % 3 - 1, 2);
    z.emplace_back((3 * i + 1) % 7 - 3);
  }
  s.require("interpolation", vg.interpolate(vg.values(v)) == v && vg.values(vg.interpolate(w)) == w);
  s.require("one chamber indicator", vg.indicator(vg.chambers()[3]) == vg.interpolate([&] {
    Vector t(24);
    t[3] = 1;
    return t;
  }()));
  const auto g = vg.indicator({1});
  s.require("Heaviside and initial ideal", vg.product(g, g) == g && zero(vg.product(g, g, 0)));
  bool rees = true;
  for (const auto& t : Vector{0, 1, Q(-2, 3), 5}) {
    auto tg = g;
    for (auto& c : tg)
      c *= t;
    const auto b = vg.product(v, w, t);
    rees &= b == vg.product(w, v, t) && vg.product(g, g, t) == tg &&
            vg.product(b, z, t) == vg.product(v, vg.product(w, z, t), t);
    if (!t.is_zero()) {
      auto scale = [&](Vector c) {
        for (std::size_t j = 0; j < c.size(); j++)
          for (int k = 0; k < std::popcount(vg.basis()[j]); k++)
            c[j] *= t;
        return c;
      };
      rees &= scale(b) == vg.product(scale(v), scale(w));
    }
  }
  s.require("commutative flat deformation and rescaling", rees);
  const auto h02 = vg.indicator({2}), h12 = vg.indicator({8});
  // If h01,h12 agree then h02 has the same sign. The quadratic relation
  // h01 h12 - h01 h02 - h12 h02 + h02 = 0 has a linear lower term.
  auto lhs = vg.product(g, h12, 0), rhs = vg.product(g, h02, 0), rhs2 = vg.product(h12, h02, 0);
  for (std::size_t j = 0; j < lhs.size(); ++j)
    lhs[j] -= rhs[j] + rhs2[j];
  s.require("initial signed circuit relation", zero(lhs));

  const Arrangement empty(Matrix(0, 3));
  const ChamberAlgebra trivial(empty);
  s.require("empty arrangement", empty.rank() == 0 && empty.characteristic() == std::vector<Z>{0, 0, 0, 1} &&
                                     Fan(empty).face({}).dimension == 3 &&
                                     trivial.product(Vector{3}, Vector{5}, 0) == Vector{15});
  s.require("empty endomorphism family", fixed_space(3, {}).a == Matrix::identity(3).a);
  s.require("reject zero normal", rejects<std::invalid_argument>([] { Arrangement invalid(Matrix(1, 2)); }));
  s.require("reject malformed matrix", rejects<std::invalid_argument>([] {
              Matrix m(1, 1);
              m.a.clear();
              Arrangement invalid(m);
            }));
  s.require("guard bit shifts", rejects<std::length_error>([] { Arrangement invalid(Matrix(64, 1)); }));
  s.require("guard ambient extent",
            rejects<std::length_error>([] { Arrangement invalid(Matrix(0, std::numeric_limits<std::size_t>::max())); }));
  s.require("subset budget", rejects<std::length_error>([&] { Arrangement invalid(braid, 63); }));
  s.require("face budget", rejects<std::length_error>([&] { Fan invalid(a, 74); }));
  s.require("interpolation budget", rejects<std::length_error>([&] { ChamberAlgebra invalid(a, 1151); }));
  s.require("reject wrong point dimension", rejects<std::invalid_argument>([&] { a.signs(Vector{1}); }));
  s.require("reject unknown label", rejects<std::out_of_range>([&] { a.closure(64); }));
  s.require("reject contradictory signs", rejects<std::invalid_argument>([&] { a.conflict({1, 1}); }));
  s.require("reject missing face", rejects<std::out_of_range>([&] { fan.face({9, 2}); }));
  s.require("reject wrong coordinate length", rejects<std::invalid_argument>([&] { vg.product(Vector{1}, v, 0); }));
  s.require("reject invalid signed permutation",
            rejects<std::invalid_argument>([&] { dup.graded_action(Sizes{1, 1, 2}, 0, 1); }));
  s.require("reject relabelling breaking chamber set",
            rejects<std::domain_error>([&] { dup.graded_action(Sizes{0, 1, 2}, 1, 2); }));
  s.require("reject endomorphism shape",
            rejects<std::invalid_argument>([&] { fixed_space(1, std::vector<Matrix>{Matrix(1, 2)}); }));
  s.require("fixed space budget", rejects<std::length_error>([&] { fixed_space(3, {}, 8); }));
  return s.done();
}
