#include <morphe/check.hpp>
#include <morphe/topology/constructions.hpp>
#include <morphe/topology/cup_persistence.hpp>
#include <morphe/topology/presentation_space.hpp>
#include <morphe/topology/steenrod.hpp>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdlib>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <vector>

namespace {
using namespace morphe::topology;
using namespace morphe::topology::operations;
using morphe::Suite;
using morphe::algebra::Presentation;
using morphe::algebra::Word;
using morphe::arithmetic::residue;
using Index = std::size_t;
constexpr Residue large = 2305843009213693951ULL; // 2^61-1

template <class F> bool rejected(F f) {
  try {
    f();
  } catch (const std::logic_error&) {
    return true;
  } catch (const std::overflow_error&) {
    return true;
  }
  return false;
}
bool zero(const Coordinates& v) {
  return std::all_of(v.begin(), v.end(), [](auto a) { return a == 0; });
}
bool congruent(const Cochain& a, const Cochain& b, Residue p) {
  return cochain_is_zero(cochain_mod(cochain_sub(a, b), static_cast<std::int64_t>(p)));
}
PresentationSpace moore(Index m) { return presentation_space({1, {Word(m, 1)}, {}}); }

const Word comm{1, 2, -1, -2}, xxy{1, 1, 2, -1, -2, -1, 2, 1, -2, -1}, yxy{2, 1, 2, -1, -2, -2, 2, 1, -2, -1};
const Word xz{1, 3, -1, -3};

void contraction(Suite& s) {
  std::mt19937_64 rng(481930);
  bool homotopy = true, project = true, side = true, legacy = true;
  for (const auto& k : {simplex(3), simplex_boundary(3), torus_7(), projective_plane_6(),
                        SimplicialComplex::from_facets({{0, 1, 2}, {3, 4}}, 6)}) {
    for (Residue p : std::array<Residue, 4>{2, 3, 5, large}) {
      const Ring ring(k, p);
      for (Index d = 0; d <= k.dimension(); ++d) {
        if (p <= 5) {
          const auto previous = cohomology_mod_p(k, d, static_cast<std::int64_t>(p));
          legacy &= previous.betti == ring.betti(d);
          Span image(ring.betti(d), p);
          for (const auto& z : previous.cocycle_representatives)
            image.insert(ring.coordinates(d, z));
          legacy &= image.rank() == previous.betti;
        }
        for (Index j = 0; j < ring.betti(d); ++j) {
          Coordinates e(ring.betti(d));
          e[j] = 1;
          const auto& z = ring.basis(d)[j];
          project &= ring.representative(d, e) == z && ring.coordinates(d, z) == e;
          side &= cochain_is_zero(ring.split(d, z).primitive);
        }
        for (int trial = 0; trial < 4; ++trial) {
          auto x = zero_cochain(k, d);
          for (auto& a : x)
            a = Integer(rng()) * Integer(rng()) - Integer(rng());
          const auto split = ring.split(d, x);
          const auto hd = ring.split(d + 1, coboundary(k, d, x));
          const auto dh = d ? coboundary(k, d - 1, split.primitive) : zero_cochain(k, d);
          const auto chosen = ring.representative(d, split.coordinates);
          homotopy &=
              split.remainder == hd.primitive && congruent(cochain_add(cochain_add(chosen, dh), split.remainder), x, p);
          project &= zero(hd.coordinates) && zero(ring.coordinates(d, dh));
          side &= zero(ring.split(d, split.remainder).coordinates);
          if (d) {
            const auto second = ring.split(d - 1, split.primitive);
            side &= zero(second.coordinates) && cochain_is_zero(second.primitive);
          }
        }
      }
    }
  }
  s.require("exact cochain contraction in all dimensions and four characteristics", homotopy);
  s.require("projection and inclusion inverse on classes, projection kills coboundaries", project);
  s.require("side conditions h squared, projection h and h inclusion vanish", side);
  s.require("previous cohomology representatives form full bases in the new coordinates", legacy);
  const Ring empty(SimplicialComplex{}, 3);
  s.require("empty complex", empty.betti(0) == 0 && empty.coordinates(0, {}).empty());
  const Ring disconnected(SimplicialComplex::from_facets({{0, 1}, {2, 3}}, 5), 3);
  s.require("isolated vertices and disconnected components", disconnected.betti(0) == 3);
  const auto unit = disconnected.coordinates(0, Cochain(5, Integer(1)));
  s.require("unit on every connected component", disconnected.product(0, unit, 0, {1, 2, 0}) == Coordinates({1, 2, 0}));
  Span span(3, large);
  s.require("large prime first pivot", span.insert({large - 2, 0, large - 1}));
  s.require("field products use widened multiplication", span.contains({4, 0, 2}));
  s.require("independent second pivot", span.insert({0, large - 1, large - 1}));
  s.require("canonical quotient reduction", span.reduce({2, 1, 2}) == Coordinates({0, 0, 0}));
  s.require("nonmember retains a free coordinate", !span.contains({0, 0, 1}));
  s.require("coordinates must be canonical", rejected([&] { span.insert({large, 0, 0}); }));
  s.require("composite modulus rejected", rejected([] { Ring r(simplex(2), 21); }));
  s.require("prime range checked", rejected([] { Ring r(simplex(1), 18446744073709551557ULL); }));
  s.require("nonclosed cochain has no class", rejected([] { Ring(simplex(2), 5).coordinates(1, {1, 0, 0}); }));
  s.require("wrong cochain length", rejected([&] { empty.coordinates(1, {0}); }));
  s.require("wrong coordinate length", rejected([&] { disconnected.representative(0, {1, 0}); }));
  s.require("missing face refused", rejected([] {
              auto k = simplex(2);
              k.simplices[1].pop_back();
              Ring r(k, 3);
            }));
  s.require("out of range vertex refused", rejected([] {
              auto k = simplex(1);
              k.simplices[1][0][1] = 5;
              Ring r(k, 3);
            }));
  s.require("unordered vertices refused", rejected([] {
              auto k = simplex(1);
              k.simplices[1][0] = {1, 0};
              Ring r(k, 3);
            }));
  s.require("degree addition checked", rejected([&] { empty.product(std::numeric_limits<Index>::max(), {}, 1, {}); }));
}

void presentations(Suite& s) {
  const Presentation raw{3, {{}, {1}, {-2, -2}, {1, -1}, comm, xxy, yxy, {1, 3, 2, -3, -1}}, {}};
  const auto model = presentation_space(raw);
  bool markings = true, cycles = true, attaching = true;
  for (Index i = 0; i < raw.generators; ++i)
    for (Index j = 0; j < raw.generators; ++j)
      markings &= cochain_eval(model.duals[i], model.loops[j]) == Integer(i == j ? 1 : 0);
  const auto chain = model.complex.chain_complex();
  const auto boundary = [&](Index d, const Cochain& x) {
    auto result = zero_cochain(model.complex, d - 1);
    for (Index j = 0; j < x.size(); ++j)
      for (const auto& e : chain.boundary[d].columns[j])
        result[e.index] += x[j] * e.value;
    return result;
  };
  for (const auto& x : model.loops)
    cycles &= cochain_is_zero(boundary(1, x));
  for (Index j = 0; j < raw.relators.size(); ++j) {
    auto expected = zero_cochain(model.complex, 1);
    for (int x : raw.relators[j])
      expected = cochain_add(expected, cochain_scale(x > 0 ? 1 : -1, model.loops[std::abs(x) - 1]));
    attaching &= boundary(2, model.discs[j]) == expected;
  }
  s.require("dual cochains have Kronecker periods", markings);
  s.require("every generator loop is closed", cycles);
  s.require("marked simplicial discs have the exact attaching boundaries over the integers", attaching);
  const auto sphere = presentation_space({0, {{}}, {}});
  s.require("empty relator adds a sphere", Ring(sphere.complex, 3).betti(2) == 1);
  s.require("zero letter refused", rejected([] { presentation_space({1, {{0}}, {}}); }));
  s.require("unknown inverse refused", rejected([] { presentation_space({2, {{-3}}, {}}); }));
  s.require("most negative signed letter handled without negation overflow",
            rejected([] { presentation_space({1, {{std::numeric_limits<int>::min()}}, {}}); }));
  const auto graph = presentation_space({3, {}, {}});
  s.require("free group model", Ring(graph.complex, 5).betti(1) == 3);
  const auto torus = presentation_space({2, {comm}, {}});
  const Ring ring(torus.complex, 5);
  const auto& x = torus.duals[0];
  const auto& y = torus.duals[1];
  const auto xy = cup_product(torus.complex, 1, x, 1, y), yx = cup_product(torus.complex, 1, y, 1, x);
  s.require("positive orientation of the commutator", cochain_eval(xy, torus.discs[0]) == Integer(1));
  s.require("opposite orientation", cochain_eval(yx, torus.discs[0]) == Integer(-1));
  const auto a = ring.coordinates(1, x), b = ring.coordinates(1, y);
  s.require("coordinate multiplication", ring.product(1, a, 1, b) == ring.coordinates(2, xy));
  s.require("graded commutativity holds in cohomology", zero(ring.coordinates(2, cochain_add(xy, yx))));
  s.require("odd square vanishes over odd prime", zero(ring.product(1, a, 1, a)));
  const Ring huge(torus.complex, large);
  const auto minus = huge.coordinates(1, cochain_scale(Integer(large - 1), x));
  const auto double_y = huge.coordinates(1, cochain_scale(Integer(large - 2), y));
  s.require("cup product over prime far beyond signed multiply range",
            huge.product(1, minus, 1, double_y) == huge.coordinates(2, cochain_scale(2, xy)));
  const auto changed = cochain_add(x, coboundary(torus.complex, 0, Cochain(torus.complex.vertices, 1)));
  s.require("unit preserves class", ring.product(0, ring.coordinates(0, Cochain(torus.complex.vertices, 1)), 1, a) ==
                                        ring.coordinates(1, changed));
}

void connecting(Suite& s) {
  const auto tiny = moore(3);
  const auto& x = tiny.duals[0];
  const Ring ring(tiny.complex, 3);
  s.require("Moore space has two positive mod-three classes", ring.betti(1) == 1 && ring.betti(2) == 1);
  s.require("prime away from torsion", Ring(tiny.complex, 5).betti(1) == 0 && Ring(tiny.complex, 5).betti(2) == 0);
  const auto beta = bockstein(ring, 1, x);
  s.require("primary Bockstein detects order-three torsion", !zero(beta.value) && !beta.lift);
  s.require("exact integer Bockstein representative", cochain_eval(beta.integral_cocycle, tiny.discs[0]) == Integer(1));
  s.require("obstruction represented by an integral cocycle", is_cocycle(tiny.complex, 2, beta.integral_cocycle));
  s.require("Bockstein squared vanishes", zero(bockstein(ring, 2, beta.integral_cocycle).value));
  auto alternate = x;
  alternate[0] += 3;
  alternate[1] -= 9;
  s.require("integer representative independent", bockstein(ring, 1, alternate).value == beta.value);
  const auto nine = moore(9);
  const Ring order9(nine.complex, 3);
  const auto first = bockstein(order9, 1, nine.duals[0]);
  s.require("order nine evades the primary operation", zero(first.value) && first.lift);
  s.require("constructive lift modulo nine",
            congruent(*first.lift, nine.duals[0], 3) && is_cocycle(nine.complex, 1, *first.lift, 9));
  const auto next = lift_obstruction(order9, 1, *first.lift, 9);
  s.require("second lift obstructed", !zero(next.value) && !next.lift);
  s.require("secondary obstruction evaluation", residue(cochain_eval(next.integral_cocycle, nine.discs[0]), 3) == 1);
  const auto two = moore(2);
  const auto coprime = lift_obstruction(Ring(two.complex, 3), 1, two.duals[0], 2);
  s.require("coprime extension splits",
            coprime.lift && is_cocycle(two.complex, 1, *coprime.lift, 6) && congruent(*coprime.lift, two.duals[0], 2));
  const auto disc = simplex(2);
  Integer modulus = 1;
  for (int i = 0; i < 80; ++i)
    modulus *= 3;
  const auto huge = lift_obstruction(Ring(disc, 3), 1, {modulus, 0, 0}, modulus);
  s.require("arbitrary precision lifting certificate",
            huge.lift && (coboundary(disc, 1, *huge.lift)[0] % (modulus * 3)).is_zero());
  s.require("unclosed input cannot define obstruction", rejected([&] { lift_obstruction(ring, 1, x, 9); }));
  s.require("source modulus checked", rejected([&] { lift_obstruction(ring, 1, x, 1); }));
  s.require("connecting degree overflow refused",
            rejected([&] { bockstein(ring, std::numeric_limits<Index>::max(), {}); }));
  const Ring rp(projective_plane_6(), 2), suspended(suspension(projective_plane_6()), 2);
  bool sq = true;
  for (const auto* space : {&rp, &suspended}) {
    const Index d = space->complex().dimension() - 1;
    const auto& alpha = space->basis(d).at(0);
    const auto sq1 = steenrod_square(space->complex(), d, alpha, 1);
    const auto b1 = bockstein(*space, d, alpha);
    sq &= !zero(b1.value) && b1.value == space->coordinates(d + 1, sq1);
  }
  s.require("beta equals Sq1 on the projective plane and its suspension", sq);
  const auto product = triple_massey(ring, 1, x, 1, x, 1, x);
  s.require("mod-three triple self product defined with no indeterminacy", product && product->indeterminacy.rank() == 0);
  s.require("Kraines sign convention, triple self product equals negative Bockstein",
            zero(ring.coordinates(2, cochain_add(product->representative, beta.integral_cocycle))));
  const auto& z = nine.duals[0];
  s.require("same ring in degrees one and two with a different triple self product",
            triple_massey(order9, 1, z, 1, z, 1, z)->contains_zero());
  s.require("nonzero cup product obstructs definition in characteristic two",
            !triple_massey(rp, 1, rp.basis(1)[0], 1, rp.basis(1)[0], 1, rp.basis(1)[0]));
}

void triple(Suite& s) {
  // Independent coefficients from tests/reference_cohomology.py. Each array is indexed by the
  // three-bit word in x=0, y=1. A triangle evaluation has the negative of the Magnus sign.
  constexpr int magnus[2][8] = {{0, 1, -2, 0, 1, 0, 0, 0}, {0, 0, 0, -1, 0, 2, -1, 0}};
  const auto m = presentation_space({2, {xxy, yxy}, {}});
  const auto& k = m.complex;
  const Ring ring(k, 5);
  s.require("Heisenberg presentation two-complex Betti numbers",
            ring.betti(0) == 1 && ring.betti(1) == 2 && ring.betti(2) == 2);
  bool all_cups = true, unique = true, coefficients = true, witnesses = true;
  for (Index word = 0; word < 8; ++word) {
    const auto &a = m.duals[word / 4], &b = m.duals[(word / 2) % 2], &c = m.duals[word % 2];
    const auto ab = cup_product(k, 1, a, 1, b), bc = cup_product(k, 1, b, 1, c);
    all_cups &= zero(ring.coordinates(2, ab)) && zero(ring.coordinates(2, bc));
    auto t = triple_massey(ring, 1, a, 1, b, 1, c);
    unique &= t.has_value() && t->indeterminacy.rank() == 0;
    if (!t) continue;
    witnesses &=
        congruent(coboundary(k, 1, t->left_primitive), ab, 5) && congruent(coboundary(k, 1, t->right_primitive), bc, 5);
    for (Index r = 0; r < 2; ++r)
      coefficients &= residue(cochain_eval(t->representative, m.discs[r]), 5) == residue(-Integer(magnus[r][word]), 5);
  }
  s.require("all pair products vanish", all_cups);
  s.require("all eight triple products have zero indeterminacy", unique);
  s.require("all sixteen signed triple evaluations agree with noncommutative expansions", coefficients);
  s.require("both primitives verified on every triangle", witnesses);
  const auto &a = m.duals[0], &b = m.duals[1];
  auto noise = zero_cochain(k, 0);
  for (Index i = 0; i < noise.size(); ++i)
    noise[i] = Integer(i * i + 1);
  const auto da = coboundary(k, 0, noise), a2 = cochain_add(a, da), b2 = cochain_sub(b, da);
  const auto t = triple_massey(ring, 1, a, 1, b, 1, a);
  const auto t2 = triple_massey(ring, 1, a2, 1, b2, 1, a2);
  s.require("triple class survives changing all three representatives", t->value == t2->value && !t2->contains_zero());
  const auto torus = presentation_space({2, {comm}, {}});
  const Ring tr(torus.complex, 5);
  const auto &u = torus.duals[0], &v = torus.duals[1];
  s.require("undefined on a nonzero left product", !triple_massey(tr, 1, u, 1, v, 1, v));
  s.require("undefined on a nonzero right product", !triple_massey(tr, 1, u, 1, u, 1, v));
  const auto full = triple_massey(tr, 1, u, 1, u, 1, u);
  s.require("the full torus coset includes zero and all other classes",
            full->indeterminacy.rank() == 1 && full->contains_zero() && full->contains({2}) && full->contains({4}));
  const auto mixed = presentation_space({3, {xxy, xz}, {}});
  const Ring mr(mixed.complex, 5);
  const auto& g = mixed.duals;
  const auto q = triple_massey(mr, 1, g[0], 1, g[0], 1, g[1]);
  s.require("nontrivial affine coset of positive dimension", q && !q->contains_zero() && q->indeterminacy.rank() == 1);
  const auto adjusted = cochain_add(q->representative, cup_product(mixed.complex, 1, g[0], 1, g[2]));
  const auto other = mr.coordinates(2, adjusted);
  s.require("changing a primitive can change its value inside the coset", other != q->value && q->contains(other));
  Index accepted = 0;
  bool line = true;
  std::array<bool, 5> directions{};
  for (Residue i = 0; i < 5; ++i)
    for (Residue j = 0; j < 5; ++j)
      if (q->contains({i, j})) {
        ++accepted;
        const auto z = mr.representative(2, {i, j});
        line &= residue(cochain_eval(z, mixed.discs[0]), 5) == 4;
        directions[residue(cochain_eval(z, mixed.discs[1]), 5)] = true;
      }
  s.equal("one affine line of five out of twenty-five classes", accepted, Index{5});
  s.require("exact affine values match the independent unitriangular enumeration",
            line && std::all_of(directions.begin(), directions.end(), [](bool present) { return present; }));
  s.require("membership validates coordinates", rejected([&] { q->contains({5, 0}); }));
  s.require("positive degree required", rejected([&] { triple_massey(tr, 0, {}, 1, u, 1, u); }));
  s.require("closed representatives required", rejected([&] {
              auto bad = u;
              bad[0] += 1;
              triple_massey(tr, 1, bad, 1, u, 1, u);
            }));
  s.require("triple degree overflow checked",
            rejected([&] { triple_massey(tr, 1, u, std::numeric_limits<Index>::max(), {}, 1, v); }));
}

SimplicialComplex times_circle(const SimplicialComplex& base) {
  // Staircase triangulation, one change of height along each maximal path.
  const auto circle = simplex_boundary(2);
  std::vector<Simplex> facets;
  for (const auto& t : base.facets())
    for (const auto& edge : circle.simplices[1])
      for (Index i = 0; i < t.size(); ++i) {
        Simplex simplex;
        for (Index j = 0; j <= i; ++j)
          simplex.push_back(3 * t[j] + edge[0]);
        for (Index j = i; j < t.size(); ++j)
          simplex.push_back(3 * t[j] + edge[1]);
        facets.push_back(std::move(simplex));
      }
  return SimplicialComplex::from_facets(std::move(facets));
}

SimplicialComplex wedge(const SimplicialComplex& a, const SimplicialComplex& b) {
  auto facets = a.facets();
  for (auto s : b.facets()) {
    for (auto& i : s)
      if (i) i += a.vertices - 1;
    facets.push_back(std::move(s));
  }
  return SimplicialComplex::from_facets(std::move(facets));
}

void mixed_degree(Suite& s) {
  const auto m = moore(3);
  const auto circle = simplex_boundary(2);
  const Ring product(times_circle(m.complex), 3);
  const auto& k = product.complex();
  s.require("Kunneth dimensions of the product",
            product.betti(0) == 1 && product.betti(1) == 2 && product.betti(2) == 2 && product.betti(3) == 1);
  const Ring base(m.complex, 3), loop(circle, 3);
  VertexMap first, second;
  for (Index i = 0; i < k.vertices; ++i) {
    first.push_back(i / 3);
    second.push_back(i % 3);
  }
  const Pullback pi(product, base, first), q(product, loop, second);
  const auto x = pi.cochain(1, m.duals[0]), y = q.cochain(1, loop.basis(1)[0]);
  const auto yx = cup_product(k, 1, y, 1, x);
  const auto bx = bockstein(product, 1, x), bxy = bockstein(product, 2, yx);
  s.require("Bockstein commutes with projection", pi.apply(2, bockstein(base, 1, m.duals[0]).value) == bx.value);
  const auto y_bx = cup_product(k, 1, y, 2, bx.integral_cocycle);
  s.require("signed Bockstein derivation in degree three",
            !zero(bxy.value) && zero(product.coordinates(3, cochain_add(bxy.integral_cocycle, y_bx))));
  s.require("square-zero operation with target below top degree", zero(bockstein(product, 2, bx.integral_cocycle).value));
  const auto t = triple_massey(product, 2, yx, 1, x, 1, x);
  s.require("even first degree reverses the second sign",
            t && !t->contains_zero() && !t->indeterminacy.rank() && t->value == bxy.value);
  const auto p = inclusion_profile({product});
  s.require("three-dimensional space of cup length two",
            p.length[0][0] == 2 && p.product_rank(2, 3, 0, 0) == 1 && p.product_rank(3, 3, 0, 0) == 0);
  s.require("Bockstein to both degrees", p.bockstein_rank(2, 0, 0) == 1 && p.bockstein_rank(3, 0, 0) == 1);
}

bool reconstruct(const Barcode& b) {
  for (Index i = 0; i < b.rank.size(); ++i)
    for (Index j = i; j < b.rank.size(); ++j) {
      Index count = 0;
      for (const auto& bar : b.intervals)
        if (bar.begin <= i && j < bar.end) count += bar.multiplicity;
      if (count != b.rank[i][j]) return false;
    }
  return true;
}

void persistence(Suite& s) {
  const Ring circle(simplex_boundary(2), 5);
  const Pullback reverse(circle, circle, {0, 2, 1}), collapse(circle, circle, {0, 0, 0});
  s.require("reflection reverses oriented generator", reverse.apply(1, {1}) == Coordinates{4} && !reverse.ordered());
  s.require("reflection squared is identity", reverse.apply(1, reverse.apply(1, {3})) == Coordinates{3});
  s.require("collapsed edges map to zero", collapse.apply(1, {1}) == Coordinates{0} && collapse.ordered());
  const Cochain f{3, -2, 4};
  s.require("integral signed pullback commutes with coboundary",
            reverse.cochain(1, coboundary(circle.complex(), 0, f)) ==
                coboundary(circle.complex(), 0, reverse.cochain(0, f)));
  const auto graph = presentation_space({2, {}, {}});
  const auto surface = presentation_space({2, {comm}, {}});
  const auto wedge = presentation_space({2, {{}}, {}});
  const Ring torus(surface.complex, 5);
  const std::vector<Ring> filtration{Ring(graph.complex, 5), torus, Ring(cone(surface.complex), 5)};
  const auto p = inclusion_profile(filtration);
  s.require("cup length of graph, torus and cone", p.length == Table{{1, 1, 0}, {0, 2, 0}, {0, 0, 0}});
  s.require("two surviving generators", p.powers.at({1, 1}).intervals == std::vector<Interval>{{0, 2, 2}});
  s.require("one ephemeral twofold product", p.powers.at({2, 2}).intervals == std::vector<Interval>{{1, 2, 1}});
  const auto thin = inclusion_profile({Ring(wedge.complex, 5)});
  s.require("same Betti numbers, different cup length", thin.product_rank(1, 2, 0, 0) == 1 &&
                                                            thin.product_rank(1, 1, 0, 0) == 2 &&
                                                            thin.product_rank(2, 2, 0, 0) == 0 && thin.length[0][0] == 1);
  const Ring cp(complex_projective_plane_9(), 3);
  const VertexMap identity{0, 1, 2, 3, 4, 5, 6, 7, 8}, point(9);
  const auto sequence = cup_profile({cp, cp, cp}, {identity, point});
  s.require("projective plane square persists through identity", sequence.product_rank(2, 4, 0, 1) == 1);
  s.require("constant map kills square despite identical spaces", sequence.product_rank(2, 4, 0, 2) == 0);
  s.require("projective plane square has two bars",
            sequence.powers.at({2, 4}).intervals == std::vector<Interval>{{0, 2, 1}, {2, 3, 1}});
  const auto rp = inclusion_profile({Ring(projective_plane_6(), 2)});
  s.require("real projective plane square and Bockstein", rp.length[0][0] == 2 && rp.bockstein_rank(2, 0, 0) == 1);
  const auto m = moore(3);
  const auto killed = presentation_space({1, {{1, 1, 1}, {1}}, {}});
  const auto beta = inclusion_profile({Ring(simplex_boundary(2), 3), Ring(m.complex, 3), Ring(killed.complex, 3)});
  s.require("ordinary target persists beyond the operation image",
            beta.product_rank(1, 2, 1, 2) == 1 && beta.bockstein_rank(2, 1, 2) == 0 && beta.bockstein_rank(2, 1, 1) == 1);
  s.require("Bockstein image dies with its source", beta.bockstein.at(2).intervals == std::vector<Interval>{{1, 2, 1}});
  const Word zw{3, 4, -3, -4};
  const std::vector<Ring> two_tori{Ring(presentation_space({4, {comm}, {}}).complex, 5),
                                   Ring(presentation_space({4, {comm, zw}, {}}).complex, 5),
                                   Ring(presentation_space({4, {comm, zw, {1}}, {}}).complex, 5)};
  const auto overlap = inclusion_profile(two_tori);
  s.require("a product from each adjacent interval need not span the entire interval",
            overlap.product_rank(2, 2, 0, 1) == 1 && overlap.product_rank(2, 2, 1, 2) == 1 &&
                overlap.product_rank(2, 2, 0, 2) == 0 && overlap.product_rank(1, 2, 0, 2) == 1);
  s.require("overlapping cup bars split correctly",
            overlap.powers.at({2, 2}).intervals == std::vector<Interval>{{0, 2, 1}, {1, 3, 1}});
  const auto shapes = partition_profile(two_tori, inclusions(two_tori), {{1, 1}, {2}});
  s.require("in degree two a single partition gives the full product module",
            shapes.at({1, 1}).rank == overlap.powers.at({2, 2}).rank &&
                shapes.at({2}).rank == overlap.powers.at({1, 2}).rank);
  s.require("endpoint cup length can exceed interval length",
            overlap.length[0][0] == 2 && overlap.length[2][2] == 2 && overlap.length[0][2] == 1);
  bool audited = true;
  for (const auto* profile : {&p, &thin, &sequence, &rp, &beta, &overlap}) {
    for (const auto& entry : profile->powers)
      audited &= reconstruct(entry.second);
    for (const auto& entry : profile->bockstein)
      audited &= reconstruct(entry.second);
  }
  s.require("every interval multiplicity reconstructs all ranks", audited);
  auto relabelled = surface.complex.simplices[2];
  VertexMap rev(surface.complex.vertices);
  for (Index j = 0; j < rev.size(); ++j)
    rev[j] = rev.size() - 1 - j;
  for (auto& t : relabelled)
    for (auto& j : t)
      j = rev[j];
  const Ring target(SimplicialComplex::from_facets(std::move(relabelled)), 5);
  const Pullback pull(torus, target, rev);
  const Coordinates a{1, 0}, b{0, 1};
  s.require("nonordered relabelling preserves class multiplication",
            pull.apply(2, target.product(1, a, 1, b)) == torus.product(1, pull.apply(1, a), 1, pull.apply(1, b)));
  s.require("wrong arrow count rejected", rejected([&] { cup_profile({circle, circle}, {}); }));
  s.require("empty diagram rejected", rejected([&] { cup_profile({}, {}); }));
  s.require("nonsimplicial assignment rejected", rejected([&] { Pullback f(Ring(simplex(2), 5), circle, {0, 1, 2}); }));
  s.require("incorrect vertex count rejected", rejected([&] { Pullback f(circle, circle, {0, 1}); }));
  s.require("out-of-range vertex rejected", rejected([&] { Pullback f(circle, circle, {0, 0, 3}); }));
  s.require("different prime fields rejected", rejected([&] { Pullback f(circle, cp, {0, 1, 2}); }));
  s.require("invalid cochain pullback rejected", rejected([&] { reverse.cochain(0, {}); }));
  s.require("reversed rank endpoints rejected", rejected([&] { p.product_rank(2, 2, 1, 0); }));
  s.require("unknown Bockstein stage rejected", rejected([&] { p.bockstein_rank(2, 0, 3); }));
  s.require("degree-zero factors excluded", rejected([&] { p.product_rank(0, 0, 0, 2); }));
}

void partitions(Suite& s) {
  // X = CP² v S¹ v S³ and Y = (S³ x S¹) v S² have the same dimensions of every
  // power of the positive-degree ideal, but generate their top classes differently.
  const auto s1 = simplex_boundary(2), s2 = simplex_boundary(3), s3 = simplex_boundary(4);
  const Ring x(wedge(complex_projective_plane_9(), wedge(s1, s3)), 5), y(wedge(times_circle(s3), s2), 5);
  const auto xp = inclusion_profile({x}), yp = inclusion_profile({y});
  bool same = xp.length == yp.length && xp.length[0][0] == 2;
  for (Index d = 1; d <= 4; ++d) {
    same &= x.betti(d) == 1 && y.betti(d) == 1;
    for (Index l = 1; l <= d; ++l)
      same &= xp.product_rank(l, d, 0, 0) == yp.product_rank(l, d, 0, 0);
  }
  s.require("all Betti numbers and cup-power ranks agree", same);
  const std::vector<Partition> shapes{{1, 3}, {2, 2}, {1, 1, 2}, {4}, {4}, {1, 4}};
  const auto a = partition_profile({x}, {}, shapes), b = partition_profile({y}, {}, shapes);
  s.require("the projective wedge has a degree-two square", a.at({2, 2}).rank[0][0] == 1 && a.at({1, 3}).rank[0][0] == 0);
  s.require("the product wedge has a mixed degree-four product",
            b.at({2, 2}).rank[0][0] == 0 && b.at({1, 3}).rank[0][0] == 1);
  s.require("partitions beyond dimension or with zero intermediate span",
            b.at({1, 4}).intervals.empty() && b.at({1, 1, 2}).intervals.empty());
  s.require("duplicate requests and length-one partition", b.size() == 5 && b.at({4}).rank[0][0] == 1);
  const Ring three(times_circle(projective_plane_6()), 2);
  const auto unrestricted = inclusion_profile({three});
  const auto selected = partition_profile({three}, {}, {{1, 1, 1}, {1, 2}});
  s.require("length-three mixed product by Kunneth on the real plane times a circle",
            unrestricted.length[0][0] == 3 && selected.at({1, 1, 1}).rank[0][0] == 1 &&
                selected.at({1, 2}).rank[0][0] == 1 && unrestricted.product_rank(3, 3, 0, 0) == 1);
  s.require("empty partition rejected", rejected([&] { partition_profile({x}, {}, {{}}); }));
  s.require("zero part rejected", rejected([&] { partition_profile({y}, {}, {{0, 4}}); }));
  s.require("noncanonical partition rejected", rejected([&] { partition_profile({x}, {}, {{3, 1}}); }));
  s.require("partition sum overflow rejected",
            rejected([&] { partition_profile({x}, {}, {{1, std::numeric_limits<Index>::max()}}); }));
}

void tracked(Suite& s) {
  const auto last = presentation_space({3, {xxy, xz, comm}, {}});
  const std::vector<Ring> stages{Ring(presentation_space({3, {}, {}}).complex, 5),
                                 Ring(presentation_space({3, {xxy}, {}}).complex, 5),
                                 Ring(presentation_space({3, {xxy, xz}, {}}).complex, 5), Ring(last.complex, 5)};
  const auto &x = last.duals[0], &y = last.duals[1];
  const auto path = massey_profile(stages, inclusions(stages), 1, x, 1, x, 1, y);
  s.require("defined prefix has length three", path.defined_stages() == 3 && !path.values[3]);
  s.require("zero on graph, nonzero after attaching iterated commutator",
            path.values[0]->contains_zero() && !path.values[1]->contains_zero());
  s.require("growing indeterminacy leaves quotient class alive",
            path.values[2]->indeterminacy.rank() == 1 && !path.values[2]->contains_zero());
  s.require("quotient class lifetime stops at undefined stage",
            path.distinguished.intervals == std::vector<Interval>{{1, 3, 1}});
  s.require("quotient transport removes the new ambiguous direction",
            path.quotient.rank[1][2] == 1 && path.quotient.rank[2][2] == 1 && stages[2].betti(2) == 2);
  s.require("both Massey rank tables decompose into intervals",
            reconstruct(path.quotient) && reconstruct(path.distinguished));
  const auto none = massey_profile({stages.back()}, {}, 1, x, 1, x, 1, y);
  s.require("undefined everywhere gives no quotient",
            none.defined_stages() == 0 && none.values.size() == 1 && !none.values[0]);
  const Ring circle(simplex_boundary(2), 5);
  const auto z = circle.basis(1)[0];
  s.require("a nonordered map fails the strict cochain transport contract",
            rejected([&] { massey_profile({circle, circle}, {{0, 2, 1}}, 1, z, 1, z, 1, z); }));
  s.require("empty tracking diagram rejected", rejected([&] { massey_profile({}, {}, 1, z, 1, z, 1, z); }));
}
} // namespace

int main() {
  Suite suite;
  contraction(suite);
  presentations(suite);
  connecting(suite);
  triple(suite);
  mixed_degree(suite);
  persistence(suite);
  partitions(suite);
  tracked(suite);
  return suite.done();
}
