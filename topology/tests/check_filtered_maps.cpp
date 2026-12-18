#include <morphe/topology/filtered_maps.hpp>
#include <morphe/topology/filtered_morse.hpp>
#include <morphe/topology/constructions.hpp>
#include "filtered_helpers.hpp"

using namespace integral_tests;
static FilteredChains loop(Index birth) {
  CWComplex x;
  x.vertices = 1;
  x.edges = {{0, 0}};
  return FilteredChains(x, Filtration{{0}, {birth}, {}, {}}, {0, 1});
}

static bool iso(const Arrow& a) { return group(a.map.kernel().group, 0) && group(a.map.cokernel(), 0); }

int main() {
  Suite s;
  FilteredMap f(loop(1), loop(0), {column({1}), column({3})});
  s.require("degree three map", group(f.homology(2, 1).map.cokernel(), 0, {3}));
  s.require("early target not hit", group(f.homology(1, 1).map.cokernel(), 1));
  s.require("filtration drop vanishes on associated graded", f.spectral(0, 2, 1).map.image().invariants().trivial());
  auto cone = f.cone();
  s.require("cone inherits events", cone.events() == f.source().events() && cone.enters(2, 0) == 2);
  s.require("early cone infinite", group(cone.homology(1, 1).group, 1));
  s.require("final cone has degree-three torsion",
            group(cone.homology(1, 2).group, 0, {3}) && group(cone.homology(2, 2).group, 0));
  for (Index i = 0; i <= 2; ++i)
    for (Index k = 0; k <= 2; ++k)
      s.require("degree map exact at prefix " + std::to_string(i) + " degree " + std::to_string(k),
                exact(f.sequence(i, k)));
  auto false_seq = f.sequence(2, 1);
  false_seq.arrows[0](0, 0) = 6;
  s.require("wrong index in cone sequence refused", !exact(false_seq));
  false_seq = f.sequence(2, 1);
  false_seq.arrows[1].a.clear();
  s.require("truncated cone sequence map refused", !exact(false_seq));
  CWComplex pt;
  pt.vertices = 1;
  auto point = FilteredChains(pt, Filtration{{0}, {}, {}, {}}, {0, 1});
  auto collapse = FilteredMap(loop(1), point, {column({1}), Matrix(0, 1)});
  auto seq = collapse.sequence(2, 2);
  s.require("collapse cone has H2 of sphere", group(seq.terms[2].group, 1) && exact(seq));
  s.require("connecting homomorphism maps onto original loop",
            Submodule(seq.arrows[2]).index() == 1 && group(seq.terms[3].group, 1));
  s.require("absent target degree is zero", group(collapse.homology(2, 1).map.kernel().group, 1));
  s.require("raising component refused", rejects([] { FilteredMap(loop(0), loop(1), {column({1}), column({1})}); }));
  s.require("incompatible grid refused",
            rejects([&] { FilteredMap(point, FilteredChains(pt, Filtration{{0}, {}, {}, {}}), {column({1})}); }));
  s.require("malformed map component refused",
            rejects([] { FilteredMap(loop(0), loop(0), {column({1}), Matrix(2, 1)}); }));
  s.require("noncommuting map refused", rejects([] {
              auto x = correction();
              FilteredMap(x, x, {column({1}), Matrix::identity(2), Matrix(2, 2)});
            }));
  s.require("degree out of both complexes refused", rejects([&] { collapse.homology(0, 2); }));
  s.require("degree out of cone refused", rejects([&] { collapse.sequence(2, 3); }));

  // An existing Morse contraction supplies nontrivial chain maps in both
  // directions. They should induce isomorphisms from page one onward.
  auto x = projective_plane_6();
  auto grades = lower_star_filtration(x, Stages{0, 0, 1, 1, 2, 3});
  auto contraction = filtered_morse(x, grades);
  FilteredChains original(x.cw(), grades);
  FilteredChains reduced(contraction.reduced, contraction.stages, original.events());
  auto dense = [](const auto& sparse) {
    Components out;
    for (const auto& m : sparse)
      out.push_back(m.dense());
    return out;
  };
  auto project = FilteredMap(original, reduced, dense(contraction.projection));
  auto lift = FilteredMap(reduced, original, dense(contraction.inclusion));
  auto acyclic = project.cone();
  s.require("Morse reduction decreases size", reduced.width(1) < original.width(1));
  s.require("torsion remains in Morse model", group(reduced.homology(1, 4).group, 0, {2}));
  for (Index k = 0; k <= original.dimension(); ++k) {
    bool induced = true, spectral = true, naturality = true, commute = true, zero = true;
    Persistence h(original, k), g(reduced, k);
    for (Index p = 1; p <= original.length(); ++p) {
      auto down = project.homology(p, k), up = lift.homology(p, k);
      induced &= iso(down) && iso(up);
      zero &= group(acyclic.homology(k, p).group, 0);
      for (Index i = 0; i <= p; ++i)
        naturality &= down.matrix * h.arrow(i, p).matrix == g.arrow(i, p).matrix * project.homology(i, k).matrix;
      for (Index r = 1; r <= original.length(); ++r) {
        auto f = project.spectral(r, p, k);
        spectral &= iso(f) && iso(lift.spectral(r, p, k));
        if (p > r && k > 0) {
          auto a = page(original, r, p, k), b = page(reduced, r, p, k);
          commute &= b.outgoing.matrix * f.matrix == project.spectral(r, p - r, k - 1).matrix * a.outgoing.matrix;
        }
      }
    }
    auto tag = " in degree " + std::to_string(k);
    s.require("Morse isomorphisms on every level" + tag, induced);
    s.require("commuting persistence squares" + tag, naturality);
    s.require("Morse page isomorphisms" + tag, spectral);
    s.require("commuting squares of differentials" + tag, commute);
    s.require("acyclic projection cone" + tag, zero);
  }
  return s.done();
}
