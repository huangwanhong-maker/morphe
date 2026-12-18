#include "zigzag_common.hpp"

#include <morphe/topology/constructions.hpp>
#include <morphe/topology/zigzag_homology.hpp>

#include <algorithm>
#include <array>
#include <numeric>
#include <random>

namespace {
namespace mt = morphe::topology;
using K = mt::SimplicialComplex;

void homology(Suite& s) {
  const auto triangle = mt::simplex_boundary(2);
  const zz::Homology ring(triangle, 1), disc(mt::simplex(2), 1);
  s.require("triangle creates a loop", ring.dimension() == 1 && ring.cycle({0}) == zz::Column{0, 1, 2});
  s.require("disc fills a loop", !disc.dimension() && disc.coordinates({0, 1, 2}).empty());
  s.require("induced zero map", zz::inclusion(ring, disc) == zz::Map{0, {{}}});
  const zz::Homology point(mt::simplex(0), 0);
  s.require("unreduced H0", point.dimension() == 1);
  s.require("empty H0", !zz::Homology(K{}, 0).dimension());
  s.require("degree above dimension", !zz::Homology(triangle, 100).dimension());
  s.require("mod 2 projective plane", zz::Homology(mt::projective_plane_6(), 2).dimension() == 1 &&
                                          zz::Homology(mt::projective_plane_6(), 1).dimension() == 1);
  const zz::Homology torus(mt::torus_7(), 1);
  s.require("two independent torus classes", torus.dimension() == 2);
  s.require("identity on chosen basis", zz::inclusion(torus, torus) == zz::Map{2, {{0}, {1}}});
  s.require("linear combination round trip", torus.coordinates(torus.cycle({0, 1})) == zz::Column{0, 1});
  const auto& t = torus.complex();
  auto cycle = torus.cycle({1});
  for (auto edge : std::vector<mt::Simplex>{{0, 1}, {1, 3}, {0, 3}}) {
    const auto j = t.find(edge);
    const auto pos = std::lower_bound(cycle.begin(), cycle.end(), j);
    if (pos == cycle.end() || *pos != j)
      cycle.insert(pos, j);
    else
      cycle.erase(pos);
  }
  s.require("cycle translated by boundary", torus.coordinates(cycle) == zz::Column{1});
  s.require("higher degree", zz::Homology(mt::simplex_boundary(5), 4).dimension() == 1);

  const zz::Homology hex(K::from_facets({{0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 5}, {0, 5}}), 1);
  const zz::VertexMap twice{0, 1, 2, 0, 1, 2};
  const zz::VertexMap once{0, 1, 1, 1, 2, 0};
  s.require("degree two loop cancels mod two", !zz::rank(zz::induced(hex, ring, twice)));
  s.require("degenerate edges collapse", zz::rank(zz::induced(hex, ring, once)) == 1);
  s.require("constant simplicial map kills loop", !zz::rank(zz::induced(hex, ring, zz::VertexMap(6, 0))));
  s.require("nontrivial vertex renumbering", zz::induced(ring, ring, zz::VertexMap{2, 0, 1}) == zz::Map{1, {{0}}});
  const std::array complexes{hex.complex(), triangle, hex.complex()};
  const std::array maps{zz::SimplicialArrow{D::forward, twice}, zz::SimplicialArrow{D::backward, once}};
  const auto path = zz::homology_path(complexes, maps, 1);
  const auto bars = zz::decompose(path.path);
  s.require("explicit non-inclusion arrows", zz::verify(path.path, bars) && bars.size() == 2 && bars[0].first == 0 &&
                                                 bars[0].last() == 0 && bars[1].first == 1 && bars[1].last() == 2);
}

void bridges(Suite& s) {
  const std::vector<zz::Snapshot> data{{{20, 10}, {40, 20}}, {{40, 10}}};
  const auto u = zz::bridge(data, zz::Bridge::unite);
  const auto i = zz::bridge(data, zz::Bridge::intersect);
  s.require("stable labels and no phantom vertices", u.labels == zz::Columns{{10, 20, 40}, {10, 20, 40}, {10, 40}});
  s.require("intersection after face closure", i.labels[1] == zz::Column{10, 40} && !i.complexes[1].count(1));
  const auto loop = u.homology(1);
  const auto bars = zz::decompose(loop.path);
  s.require("bridge-only loop",
            zz::verify(loop.path, bars) && bars.size() == 1 && bars.front().first == 1 && bars.front().last() == 1);
  s.require("recover global cycle",
            u.global(1, 1, loop.cycle(bars.front(), 1)) == zz::Snapshot{{10, 20}, {10, 40}, {20, 40}});
  s.require("union has one component throughout", zz::rank_invariant(u.homology(0).path)[0][2] == 1);
  s.require("intersection loses loop", zz::decompose(i.homology(1).path).empty());
  const auto common = i.homology(0);
  const auto components = zz::decompose(common.path);
  s.require("intersection split", zz::verify(common.path, components) && components.size() == 2);
  s.require("intersection kernel is vertex sum",
            i.global(1, 0, common.cycle(components[1], 1)) == zz::Snapshot{{10}, {40}});

  const zz::Snapshot ring{{1, 5}, {5, 12}, {12, 1}};
  const zz::Snapshot disc{{1, 5, 12}};
  const std::array snapshots{ring, disc, ring, ring};
  const auto unions = zz::bridge(snapshots, zz::Bridge::unite).homology(1);
  s.require("loop dies and is reborn after deletion",
            zz::invert(zz::rank_invariant(unions.path)) == std::vector<zz::Multiplicity>{{0, 0, 1}, {4, 6, 1}});
  const auto intersections = zz::bridge(snapshots, zz::Bridge::intersect).homology(1);
  s.require("intersection semantics differ",
            zz::invert(zz::rank_invariant(intersections.path)) == std::vector<zz::Multiplicity>{{0, 1, 1}, {3, 6, 1}});
  const std::vector<zz::Snapshot> gap{{{12}}, {}, {{12}}};
  const auto empty = zz::bridge(gap, zz::Bridge::unite).homology(0);
  s.require("absence separates identical labels",
            zz::invert(zz::rank_invariant(empty.path)) == std::vector<zz::Multiplicity>{{0, 1, 1}, {3, 4, 1}});
  const std::vector<zz::Snapshot> large{{{std::numeric_limits<std::size_t>::max()}}};
  s.require("largest label is valid", zz::bridge(large, zz::Bridge::unite).complexes[0].vertices == 1);
}

void forward(Suite& s) {
  // Compare to the separate CW boundary reduction at every pair of stages.
  std::mt19937 rng(43);
  const auto torus = mt::torus_7();
  bool ranks = true, valid = true, lifts = true;
  for (int trial = 0; trial < 18; ++trial) {
    mt::Filtration f;
    f.vertex.resize(torus.vertices, 0);
    for (std::size_t i = 0; i < torus.count(1); ++i)
      f.edge.push_back(1 + rng() % 3);
    for (std::size_t i = 0; i < torus.count(2); ++i)
      f.face.push_back(3 + rng() % 2);
    const auto ordinary = mt::persistent_homology(torus.cw(), f);
    std::vector<K> stages;
    for (std::size_t threshold = 0; threshold < 5; ++threshold) {
      std::vector<mt::Simplex> cells;
      for (std::size_t d = 1; d <= 2; ++d)
        for (std::size_t j = 0; j < torus.count(d); ++j)
          if (f.stage(d, j) <= threshold) cells.push_back(torus.simplices[d][j]);
      stages.push_back(K::from_facets(cells, torus.vertices));
    }
    for (std::size_t degree = 0; degree <= 2; ++degree) {
      const auto path = zz::homology_path(stages, std::vector<zz::SimplicialArrow>(4), degree);
      const auto r = zz::rank_invariant(path.path);
      const auto bars = zz::decompose(path.path);
      valid &= zz::verify(path.path, bars);
      for (std::size_t i = 0; i < 5; ++i)
        for (std::size_t j = i; j < 5; ++j) {
          std::size_t expected = 0;
          for (const auto& v : ordinary.intervals)
            expected += v.dimension == degree && v.birth <= i && (!v.death || *v.death > j);
          ranks &= r[i][j] == expected;
        }
      for (const auto& b : bars)
        for (auto t = b.first; t <= b.last(); ++t)
          lifts &= path.spaces[t].coordinates(path.cycle(b, t)) == b.at(t);
    }
  }
  s.require("all ranks against ordinary CW persistence", ranks);
  s.require("all forward certificates", valid);
  s.require("all representatives lift to cycles", lifts);
}

void invalid(Suite& s) {
  const zz::Homology ring(mt::simplex_boundary(2), 1);
  s.require("noncycle rejected", rejects([&] { ring.coordinates({0}); }));
  s.require("invalid class", rejects([&] { ring.cycle({1}); }));
  s.require("duplicate chain index", rejects([&] { ring.coordinates({0, 0}); }));
  s.require("bad map shape", rejects([&] { zz::induced(ring, ring, zz::VertexMap{0, 1}); }));
  s.require("bad vertex image", rejects([&] { zz::induced(ring, ring, zz::VertexMap{0, 1, 3}); }));
  s.require("mixed degree", rejects([&] { zz::inclusion(ring, zz::Homology(ring.complex(), 0)); }));
  s.require("higher simplex also validated", rejects([&] { zz::inclusion(zz::Homology(mt::simplex(2), 1), ring); }));
  auto malformed = mt::simplex(2);
  malformed.simplices[1].pop_back();
  s.require("missing face", rejects([&] { zz::Homology(malformed, 1); }));
  malformed = mt::simplex(2);
  malformed.simplices[2][0] = {0, 0, 2};
  s.require("repeated simplex vertex", rejects([&] { zz::Homology(malformed, 0); }));
  s.require("empty input path", rejects([] { zz::homology_path({}, {}, 0); }));
  s.require("missing simplicial arrow",
            rejects([&] { zz::homology_path(std::array{ring.complex(), ring.complex()}, {}, 0); }));
  s.require("missing snapshots", rejects([] { zz::bridge({}, zz::Bridge::unite); }));
  s.require("empty generator", rejects([] { zz::bridge(std::vector<zz::Snapshot>{{{}}}, zz::Bridge::unite); }));
  s.require("repeated ID in simplex", rejects([] { zz::bridge(std::vector<zz::Snapshot>{{{2, 2}}}, zz::Bridge::unite); }));
}
} // namespace
int main() {
  Suite s;
  homology(s);
  bridges(s);
  forward(s);
  invalid(s);
  return s.done();
}
