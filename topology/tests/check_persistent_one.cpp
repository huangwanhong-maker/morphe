#include <morphe/topology/persistent_one.hpp>
#include <morphe/topology/flag_filtration.hpp>
#include "circle_common.hpp"

#include <random>

namespace {
using namespace circle_tests;
using Row = std::vector<int>;

// Independent small-prime elimination on rows of dense matrices.
Index rank(std::vector<Row> rows, int p) {
  Index r = 0;
  if (rows.empty()) return r;
  for (Index j = 0; j < rows.front().size() && r < rows.size(); ++j) {
    Index i = r;
    while (i < rows.size() && !rows[i][j])
      ++i;
    if (i == rows.size()) continue;
    std::swap(rows[i], rows[r]);
    for (Index h = r + 1; h < rows.size(); ++h) {
      int a = rows[h][j];
      for (Index l = j; l < rows[h].size(); ++l)
        rows[h][l] = (rows[r][j] * rows[h][l] - a * rows[r][l]) % p;
    }
    ++r;
  }
  return r;
}

// dim image(H1_s -> H1_t) = dim Z_s - dim B_t + rank(proj_{E_t\E_s} B_t).
Index image(const SimplicialComplex& k, const Filtration& f, Index s, Index t, int p) {
  std::vector<Row> edges, triangles, late;
  for (Index i = 0; i < k.count(1); ++i)
    if (f.edge[i] <= s) {
      const auto& e = k.simplices[1][i];
      Row r(k.vertices);
      r[e[0]] = -1;
      r[e[1]] = 1;
      edges.push_back(r);
    }
  for (Index i = 0; i < k.count(2); ++i)
    if (f.face[i] <= t) {
      const auto& a = k.simplices[2][i];
      Row r(k.count(1));
      r[k.find({a[0], a[1]})] = 1;
      r[k.find({a[1], a[2]})] = 1;
      r[k.find({a[0], a[2]})] = -1;
      triangles.push_back(r);
      for (Index e = 0; e < r.size(); ++e)
        if (f.edge[e] <= s) r[e] = 0;
      late.push_back(r);
    }
  return edges.size() - rank(edges, p) + rank(late, p) - rank(triangles, p);
}

void random_flags(Suite& suite) {
  std::mt19937 rng(7021);
  bool certificates = true, images = true, cw = true, restrictions = true;
  for (int trial = 0; trial < 60; ++trial) {
    Index n = 3 + rng() % 6;
    std::vector<FlagEdge> edges;
    for (Index i = 0; i < n; ++i)
      for (Index j = i + 1; j < n; ++j)
        if (rng() % 5) edges.push_back({i, j, rng() % 4});
    auto [k, f] = flag_filtration(n, edges, 3);
    for (int p : {2, 3, 5}) {
      auto bar = persistence(k, f, p);
      certificates &= verify(k, f, bar);
      for (Index s = 0; s <= 3; ++s)
        for (Index t = s; t <= 3; ++t) {
          Index count = 0;
          for (const auto& b : bar.bars)
            if (b.alive(s) && b.alive(t)) ++count;
          images &= count == image(k, f, s, t, p);
        }
      if (p == 2) {
        auto h = persistent_homology(k.cw(), f, true);
        Index count = 0;
        for (const auto& x : h.intervals)
          if (x.dimension == 1) {
            ++count;
            cw &= std::any_of(bar.bars.begin(), bar.bars.end(), [&](const auto& y) {
              return x.birth == y.birth && x.creator == y.creator && x.killer == y.killer && x.death == y.death;
            });
          }
        cw &= count == bar.bars.size();
      }
      for (Index j = 0; j < bar.bars.size(); ++j) {
        auto& b = bar.bars[j];
        if (!b.alive(b.birth)) continue;
        auto early = at(k, f, bar, j, b.birth);
        auto late = at(k, f, bar, j, b.death ? *b.death - 1 : 3);
        restrictions &= is_cocycle(early.complex, 1, early.cocycle, p) && is_cocycle(late.complex, 1, late.cocycle, p);
        for (Index i = 0; i < early.edges.size(); ++i) {
          auto e = std::lower_bound(late.edges.begin(), late.edges.end(), early.edges[i]);
          restrictions &= e != late.edges.end() && early.cocycle[i] == late.cocycle[e - late.edges.begin()];
        }
      }
    }
  }
  suite.require("180 prime-field annotation certificates, including empty and tied grades", certificates);
  suite.require("all 1800 interval ranks agree with direct cycle and projected boundary dimensions", images);
  suite.require("binary creator and killer pairs including diagonal agree with CW reduction", cw);
  suite.require("endpoint cocycles close and restrict compatibly", restrictions);
}
} // namespace

int main() {
  using namespace circle_tests;
  Suite s;
  auto [k, f] =
      flag_filtration(4, std::vector<FlagEdge>{{0, 1, 1}, {1, 2, 1}, {2, 3, 1}, {3, 0, 1}, {0, 2, 2}, {1, 3, 3}}, 2);
  auto b = persistence(k, f, 47);
  s.require("square interval and two diagonal pairs", verify(k, f, b) && b.bars.size() == 3 && b.betti(0) == 0 &&
                                                          b.betti(1) == 1 && b.betti(2) == 0 && b.bars[0].death == 2 &&
                                                          b.bars[1].death == 2 && b.bars[2].death == 3);
  s.require("half open intervals", rejected([&] { at(k, f, b, 0, 2); }) && rejected([&] { at(k, f, b, 1, 2); }));
  auto corrupt = b;
  corrupt.bars[0].representative.clear();
  s.require("missing pivot", !verify(k, f, corrupt) && rejected([&] { at(k, f, corrupt, 0, 1); }));
  corrupt = b;
  corrupt.bars[1].killer = b.bars[0].killer;
  s.require("reused triangle", !verify(k, f, corrupt));
  corrupt = b;
  corrupt.bars[0].representative[b.bars[2].creator] = 1;
  s.require("edge after death", !verify(k, f, corrupt));
  corrupt = b;
  corrupt.bars[1].representative[b.bars[0].creator] = 1;
  s.require("edge before creation", !verify(k, f, corrupt));
  corrupt = b;
  corrupt.bars[0].representative[0] = 1;
  s.require("support on forest", !verify(k, f, corrupt));
  corrupt = b;
  corrupt.bars[0].killer.reset();
  corrupt.bars[0].death.reset();
  s.require("missed death", !verify(k, f, corrupt));
  corrupt = b;
  corrupt.bars.pop_back();
  s.require("missed birth", !verify(k, f, corrupt));
  s.require("invalid fields", rejected([&] { persistence(k, f, 35); }) && rejected([&] { persistence(k, f, 0); }) &&
                                  rejected([&] { persistence(k, f, 18446744073709551557ULL); }));
  f.face[0] = 0;
  s.require("triangle before boundary", rejected([&] { persistence(k, f, 2); }));
  auto ring = SimplicialComplex::from_facets({{1, 2}, {2, 4}, {1, 4}}, 6);
  auto labels = lower_star_filtration(ring, std::vector<Index>{8, 0, 1, 4, 2, 5});
  auto forever = persistence(ring, labels, 3);
  auto sample = at(ring, labels, forever, 0, 2);
  s.require("noncontiguous vertex labels returned explicitly",
            sample.vertices == Simplex{1, 2, 4} && sample.complex.contains({0, 2}) && sample.complex.vertices == 3 &&
                forever.betti(std::numeric_limits<Index>::max()) == 1);
  auto rp = projective_plane_6();
  s.require("projective plane depends on characteristic",
            persistence(rp, constant(rp), 2).betti(0) == 1 && persistence(rp, constant(rp), 3).betti(0) == 0);
  auto tor = torus_7();
  auto big = persistence(tor, constant(tor), 2305843009213693951ULL);
  s.require("61-bit prime torus has two persistent classes", big.betti(0) == 2 && verify(tor, constant(tor), big));
  random_flags(s);
  return s.done();
}
