#include "zigzag_common.hpp"

#include <morphe/topology/bifiltration.hpp>
#include <morphe/topology/constructions.hpp>

#include <algorithm>
#include <array>
#include <map>
#include <random>

namespace {
namespace mt = morphe::topology;
using G = zz::Grade;

bool reconstructed(const zz::GridModule& grid) {
  const zz::GridRanks r(grid);
  const auto terms = zz::signed_rectangles(r);
  for (std::size_t y = 0; y < r.height(); ++y)
    for (std::size_t x = 0; x < r.width(); ++x)
      for (std::size_t j = y; j < r.height(); ++j)
        for (std::size_t i = x; i < r.width(); ++i) {
          std::int64_t actual = 0;
          for (const auto& term : terms)
            if (term.low.x <= x && term.low.y <= y && i <= term.high.x && j <= term.high.y) actual += term.coefficient;
          if (actual != static_cast<std::int64_t>(r.at({x, y}, {i, j}))) return false;
        }
  return true;
}

// Two modules with identical ranks on all comparable pairs. In one the
// images at the last vertex coincide, in the other they span a plane.
zz::GridModule fork(bool coincide) {
  const std::size_t j = coincide ? 0 : 1;
  return {2, 2, {0, 1, 1, 2}, {{1, {}}, {2, {{0}}}}, {{1, {}}, {2, {{j}}}}};
}

void indistinguishable(Suite& s) {
  const auto a = fork(true), b = fork(false);
  const auto x = zz::signed_rectangles(zz::GridRanks(a)), y = zz::signed_rectangles(zz::GridRanks(b));
  s.require("equal signed rank expansions", x == y && x.size() == 2);
  s.require("fork reconstruction", reconstructed(a) && reconstructed(b));
  s.require("common image leaves one generator and one relation",
            zz::bigraded_betti(a).back() == zz::BigradedBetti{1, 1, 0});
  s.require("independent images span", zz::bigraded_betti(b).back() == zz::BigradedBetti{0, 0, 0});
  const std::array walk{G{0, 1}, G{1, 1}, G{1, 0}};
  const auto through = zz::restrict_path(a, walk);
  s.require("backward leg orientation", through.arrows[1].direction == D::backward);
  s.require("common image supports spanning section", zz::rank_invariant(through)[0][2] == 1);
  s.require("distinct images prevent spanning section", zz::rank_invariant(zz::restrict_path(b, walk))[0][2] == 0);
  const auto repeat = zz::restrict_path(b, std::array{G{1, 1}, G{1, 1}, G{1, 1}});
  s.require("equal steps are identity",
            zz::invert(zz::rank_invariant(repeat)) == std::vector<zz::Multiplicity>{{0, 2, 2}});
}

void module_examples(Suite& s) {
  // One loop born at (0,0) filled only once both thresholds are reached.
  const auto k = mt::simplex(2);
  const mt::Filtration fx{{0, 0, 0}, {0, 0, 0}, {3}, {}}, fy{{0, 0, 0}, {0, 0, 0}, {7}, {}};
  const zz::Column horizontal{0, 3}, vertical{0, 7};
  const auto h = zz::bifiltration(k, fx, fy, horizontal, vertical, 1);
  s.require("threshold labels", h.levels_x == horizontal && h.levels_y == vertical);
  s.require("L-shaped support", h.module.dimensions == zz::Column{1, 1, 1, 0});
  const auto terms = zz::signed_rectangles(zz::GridRanks(h.module));
  s.require("signed rectangle cancellation",
            terms == std::vector<zz::SignedRectangle>{{{0, 0}, {0, 0}, -1}, {{0, 0}, {1, 0}, 1}, {{0, 0}, {0, 1}, 1}});
  s.require("reconstruction with a negative term", reconstructed(h.module));
  s.require("one relation where disc enters",
            zz::bigraded_betti(h.module) == std::vector<zz::BigradedBetti>{{1, 0, 0}, {0, 0, 0}, {0, 0, 0}, {0, 1, 0}});
  const std::array path{G{1, 0}, G{0, 0}, G{0, 1}};
  const auto p = zz::restrict_path(h.module, path);
  const auto bars = zz::decompose(p);
  s.require("compatible loop around corner", bars.size() == 1 && zz::verify(p, bars));
  s.require("lift to named edges", h.cycle(path[0], bars[0].at(0)) == std::vector<mt::Simplex>{{0, 1}, {0, 2}, {1, 2}});
  s.require("composite becomes zero", !zz::rank(zz::restrict_path(h.module, std::array{G{0, 0}, G{1, 1}}).arrows[0].map));

  // Separate filling triangles on independent scales via a formal simple module.
  const zz::GridModule point{2, 2, {1, 0, 0, 0}, {{0, {{}}}, {0, {}}}, {{0, {{}}}, {0, {}}}};
  s.require("two relations have a syzygy",
            zz::bigraded_betti(point) == std::vector<zz::BigradedBetti>{{1, 0, 0}, {0, 1, 0}, {0, 1, 0}, {0, 0, 1}});
  s.require("singleton rank support",
            zz::signed_rectangles(zz::GridRanks(point)) == std::vector<zz::SignedRectangle>{{{0, 0}, {0, 0}, 1}});
  const auto empty = zz::bifiltration(mt::SimplicialComplex{}, {}, {}, horizontal, vertical, 0);
  s.require("empty restriction", zz::signed_rectangles(zz::GridRanks(empty.module)).empty());
  const auto sparse = mt::lower_star_filtration(k, zz::Column{2, 3, 1});
  const auto delayed = zz::bifiltration(k, sparse, sparse, zz::Column{0, 1, 2, 3}, zz::Column{3}, 0);
  s.require("no phantom early vertices", delayed.module.dimensions == zz::Column{0, 1, 1, 1});
  s.require("cycle lift through sparse labels", delayed.cycle({1, 0}, {0}) == std::vector<mt::Simplex>{{2}});
  s.require("one-axis persistence",
            zz::signed_rectangles(zz::GridRanks(delayed.module)) == std::vector<zz::SignedRectangle>{{{1, 0}, {3, 0}, 1}});
}

void rectangles(Suite& s) {
  std::mt19937 rng(91);
  bool recovered = true, betti = true;
  for (int trial = 0; trial < 60; ++trial) {
    const std::size_t width = 1 + rng() % 5, height = 1 + rng() % 5;
    zz::GridModule g{width, height, {}, {}, {}};
    std::vector<zz::Column> active(width * height);
    std::map<std::array<std::size_t, 4>, int> counts;
    std::vector<zz::BigradedBetti> exact(active.size());
    for (std::size_t j = 0; j < 12; ++j) {
      auto x = rng() % width, y = rng() % height;
      auto a = x + rng() % (width - x), b = y + rng() % (height - y);
      ++counts[{x, y, a, b}];
      for (auto i = x; i <= a; ++i)
        for (auto k = y; k <= b; ++k)
          active[g.index({i, k})].push_back(j);
      ++exact[g.index({x, y})].generators;
      if (a + 1 < width) ++exact[g.index({a + 1, y})].relations;
      if (b + 1 < height) ++exact[g.index({x, b + 1})].relations;
      if (a + 1 < width && b + 1 < height) ++exact[g.index({a + 1, b + 1})].syzygies;
    }
    for (std::size_t j = 0; j < active.size(); ++j) {
      const auto& target = active[j];
      g.dimensions.push_back(target.size());
      const auto arrow = [&](std::size_t i) {
        zz::Map f{target.size(), {}};
        for (auto id : active[i]) {
          auto it = std::find(target.begin(), target.end(), id);
          f.columns.push_back(it == target.end() ? zz::Column{}
                                                 : zz::Column{static_cast<std::size_t>(it - target.begin())});
        }
        return f;
      };
      if (j % width) g.horizontal.push_back(arrow(j - 1));
      if (j >= width) g.vertical.push_back(arrow(j - width));
    }
    const auto result = zz::signed_rectangles(zz::GridRanks(g));
    recovered &= result.size() == counts.size();
    for (const auto& r : result)
      recovered &= counts[{r.low.x, r.low.y, r.high.x, r.high.y}] == r.coefficient;
    betti &= zz::bigraded_betti(g) == exact;
  }
  s.require("recover arbitrary rectangle direct sums", recovered);
  s.require("Koszul dimensions match rectangle resolutions", betti);
}

void comparison(Suite& s) {
  // Assign scalar stage 0 to p, 1 to q minus p, 2 elsewhere. Spanning bars
  // in ordinary CW persistence independently compute the rank from p to q.
  const auto k = mt::torus_7();
  const auto cw = k.cw();
  const zz::Column levels{0, 1, 2, 3};
  std::mt19937 random(542);
  bool match = true, identity = true, inversion = true;
  for (int trial = 0; trial < 5; ++trial) {
    zz::Column a(k.vertices), b(k.vertices);
    for (auto& x : a)
      x = random() % 4;
    for (auto& y : b)
      y = random() % 4;
    const auto fx = mt::lower_star_filtration(k, a), fy = mt::lower_star_filtration(k, b);
    std::vector<zz::GridRanks> ranks;
    for (std::size_t d = 0; d < 3; ++d) {
      const auto h = zz::bifiltration(k, fx, fy, levels, levels, d);
      ranks.emplace_back(h.module);
      inversion &= reconstructed(h.module);
      const auto betti = zz::bigraded_betti(h.module);
      for (std::size_t j = 0; j < 16; ++j) {
        const auto x = j % 4, y = j / 4;
        const auto& dims = h.module.dimensions;
        identity &= betti[j].generators + betti[j].syzygies + (x ? dims[j - 1] : 0) + (y ? dims[j - 4] : 0) ==
                    dims[j] + (x && y ? dims[j - 5] : 0) + betti[j].relations;
      }
    }
    for (auto x : levels)
      for (auto y : levels)
        for (auto i : levels)
          for (auto j : levels)
            if (i >= x && j >= y) {
              mt::Filtration f;
              for (std::size_t d = 0; d < 3; ++d) {
                auto& level = d == 0 ? f.vertex : d == 1 ? f.edge : f.face;
                for (std::size_t face = 0; face < k.count(d); ++face) {
                  auto sx = fx.stage(d, face), sy = fy.stage(d, face);
                  level.push_back(sx <= x && sy <= y ? 0 : sx <= i && sy <= j ? 1 : 2);
                }
              }
              const auto ordinary = mt::persistent_homology(cw, f);
              std::array<std::size_t, 3> counts{};
              for (const auto& bar : ordinary.intervals)
                if (!bar.birth && (!bar.death || *bar.death > 1)) ++counts[bar.dimension];
              for (std::size_t d = 0; d < 3; ++d)
                match &= ranks[d].at({x, y}, {i, j}) == counts[d];
            }
  }
  s.require("1500 comparable ranks against scalar reductions", match);
  s.require("Koszul Euler identity at every grade", identity);
  s.require("signed reconstruction across all grades", inversion);
}

void invalid(Suite& s) {
  auto g = fork(false);
  g.dimensions[0] = 1;
  g.horizontal[0].columns = {{0}};
  g.vertical[0].columns = {{0}};
  s.require("noncommuting square", rejects([&] { zz::validate(g); }));
  g = fork(false);
  g.horizontal.pop_back();
  s.require("missing grid arrow", rejects([&] { zz::bigraded_betti(g); }));
  g = fork(false);
  g.vertical[1].columns = {{2}};
  s.require("bad column validated before composition", rejects([&] { zz::GridRanks ranks(g); }));
  g = fork(true);
  const zz::GridRanks r(g);
  s.require("incomparable query", rejects([&] { r.at({1, 0}, {0, 1}); }));
  s.require("outside grid", rejects([&] { r.at({0, 0}, {2, 1}); }));
  s.require("incomparable step", rejects([&] { zz::restrict_path(g, std::array{G{1, 0}, G{0, 1}}); }));
  s.require("empty walk", rejects([&] { zz::restrict_path(g, {}); }));
  s.require("upper boundary", rejects([&] { g.up({0, 1}); }));
  s.require("empty grid", rejects([] { zz::validate(zz::GridModule{}); }));
  s.require("overflow grid",
            rejects([] { zz::validate(zz::GridModule{2, std::numeric_limits<std::size_t>::max(), {}, {}, {}}); }));
  const auto k = mt::simplex(1);
  const mt::Filtration fx{{1, 1}, {1}, {}, {}}, bad{{1, 1}, {0}, {}, {}};
  const zz::Column levels{1, 2};
  s.require("face monotonicity required", rejects([&] { zz::bifiltration(k, fx, bad, levels, levels, 0); }));
  s.require("thresholds strictly increasing", rejects([&] { zz::bifiltration(k, fx, fx, levels, zz::Column{1, 1}, 0); }));
  s.require("nonempty axes", rejects([&] { zz::bifiltration(k, fx, fx, levels, {}, 0); }));
}
} // namespace
int main() {
  Suite s;
  indistinguishable(s);
  module_examples(s);
  rectangles(s);
  comparison(s);
  invalid(s);
  return s.done();
}
