// Checks of elimination orders and treewidth (elimination.hpp).
//
// - Treewidths known: a path 1, a ring 2, K₅ 4, K₃,₃ 3, the cube 3, the 3 × 3 grid 3, Petersen's graph 4, a single vertex 0.
// - On 300 random graphs of at most 7 vertices the dynamic programme equals the least width over every order of elimination.
// - On 500 random graphs of at most 10 vertices, by the minimum-degree order: its width is never below the treewidth; it equals the
//   treewidth whenever that is at most 2, and whenever it is itself 3; the higher neighbourhoods are cliques of the filled graph,
//   every edge lies in a bag, and the width recomputed from the order agrees.
// - The connected order on 500 random connected graphs: the vertices that remain induce a connected subgraph at every step, and
//   every vertex but the last has an edge of the graph into its higher neighbourhood.
// - A ring of 8 is opened as a fan: every triangle of its decomposition holds the vertex eliminated last.
// - A ring of six with two bridges of one vertex has treewidth 2; the connected order, made to eliminate the bridges first, needs
//   a clique of 3: connectedness can cost width.
// - Refusals: more than 24 vertices for the exact treewidth; an edge that leaves the vertices.

#include <morphe/check.hpp>
#include <morphe/combinatorics/elimination.hpp>

#include <algorithm>
#include <random>
#include <set>
#include <string>
#include <vector>

namespace mc = morphe::combinatorics;
using Edges = std::vector<std::array<std::size_t, 2>>;

namespace {

Edges random_graph(std::size_t n, std::mt19937& rng, bool connected) {
  Edges E;
  if (connected)
    for (std::size_t v = 1; v < n; v++) E.push_back({rng() % v, v});
  const std::size_t extra = rng() % (n + 2);
  for (std::size_t e = 0; e < extra; e++) {
    const std::size_t u = rng() % n, v = rng() % n;
    if (u != v) E.push_back({u, v});
  }
  return E;
}

bool induced_connected(std::size_t n, const Edges& E, const std::vector<char>& in) {
  mc::Multigraph H;
  std::vector<std::size_t> id(n, SIZE_MAX);
  for (std::size_t v = 0; v < n; v++)
    if (in[v]) id[v] = H.vertices++;
  for (const auto& [u, v] : E)
    if (in[u] && in[v]) H.edges.push_back({id[u], id[v]});
  return H.vertices == 0 || mc::spanning_forest(H).components() == 1;
}

}  // namespace

int main() {
  morphe::Suite s;
  {
    Edges path, ring, k5, k33, cube, grid, petersen;
    for (std::size_t v = 0; v + 1 < 7; v++) path.push_back({v, v + 1});
    for (std::size_t v = 0; v < 7; v++) ring.push_back({v, (v + 1) % 7});
    for (std::size_t u = 0; u < 5; u++)
      for (std::size_t v = u + 1; v < 5; v++) k5.push_back({u, v});
    for (std::size_t u = 0; u < 3; u++)
      for (std::size_t v = 3; v < 6; v++) k33.push_back({u, v});
    for (std::size_t v = 0; v < 8; v++)
      for (std::size_t b = 0; b < 3; b++)
        if (!(v >> b & 1)) cube.push_back({v, v | (std::size_t{1} << b)});
    for (std::size_t r = 0; r < 3; r++)
      for (std::size_t c = 0; c < 3; c++) {
        if (c + 1 < 3) grid.push_back({3 * r + c, 3 * r + c + 1});
        if (r + 1 < 3) grid.push_back({3 * r + c, 3 * r + c + 3});
      }
    for (std::size_t v = 0; v < 5; v++) {
      petersen.push_back({v, (v + 1) % 5});
      petersen.push_back({5 + v, 5 + (v + 2) % 5});
      petersen.push_back({v, 5 + v});
    }
    const std::vector<std::size_t> got = {mc::treewidth(7, path), mc::treewidth(7, ring), mc::treewidth(5, k5),      mc::treewidth(6, k33),
                                          mc::treewidth(8, cube), mc::treewidth(9, grid), mc::treewidth(10, petersen), mc::treewidth(1, {})};
    s.equal("treewidths: a path, a ring, K5, K3,3, the cube, the 3 x 3 grid, Petersen's graph, one vertex", got, std::vector<std::size_t>{1, 2, 4, 3, 3, 3, 4, 0});
  }
  {
    std::mt19937 rng(11);
    std::size_t bad = 0;
    for (int trial = 0; trial < 300; trial++) {
      const std::size_t n = 1 + rng() % 7;
      const Edges E = random_graph(n, rng, false);
      std::vector<std::size_t> order(n);
      for (std::size_t v = 0; v < n; v++) order[v] = v;
      std::size_t least = SIZE_MAX;
      do least = std::min(least, mc::elimination_width(n, E, order));
      while (std::next_permutation(order.begin(), order.end()));
      bad += least != mc::treewidth(n, E);
    }
    s.require("on 300 random graphs the dynamic programme equals the least width over every order", bad == 0, std::to_string(bad) + " differ");
  }
  {
    std::mt19937 rng(12);
    std::size_t bad = 0, low = 0, three = 0;
    std::string why;
    for (int trial = 0; trial < 500; trial++) {
      const std::size_t n = 1 + rng() % 10;
      const Edges E = random_graph(n, rng, rng() % 2);
      const auto e = mc::eliminate(n, E, {}, false);
      const std::size_t tw = mc::treewidth(n, E);
      if (e.width < tw) bad++, why = "a width below the treewidth";
      if (tw <= 2) low++, bad += e.width != tw ? (why = "treewidth at most 2 missed", 1) : 0;
      if (e.width == 3) three++, bad += tw != 3 ? (why = "a width of 3 that is not the treewidth", 1) : 0;
      if (mc::elimination_width(n, E, e.order) != e.width) bad++, why = "the width recomputed differs";
      // Cliques in the filled graph, and every edge in a bag.
      std::set<std::pair<std::size_t, std::size_t>> filled;
      for (const auto& [u, v] : E)
        if (u != v) filled.insert({std::min(u, v), std::max(u, v)});
      for (const auto& [u, v] : e.fill) filled.insert({std::min(u, v), std::max(u, v)});
      std::vector<std::size_t> when(n);
      for (std::size_t i = 0; i < n; i++) when[e.order[i]] = i;
      for (std::size_t v = 0; v < n; v++)
        for (auto a : e.higher[v]) {
          if (when[a] < when[v]) bad++, why = "a higher neighbour eliminated earlier";
          for (auto b : e.higher[v])
            if (a < b && !filled.count({a, b})) bad++, why = "a higher neighbourhood that is no clique";
        }
      for (const auto& [u, v] : E) {
        if (u == v) continue;
        const std::size_t first = when[u] < when[v] ? u : v, other = first == u ? v : u;
        if (!std::count(e.higher[first].begin(), e.higher[first].end(), other)) bad++, why = "an edge in no bag";
      }
    }
    s.require("the minimum-degree order on 500 random graphs: exact to treewidth 3, its bags a tree decomposition", bad == 0,
              std::to_string(low) + " of treewidth at most 2, " + std::to_string(three) + " of width 3" + (bad ? "; " + why : ""));
  }
  {
    std::mt19937 rng(13);
    std::size_t bad = 0, wider = 0;
    for (int trial = 0; trial < 500; trial++) {
      const std::size_t n = 2 + rng() % 11;
      const Edges E = random_graph(n, rng, true);
      std::vector<std::size_t> rank(n);
      for (std::size_t v = 0; v < n; v++) rank[v] = v;
      std::shuffle(rank.begin(), rank.end(), rng);
      const auto e = mc::eliminate(n, E, rank, true);
      bad += !e.attached;
      std::vector<char> in(n, 1);
      for (auto v : e.order) {
        in[v] = 0;
        bad += !induced_connected(n, E, in);
      }
      const std::size_t tw = mc::treewidth(n, E);
      bad += e.width < tw;
      wider += e.width > tw;
      bad += mc::elimination_width(n, E, e.order) != e.width;
    }
    s.require("the connected order on 500 random connected graphs: what remains stays connected, every vertex attached by an edge of the graph", bad == 0,
              std::to_string(wider) + " wider than the treewidth");
  }
  {
    Edges ring;
    for (std::size_t v = 0; v < 8; v++) ring.push_back({v, (v + 1) % 8});
    const auto e = mc::eliminate(8, ring);
    const std::size_t last = e.order.back();
    bool fan = e.width == 2 && e.fill.size() == 5;
    for (std::size_t v = 0; v < 8; v++)
      if (e.higher[v].size() == 2) fan = fan && std::count(e.higher[v].begin(), e.higher[v].end(), last) == 1;
    s.require("a ring of 8 is opened as a fan about the vertex eliminated last, with 5 chords", fan);
  }
  {
    // x1..x5 = 0..4 and y = 5 a ring of six; z = 6 bridges x1 and x3, w = 7 bridges x3 and x5.
    const Edges E = {{0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 5}, {5, 0}, {0, 6}, {6, 2}, {2, 7}, {7, 4}};
    const std::vector<std::size_t> rank = {3, 4, 5, 6, 7, 0, 1, 2};
    const auto forced = mc::eliminate(8, E, rank, true), free = mc::eliminate(8, E, rank, false);
    s.require("a ring of six with two bridges: treewidth 2, found by minimum degree; the connected order with the bridges first needs 3",
              mc::treewidth(8, E) == 2 && free.width == 2 && forced.width == 3 && forced.attached,
              "connected " + std::to_string(forced.width) + ", minimum degree " + std::to_string(free.width));
  }
  {
    // The search. Without the rule of connection it decides the treewidth; with it, it is held to every order on small graphs.
    std::mt19937 rng(29);
    std::size_t bad = 0, same = 0, rescued = 0, lost = 0;
    for (int trial = 0; trial < 400; trial++) {
      const std::size_t n = 2 + rng() % 6;
      const Edges E = random_graph(n, rng, true);
      std::vector<std::size_t> rank(n);
      for (std::size_t v = 0; v < n; v++) rank[v] = v;
      std::shuffle(rank.begin(), rank.end(), rng);
      const std::size_t tw = mc::treewidth(n, E);
      // The least width over every order whose remaining vertices stay connected.
      std::vector<std::size_t> order(n);
      for (std::size_t v = 0; v < n; v++) order[v] = v;
      std::size_t least = n;
      do {
        std::vector<char> in(n, 1);
        bool connected = true;
        for (std::size_t i = 0; i + 1 < n && connected; i++) in[order[i]] = 0, connected = induced_connected(n, E, in);
        if (connected) least = std::min(least, mc::elimination_width(n, E, order));
      } while (std::next_permutation(order.begin(), order.end()));
      const auto greedy = mc::eliminate(n, E, rank, true);
      for (std::size_t k = 1; k <= 4; k++) {
        const auto free = mc::eliminate_within(n, E, k, rank, false);
        bad += !free.decided || free.found != (tw <= k);
        if (free.found) bad += mc::elimination_width(n, E, free.elimination.order) > k || free.elimination.width > k;
        const auto bound = mc::eliminate_within(n, E, k, rank, true);
        bad += !bound.decided || bound.found != (least <= k);
        if (bound.found) {
          bad += !bound.elimination.attached || mc::elimination_width(n, E, bound.elimination.order) != bound.elimination.width || bound.elimination.width > k;
          std::vector<char> in(n, 1);
          for (auto v : bound.elimination.order) in[v] = 0, bad += !induced_connected(n, E, in);
          if (greedy.width <= k) bad += bound.elimination.order != greedy.order, same++;
          else rescued++;
        }
        lost += !bound.found && tw <= k;
      }
    }
    s.require("the search on 400 random graphs: without connection it decides the treewidth; with it, the least width over every connected order; "
              "the greedy order when that is narrow enough",
              bad == 0, std::to_string(same) + " greedy orders kept, " + std::to_string(rescued) + " found where greedy was too wide, " +
                                           std::to_string(lost) + " within the treewidth yet with no connected order");
  }
  {
    Edges cube;
    for (std::size_t v = 0; v < 8; v++)
      for (std::size_t b = 0; b < 3; b++)
        if (!(v >> b & 1)) cube.push_back({v, v | (std::size_t{1} << b)});
    const auto free = mc::eliminate_within(8, cube, 3, {}, false), bound = mc::eliminate_within(8, cube, 3, {}, true), wide = mc::eliminate_within(8, cube, 4, {}, true);
    const Edges E = {{0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 5}, {5, 0}, {0, 6}, {6, 2}, {2, 7}, {7, 4}};
    const std::vector<std::size_t> rank = {3, 4, 5, 6, 7, 0, 1, 2};
    const auto bridged = mc::eliminate_within(8, E, 2, rank, true);
    s.require("the cube: an order of width 3, none that stays connected, one of width 4 that does; the ring with two bridges has a connected order of width 2",
              free.found && free.decided && bound.decided && !bound.found && wide.found && wide.elimination.attached && bridged.found &&
                  bridged.elimination.width == 2 && bridged.elimination.attached,
              std::string("cube connected at 3: ") + (bound.found ? "found" : "none") + "; bridged: " + (bridged.found ? "found" : "none"));
  }
  {
    bool many = false, leaves = false;
    try {
      mc::treewidth(25, {});
    } catch (const std::invalid_argument&) {
      many = true;
    }
    try {
      mc::eliminate(3, {{0, 5}});
    } catch (const std::out_of_range&) {
      leaves = true;
    }
    s.require("refusals: more than 24 vertices for the exact treewidth; an edge that leaves the vertices", many && leaves);
  }
  return s.done();
}
