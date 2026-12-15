// Elimination orders of a graph, the tree decompositions they are, and treewidth.
//
// Eliminating a vertex v of a graph joins its neighbours into a clique (the edges added are the fill) and removes it. An order of
// elimination v₁, …, vₙ gives each vertex its higher neighbourhood N⁺(v): its neighbours, in the graph as filled so far, among the
// vertices eliminated after it; N⁺(v) is a clique of the filled graph. The bags {v} ∪ N⁺(v), each hung on the bag of the first
// vertex of N⁺(v) to be eliminated, form a tree decomposition whose width is max |N⁺(v)|, and every tree decomposition arises so
// (Bodlaender 1998, "A partial k-arboretum of graphs with bounded treewidth", Theor. Comput. Sci. 209, 1–45, Theorem 6 and the
// discussion of perfect elimination schemes). Read backwards, the order builds the filled graph, a subgraph of a k-tree, one
// vertex at a time, each new vertex joined to a clique already present.
//
// eliminate() chooses the order greedily:
//
//   1. (when `connected`) only a vertex that is no cut vertex of the graph induced on the vertices that remain;
//   2. of the least degree in the filled graph;
//   3. adjacent, in the graph, to the vertex eliminated last, if any such;
//   4. of the least rank (the caller's, else its index).
//
// - With rule 1 the vertices that remain always induce a connected subgraph of a connected graph, so every vertex but the last
//   has an edge *of the graph* into N⁺(v): read backwards, the order is a search of the graph in which each new vertex is attached
//   by an edge of the graph, never by fill alone. A vertex that is no cut vertex always exists (the ends of a longest path).
// - Without rule 1 the order is the minimum-degree heuristic. A graph has treewidth at most 2 exactly when vertices of degree at
//   most 2 can be eliminated until none remain (the series, parallel and pendant reductions: Arnborg and Proskurowski 1986,
//   "Characterization and recognition of partial 3-trees", SIAM J. Alg. Disc. Meth. 7, 305–314, §2; every graph of treewidth at
//   most 2 has such a vertex and elimination yields a minor). So a width of 0, 1 or 2 from the minimum-degree order is the
//   treewidth, and a width of 3 is the treewidth too (it is above 2 and at most 3). Above 3 it is an upper bound.
// - Rule 1 may cost width: on a graph of treewidth 2 the connected order can need a clique of 3 (see the checks). The width it
//   reports is its own, an upper bound on the treewidth.
// - Rule 3 keeps the order peeling where it last peeled, so that a ring is opened as a fan about one of its vertices.
//
// eliminate_within() searches instead of choosing: it returns the first order, in the order of the rules above, whose width is at
// most a given k, or says that there is none. It is a depth-first search over orders that tries at each step the vertices allowed
// (rule 1, and a degree of at most k in the filled graph) in the order of rules 2 to 4, and remembers the sets of remaining
// vertices from which it failed: the filled graph on the vertices that remain depends only on which vertices were eliminated (two
// are adjacent exactly when a path joins them through eliminated vertices), so a set that failed once fails always. When the
// greedy order has width at most k the search never turns back and returns that very order. Without rule 1 it decides whether the
// treewidth is at most k; with it, whether the graph can be built one vertex at a time, each new vertex joined by an edge of the
// graph to a clique of at most k vertices of the filled graph, which can fail at k equal to the treewidth (the cube, of treewidth
// 3, cannot: see the checks). At most 64 vertices; the search stops, undecided, after `limit` steps (it is exponential at worst).
//
// treewidth() is exact for small graphs, by dynamic programming over subsets of the vertices (Bodlaender, Fomin, Koster, Kratsch
// and Thilikos 2012, "On exact algorithms for treewidth", ACM Trans. Algorithms 9, 12, §3: TW(S) = min over v in S of
// max(TW(S − v), |Q(S − v, v)|), Q(S, v) the vertices outside S ∪ {v} reached from v through S), in O(2ⁿ n³) time and 2ⁿ bytes;
// it refuses more than 24 vertices.
//
// Graphs here are simple: loops and repeated edges are read once. Complexity of eliminate(): O(n (n + m)) for the cut vertices
// and O(n³) at worst for the fill, with an n × n table; meant for graphs of at most a few thousand vertices.

#pragma once

#include <morphe/combinatorics/blocks.hpp>

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace morphe::combinatorics {

struct Elimination {
  std::vector<std::size_t> order;                // the vertices in the order eliminated
  std::vector<std::vector<std::size_t>> higher;  // per vertex: N⁺(v), ascending
  std::vector<std::array<std::size_t, 2>> fill;  // the edges added, in the order added
  std::size_t width = 0;                         // max |N⁺(v)|
  bool attached = true;                          // every vertex with N⁺(v) not empty has an edge of the graph into it
};

inline Elimination eliminate(std::size_t n, const std::vector<std::array<std::size_t, 2>>& edges, const std::vector<std::size_t>& rank = {},
                             bool connected = true) {
  if (!rank.empty() && rank.size() != n) throw std::invalid_argument("morphe::combinatorics::eliminate: a rank for each vertex");
  std::vector<char> real(n * n, 0), filled(n * n, 0);
  for (const auto& [u, v] : edges) {
    if (u >= n || v >= n) throw std::out_of_range("morphe::combinatorics::eliminate: an edge leaves the vertices");
    if (u == v) continue;
    real[u * n + v] = real[v * n + u] = filled[u * n + v] = filled[v * n + u] = 1;
  }
  std::vector<std::size_t> degree(n, 0);
  for (std::size_t u = 0; u < n; u++)
    for (std::size_t v = 0; v < n; v++) degree[u] += filled[u * n + v];
  std::vector<char> gone(n, 0);
  Elimination out;
  out.higher.assign(n, {});
  std::size_t last = SIZE_MAX;
  for (std::size_t step = 0; step < n; step++) {
    std::vector<char> cut(n, 0);
    if (connected) {
      Multigraph H;
      std::vector<std::size_t> id(n, SIZE_MAX), back;
      for (std::size_t v = 0; v < n; v++)
        if (!gone[v]) id[v] = H.vertices++, back.push_back(v);
      for (std::size_t u = 0; u < n; u++) {
        if (gone[u]) continue;
        for (std::size_t v = u + 1; v < n; v++)
          if (!gone[v] && real[u * n + v]) H.edges.push_back({id[u], id[v]});
      }
      const auto b = blocks(H);
      for (std::size_t i = 0; i < H.vertices; i++) cut[back[i]] = b.cut[i];
    }
    std::size_t best = SIZE_MAX;
    const auto better = [&](std::size_t a, std::size_t b) {  // a before b
      if (degree[a] != degree[b]) return degree[a] < degree[b];
      const bool na = last != SIZE_MAX && real[a * n + last], nb = last != SIZE_MAX && real[b * n + last];
      if (na != nb) return na;
      const std::size_t ra = rank.empty() ? a : rank[a], rb = rank.empty() ? b : rank[b];
      return ra != rb ? ra < rb : a < b;
    };
    for (std::size_t v = 0; v < n; v++) {
      if (gone[v] || cut[v]) continue;
      if (best == SIZE_MAX || better(v, best)) best = v;
    }
    const std::size_t v = best;
    std::vector<std::size_t>& N = out.higher[v];
    for (std::size_t u = 0; u < n; u++)
      if (!gone[u] && u != v && filled[v * n + u]) N.push_back(u);
    out.width = std::max(out.width, N.size());
    if (!N.empty()) {
      bool edge = false;
      for (auto u : N) edge = edge || real[v * n + u];
      out.attached = out.attached && edge;
    }
    for (std::size_t i = 0; i < N.size(); i++)
      for (std::size_t j = i + 1; j < N.size(); j++) {
        const std::size_t a = N[i], b = N[j];
        if (!filled[a * n + b]) {
          filled[a * n + b] = filled[b * n + a] = 1;
          degree[a]++, degree[b]++;
          out.fill.push_back({a, b});
        }
      }
    for (auto u : N) degree[u]--;
    gone[v] = 1;
    out.order.push_back(v);
    last = v;
  }
  return out;
}

struct Search {
  bool decided = false;      // false: the search was cut short, or the graph has more than 64 vertices and the greedy order failed
  bool found = false;        // an order of width at most k exists, and `elimination` is the first of them
  Elimination elimination;
  std::size_t steps = 0;
};

inline Search eliminate_within(std::size_t n, const std::vector<std::array<std::size_t, 2>>& edges, std::size_t k,
                               const std::vector<std::size_t>& rank = {}, bool connected = true, std::size_t limit = 2000000) {
  if (!rank.empty() && rank.size() != n) throw std::invalid_argument("morphe::combinatorics::eliminate_within: a rank for each vertex");
  Search out;
  if (n > 64) {
    out.elimination = eliminate(n, edges, rank, connected);
    out.found = out.elimination.width <= k;
    out.decided = out.found;
    return out;
  }
  std::array<std::uint64_t, 64> real{}, filled{};
  for (const auto& [u, v] : edges) {
    if (u >= n || v >= n) throw std::out_of_range("morphe::combinatorics::eliminate_within: an edge leaves the vertices");
    if (u == v) continue;
    real[u] |= std::uint64_t{1} << v, real[v] |= std::uint64_t{1} << u;
  }
  filled = real;
  const auto bit = [](std::size_t v) { return std::uint64_t{1} << v; };
  const auto order_of = [&](std::size_t v) { return rank.empty() ? v : rank[v]; };
  // v is no cut vertex of the graph on R: its neighbours in R − v are joined in R − v.
  const auto no_cut = [&](std::uint64_t R, std::size_t v) {
    const std::uint64_t rest = R & ~bit(v), around = real[v] & rest;
    if (!around) return true;
    std::uint64_t seen = around & (~around + 1), frontier = seen;
    while (frontier) {
      const std::size_t u = static_cast<std::size_t>(std::countr_zero(frontier));
      frontier &= frontier - 1;
      const std::uint64_t next = real[u] & rest & ~seen;
      seen |= next, frontier |= next;
    }
    return (around & ~seen) == 0;
  };
  struct Hash {
    std::size_t operator()(std::uint64_t x) const { return static_cast<std::size_t>((x ^ (x >> 29)) * 0x9E3779B97F4A7C15ull); }
  };
  std::vector<std::vector<std::uint64_t>> table(1024);
  const auto failed = [&](std::uint64_t R) {
    for (auto x : table[Hash{}(R) & 1023])
      if (x == R) return true;
    return false;
  };
  std::vector<std::size_t> order;
  std::vector<std::uint64_t> higher(n, 0);
  bool cut_short = false;
  const auto search = [&](auto&& self, std::uint64_t R, const std::array<std::uint64_t, 64>& F, std::size_t last) -> bool {
    if (!R) return true;
    if (++out.steps > limit) return cut_short = true, false;
    std::vector<std::size_t> candidates;
    for (std::uint64_t rest = R; rest; rest &= rest - 1) {
      const std::size_t v = static_cast<std::size_t>(std::countr_zero(rest));
      if (static_cast<std::size_t>(std::popcount(F[v] & R)) > k) continue;
      if (connected && !no_cut(R, v)) continue;
      candidates.push_back(v);
    }
    std::sort(candidates.begin(), candidates.end(), [&](std::size_t a, std::size_t b) {
      const int da = std::popcount(F[a] & R), db = std::popcount(F[b] & R);
      if (da != db) return da < db;
      const bool na = last != SIZE_MAX && (real[a] >> last & 1), nb = last != SIZE_MAX && (real[b] >> last & 1);
      if (na != nb) return na;
      return order_of(a) != order_of(b) ? order_of(a) < order_of(b) : a < b;
    });
    for (auto v : candidates) {
      const std::uint64_t rest = R & ~bit(v), N = F[v] & rest;
      if (failed(rest)) continue;
      std::array<std::uint64_t, 64> G = F;
      for (std::uint64_t m = N; m; m &= m - 1) {
        const std::size_t a = static_cast<std::size_t>(std::countr_zero(m));
        G[a] |= N & ~bit(a);
      }
      order.push_back(v), higher[v] = N;
      if (self(self, rest, G, v)) return true;
      order.pop_back();
      if (cut_short) return false;
      table[Hash{}(rest) & 1023].push_back(rest);
    }
    return false;
  };
  out.found = search(search, n == 64 ? ~std::uint64_t{0} : bit(n) - 1, filled, SIZE_MAX);
  out.decided = !cut_short;
  if (!out.found) return out;
  Elimination& E = out.elimination;
  E.order = order;
  E.higher.assign(n, {});
  std::array<std::uint64_t, 64> F = real;
  for (auto v : order) {
    const std::uint64_t N = higher[v];
    std::vector<std::size_t>& H = E.higher[v];
    for (std::uint64_t m = N; m; m &= m - 1) H.push_back(static_cast<std::size_t>(std::countr_zero(m)));
    E.width = std::max(E.width, H.size());
    if (N && !(real[v] & N)) E.attached = false;
    for (std::size_t i = 0; i < H.size(); i++)
      for (std::size_t j = i + 1; j < H.size(); j++)
        if (!(F[H[i]] >> H[j] & 1)) F[H[i]] |= bit(H[j]), F[H[j]] |= bit(H[i]), E.fill.push_back({H[i], H[j]});
  }
  return out;
}

// The width of a given order of elimination, computed apart from eliminate(): the largest higher neighbourhood.
inline std::size_t elimination_width(std::size_t n, const std::vector<std::array<std::size_t, 2>>& edges, const std::vector<std::size_t>& order) {
  if (order.size() != n) throw std::invalid_argument("morphe::combinatorics::elimination_width: an order of all the vertices");
  std::vector<std::vector<char>> adjacent(n, std::vector<char>(n, 0));
  for (const auto& [u, v] : edges)
    if (u != v) adjacent[u][v] = adjacent[v][u] = 1;
  std::vector<char> gone(n, 0);
  std::size_t width = 0;
  for (auto v : order) {
    std::vector<std::size_t> N;
    for (std::size_t u = 0; u < n; u++)
      if (!gone[u] && u != v && adjacent[v][u]) N.push_back(u);
    width = std::max(width, N.size());
    for (auto a : N)
      for (auto b : N)
        if (a != b) adjacent[a][b] = 1;
    gone[v] = 1;
  }
  return width;
}

// The treewidth of a graph of at most 24 vertices, exactly.
inline std::size_t treewidth(std::size_t n, const std::vector<std::array<std::size_t, 2>>& edges) {
  if (n > 24) throw std::invalid_argument("morphe::combinatorics::treewidth: exact only to 24 vertices");
  if (n == 0) return 0;
  std::vector<std::uint32_t> adjacent(n, 0);
  for (const auto& [u, v] : edges) {
    if (u >= n || v >= n) throw std::out_of_range("morphe::combinatorics::treewidth: an edge leaves the vertices");
    if (u != v) adjacent[u] |= 1u << v, adjacent[v] |= 1u << u;
  }
  // |Q(S, v)|: the vertices outside S ∪ {v} reached from v by paths whose inner vertices lie in S.
  const auto q = [&](std::uint32_t S, std::size_t v) {
    std::uint32_t seen = 1u << v, frontier = 1u << v, reached = 0;
    while (frontier) {
      const std::size_t u = static_cast<std::size_t>(std::countr_zero(frontier));
      frontier &= frontier - 1;
      std::uint32_t next = adjacent[u] & ~seen;
      seen |= next;
      reached |= next & ~S;
      frontier |= next & S;
    }
    return static_cast<std::uint8_t>(std::popcount(reached));
  };
  const std::uint32_t full = (1u << n) - 1;
  std::vector<std::uint8_t> tw(static_cast<std::size_t>(full) + 1, 0);
  for (std::uint32_t S = 1; S <= full; S++) {
    std::uint8_t best = 255;
    for (std::uint32_t rest = S; rest; rest &= rest - 1) {
      const std::size_t v = static_cast<std::size_t>(std::countr_zero(rest));
      const std::uint32_t T = S & ~(1u << v);
      best = std::min(best, std::max(tw[T], q(T, v)));
    }
    tw[S] = best;
    if (S == full) break;
  }
  return tw[full];
}

}  // namespace morphe::combinatorics
