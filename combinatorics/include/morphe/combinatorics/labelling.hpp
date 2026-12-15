// Canonical labelling of a labelled multigraph by individualisation and refinement, searched in full.
//
// canonical_form (canonical.hpp) refines the colouring once and tries every ordering within the cells that remain, which is
// exponential in the size of a cell: a ring of ten like vertices leaves one cell of ten, 10! orderings. Here a cell that refinement
// cannot split is split by hand: one of its vertices is individualised (given a colour of its own), the colouring is refined again,
// and so on until every vertex has its own colour (McKay and Piperno 2014, J. Symbolic Comput. 60, 94, §2: the search tree, here
// without pruning by automorphisms). Each leaf of the tree is an ordering of the vertices; the encoding of the graph in that
// ordering is taken least over the leaves, and the leaves that attain it are counted.
//
// - The tree is invariant: the colours are numbered by an order that does not depend on the names of the vertices (labels in their
//   order, then signatures in theirs), and the cell split is the first of the smallest cells with more than one vertex. Isomorphic
//   graphs therefore have the same set of leaf encodings, and so the same least one: the code is equal for two graphs exactly when
//   they are isomorphic.
// - The leaves that attain the least encoding are the images of one of them under the automorphisms, each once: their number is
//   |Aut G|.
// - A ring of n like vertices has 2n leaves, not n!; a graph refinement splits wholly has one.
//
// Exact; exponential only where individualising a vertex leaves large cells again and again (strongly regular graphs and their
// kin). Past `limit` leaves the search stops and an invariant of the stable colouring is returned, marked inexact: isomorphic
// graphs share it, and graphs that are not isomorphic may.
//
// The code is not canonical_form's: the two take their least over different sets of orderings. Compare codes of one function only.

#pragma once

#include <morphe/combinatorics/canonical.hpp>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace morphe::combinatorics {

namespace labelling_detail {

struct Work {
  std::size_t n = 0;
  std::vector<std::vector<std::pair<std::uint32_t, std::uint32_t>>> incident;  // per vertex: (edge label's rank, neighbour)
  const LabelledGraph* G = nullptr;
};

// Refines the colouring until it is stable; the colours stay 0..k−1, numbered by (old colour, sorted (edge label, neighbour's
// colour)), which no renaming of the vertices changes. Returns the number of colours.
inline std::size_t refine(const Work& W, std::vector<std::uint32_t>& colour) {
  const std::size_t n = W.n;
  std::size_t classes = 0;
  {
    std::vector<char> seen(n + 1, 0);
    for (auto c : colour)
      if (!seen[c]) seen[c] = 1, classes++;
  }
  std::vector<std::vector<std::uint64_t>> signature(n);
  std::vector<std::size_t> order(n);
  for (;;) {
    if (classes == n) return n;
    for (std::size_t v = 0; v < n; v++) {
      auto& s = signature[v];
      s.clear();
      s.push_back(colour[v]);
      for (const auto& [label, w] : W.incident[v]) s.push_back((static_cast<std::uint64_t>(label) << 32) | colour[w]);
      std::sort(s.begin() + 1, s.end());
    }
    for (std::size_t v = 0; v < n; v++) order[v] = v;
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return signature[a] < signature[b]; });
    std::size_t k = 0;
    std::vector<std::uint32_t> next(n);
    for (std::size_t i = 0; i < n; i++) {
      if (i > 0 && signature[order[i]] != signature[order[i - 1]]) k++;
      next[order[i]] = static_cast<std::uint32_t>(k);
    }
    k++;
    colour = std::move(next);
    if (k == classes) return k;
    classes = k;
  }
}

// The graph written in an ordering of its vertices: the labels in order, then, vertex by vertex, its edges to itself and to later
// vertices with their labels.
inline std::string encode(const Work& W, const std::vector<std::size_t>& order) {
  const LabelledGraph& G = *W.G;
  const std::size_t n = W.n;
  std::vector<std::size_t> position(n);
  for (std::size_t i = 0; i < n; i++) position[order[i]] = i;
  std::vector<std::vector<std::pair<std::size_t, const std::string*>>> later(n);  // per position: (later position, label)
  for (const auto& [u, v, label] : G.edges) {
    const std::size_t a = std::min(position[u], position[v]), b = std::max(position[u], position[v]);
    later[a].push_back({b, &label});
  }
  std::string s;
  for (std::size_t i = 0; i < n; i++) s += G.vertex[order[i]] + "\x1f";
  s += "\x1d";
  for (std::size_t i = 0; i < n; i++) {
    auto& row = later[i];
    std::sort(row.begin(), row.end(), [](const auto& x, const auto& y) { return x.first != y.first ? x.first < y.first : *x.second < *y.second; });
    for (const auto& [j, label] : row) s += std::to_string(i) + "," + std::to_string(j) + ":" + *label + "\x1e";
  }
  return s;
}

}  // namespace labelling_detail

// The canonical form of G by the full search. `limit` bounds the leaves visited.
inline CanonicalForm canonical_labelling(const LabelledGraph& G, std::size_t limit = 200000) {
  using namespace labelling_detail;
  Work W;
  W.n = G.vertex.size();
  W.G = &G;
  const std::size_t n = W.n;
  W.incident.assign(n, {});
  {
    std::map<std::string, std::uint32_t> ids;
    for (const auto& e : G.edges) ids[std::get<2>(e)];
    std::uint32_t k = 0;
    for (auto& [label, id] : ids) id = k++;
    for (const auto& [u, v, label] : G.edges) {
      W.incident[u].push_back({ids.at(label), static_cast<std::uint32_t>(v)});
      if (u != v) W.incident[v].push_back({ids.at(label), static_cast<std::uint32_t>(u)});
    }
  }
  std::vector<std::uint32_t> colour(n);
  {
    std::map<std::string, std::uint32_t> ids;
    for (std::size_t v = 0; v < n; v++) ids[G.vertex[v]];
    std::uint32_t k = 0;
    for (auto& [label, id] : ids) id = k++;
    for (std::size_t v = 0; v < n; v++) colour[v] = ids.at(G.vertex[v]);
  }
  refine(W, colour);
  const std::vector<std::uint32_t> stable = colour;

  CanonicalForm out;
  std::size_t leaves = 0;
  bool stopped = false;
  const auto walk = [&](auto&& self, const std::vector<std::uint32_t>& c, std::size_t classes) -> void {
    if (stopped) return;
    if (classes == n) {
      if (++leaves > limit) {
        stopped = true;
        return;
      }
      std::vector<std::size_t> order(n);
      for (std::size_t v = 0; v < n; v++) order[c[v]] = v;
      std::string s = encode(W, order);
      if (out.order.empty() || s < out.code) {
        out.code = std::move(s);
        out.order = std::move(order);
        out.automorphisms = 1;
      } else if (s == out.code) {
        out.automorphisms++;
      }
      return;
    }
    // The first of the smallest cells with more than one vertex.
    std::vector<std::size_t> size(classes, 0);
    for (std::size_t v = 0; v < n; v++) size[c[v]]++;
    std::size_t target = classes;
    for (std::size_t k = 0; k < classes; k++)
      if (size[k] > 1 && (target == classes || size[k] < size[target])) target = k;
    for (std::size_t v = 0; v < n && !stopped; v++) {
      if (c[v] != target) continue;
      std::vector<std::uint32_t> d(n);
      for (std::size_t u = 0; u < n; u++) d[u] = c[u] > target ? c[u] + 1 : (c[u] == target && u != v ? c[u] + 1 : c[u]);
      const std::size_t k = refine(W, d);
      self(self, d, k);
    }
  };
  if (n == 0) return out;
  {
    std::size_t classes = 0;
    std::vector<char> seen(n, 0);
    for (auto c : colour)
      if (!seen[c]) seen[c] = 1, classes++;
    walk(walk, colour, classes);
  }
  if (stopped) {
    // An invariant of the stable colouring: the labelled vertices with their colours, and the edges by their ends' colours.
    out = CanonicalForm{};
    out.exact = false;
    std::vector<std::string> parts;
    for (std::size_t v = 0; v < n; v++) parts.push_back(std::to_string(stable[v]) + ":" + G.vertex[v]);
    for (const auto& [u, v, label] : G.edges) {
      const auto a = std::min(stable[u], stable[v]), b = std::max(stable[u], stable[v]);
      parts.push_back(std::to_string(a) + "-" + std::to_string(b) + ":" + label);
    }
    std::sort(parts.begin(), parts.end());
    out.code = "~";
    for (const auto& p : parts) out.code += p + "\x1e";
    out.order.resize(n);
    for (std::size_t v = 0; v < n; v++) out.order[v] = v;
    std::sort(out.order.begin(), out.order.end(), [&](std::size_t a, std::size_t b) { return stable[a] != stable[b] ? stable[a] < stable[b] : a < b; });
  }
  return out;
}

}  // namespace morphe::combinatorics
