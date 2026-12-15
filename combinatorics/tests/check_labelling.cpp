// Checks of the canonical labelling by individualisation and refinement (labelling.hpp).
//
// - Graphs whose automorphism groups are known: rings of 3 to 12 like vertices (2n), paths (2), K₅ (120), the cube (48), Petersen's
//   graph (120), a ring of two labels alternating (n), a star of six leaves (720).
// - A ring of 12 like vertices: canonical_form gives up (12! orderings), the search visits 24 leaves and is exact.
// - On 400 random labelled multigraphs of at most 7 vertices: the code is unchanged by a random renaming of the vertices; two
//   graphs have equal codes exactly when canonical_form's codes are equal; the orders of the automorphism groups agree; the order
//   returned writes the graph as the code says.
// - Past the limit of leaves the answer is marked inexact, and renamed copies still share it.

#include <morphe/check.hpp>
#include <morphe/combinatorics/labelling.hpp>

#include <random>
#include <string>
#include <vector>

namespace mc = morphe::combinatorics;

namespace {

mc::LabelledGraph ring(std::size_t n, const std::vector<std::string>& labels = {"a"}) {
  mc::LabelledGraph G;
  for (std::size_t v = 0; v < n; v++) G.vertex.push_back(labels[v % labels.size()]);
  for (std::size_t v = 0; v < n; v++) G.edges.push_back({v, (v + 1) % n, "e"});
  return G;
}

mc::LabelledGraph renamed(const mc::LabelledGraph& G, std::mt19937& rng) {
  const std::size_t n = G.vertex.size();
  std::vector<std::size_t> p(n);
  for (std::size_t v = 0; v < n; v++) p[v] = v;
  std::shuffle(p.begin(), p.end(), rng);
  mc::LabelledGraph H;
  H.vertex.resize(n);
  for (std::size_t v = 0; v < n; v++) H.vertex[p[v]] = G.vertex[v];
  for (const auto& [u, v, label] : G.edges) H.edges.push_back(rng() % 2 ? std::make_tuple(p[u], p[v], label) : std::make_tuple(p[v], p[u], label));
  std::shuffle(H.edges.begin(), H.edges.end(), rng);
  return H;
}

}  // namespace

int main() {
  morphe::Suite s;
  {
    bool ok = true;
    std::string detail;
    for (std::size_t n = 3; n <= 12; n++) {
      const auto c = mc::canonical_labelling(ring(n));
      ok = ok && c.exact && c.automorphisms == 2 * n;
      detail += std::to_string(c.automorphisms) + " ";
    }
    s.require("a ring of n like vertices has 2n automorphisms, n = 3..12", ok, detail);
  }
  {
    mc::LabelledGraph P;
    for (std::size_t v = 0; v < 9; v++) P.vertex.push_back("a");
    for (std::size_t v = 0; v + 1 < 9; v++) P.edges.push_back({v, v + 1, "e"});
    mc::LabelledGraph K;
    for (std::size_t v = 0; v < 5; v++) K.vertex.push_back("a");
    for (std::size_t u = 0; u < 5; u++)
      for (std::size_t v = u + 1; v < 5; v++) K.edges.push_back({u, v, "e"});
    mc::LabelledGraph Q;
    for (std::size_t v = 0; v < 8; v++) Q.vertex.push_back("a");
    for (std::size_t v = 0; v < 8; v++)
      for (std::size_t b = 0; b < 3; b++)
        if (!(v >> b & 1)) Q.edges.push_back({v, v | (std::size_t{1} << b), "e"});
    mc::LabelledGraph T;  // Petersen: outer ring, inner pentagram, spokes
    for (std::size_t v = 0; v < 10; v++) T.vertex.push_back("a");
    for (std::size_t v = 0; v < 5; v++) {
      T.edges.push_back({v, (v + 1) % 5, "e"});
      T.edges.push_back({5 + v, 5 + (v + 2) % 5, "e"});
      T.edges.push_back({v, 5 + v, "e"});
    }
    mc::LabelledGraph S;
    S.vertex.push_back("hub");
    for (std::size_t v = 1; v <= 6; v++) S.vertex.push_back("leaf"), S.edges.push_back({0, v, "e"});
    const auto p = mc::canonical_labelling(P), k = mc::canonical_labelling(K), q = mc::canonical_labelling(Q), t = mc::canonical_labelling(T),
               st = mc::canonical_labelling(S), alt = mc::canonical_labelling(ring(8, {"a", "b"}));
    s.require("a path has 2 automorphisms, K5 120, the cube 48, Petersen's graph 120, a star of six leaves 720, a ring of 8 in two labels 8",
              p.automorphisms == 2 && k.automorphisms == 120 && q.automorphisms == 48 && t.automorphisms == 120 && st.automorphisms == 720 &&
                  alt.automorphisms == 8,
              std::to_string(p.automorphisms) + " " + std::to_string(k.automorphisms) + " " + std::to_string(q.automorphisms) + " " +
                  std::to_string(t.automorphisms) + " " + std::to_string(st.automorphisms) + " " + std::to_string(alt.automorphisms));
  }
  {
    const auto old = mc::canonical_form(ring(12));
    const auto full = mc::canonical_labelling(ring(12));
    s.require("a ring of 12 like vertices: one refinement gives up, the search is exact with 24 automorphisms", !old.exact && full.exact && full.automorphisms == 24);
  }
  {
    std::mt19937 rng(20261203);
    std::size_t bad = 0, graphs = 0, pairs = 0;
    std::string why;
    std::vector<mc::LabelledGraph> all;
    std::vector<std::string> mine, theirs;
    for (int trial = 0; trial < 400; trial++) {
      mc::LabelledGraph G;
      const std::size_t n = 1 + rng() % 7;
      for (std::size_t v = 0; v < n; v++) G.vertex.push_back(rng() % 3 ? "a" : "b");
      const std::size_t m = rng() % (2 * n + 1);
      for (std::size_t e = 0; e < m; e++) G.edges.push_back({rng() % n, rng() % n, rng() % 4 ? "x" : "y"});
      const auto a = mc::canonical_labelling(G), b = mc::canonical_labelling(renamed(G, rng));
      const auto ref = mc::canonical_form(G, 5040);
      if (a.code != b.code) bad++, why = "a renamed copy has another code";
      if (!a.exact || !ref.exact) bad++, why = "not exact on a small graph";
      if (a.automorphisms != ref.automorphisms) bad++, why = "the automorphism groups differ in order";
      // The order writes the graph as the code says: relabel by it and take the form again.
      mc::LabelledGraph H;
      std::vector<std::size_t> position(n);
      for (std::size_t i = 0; i < n; i++) position[a.order[i]] = i;
      H.vertex.resize(n);
      for (std::size_t v = 0; v < n; v++) H.vertex[position[v]] = G.vertex[v];
      for (const auto& [u, v, label] : G.edges) H.edges.push_back({position[u], position[v], label});
      if (mc::canonical_labelling(H).code != a.code) bad++, why = "the order returned does not give the code";
      all.push_back(G), mine.push_back(a.code), theirs.push_back(ref.code);
      graphs++;
    }
    for (std::size_t i = 0; i < all.size(); i++)
      for (std::size_t j = i + 1; j < all.size(); j++) {
        pairs++;
        if ((mine[i] == mine[j]) != (theirs[i] == theirs[j])) bad++, why = "two graphs told apart by one form and not the other";
      }
    s.require("on 400 random labelled multigraphs: invariant under renaming, the same classes and automorphisms as canonical_form", bad == 0,
              std::to_string(graphs) + " graphs, " + std::to_string(pairs) + " pairs" + (bad ? "; " + why : ""));
  }
  {
    std::mt19937 rng(7);
    mc::LabelledGraph K;
    for (std::size_t v = 0; v < 9; v++) K.vertex.push_back("a");
    for (std::size_t u = 0; u < 9; u++)
      for (std::size_t v = u + 1; v < 9; v++) K.edges.push_back({u, v, "e"});
    const auto a = mc::canonical_labelling(K, 100), b = mc::canonical_labelling(renamed(K, rng), 100);
    s.require("past the limit of leaves the answer is inexact, and renamed copies share it", !a.exact && !b.exact && a.code == b.code && a.order.size() == 9);
  }
  return s.done();
}
