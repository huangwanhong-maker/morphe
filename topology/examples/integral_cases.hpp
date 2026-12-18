#pragma once
#include <morphe/topology/filtered_chains.hpp>
#include <morphe/topology/simplicial.hpp>

namespace integral_examples {
using namespace morphe::topology;
using namespace morphe::topology::integral;

// Glue the two ends of a strip of rectangles. The optional half-twist
// changes the inclusion of the boundary into the surface.
inline std::pair<CWComplex, Filtration> strip(bool twist, Index n = 4) {
  if (n < 3 || n > 32) throw std::invalid_argument("example uses 3 through 32 rectangles");
  std::vector<Simplex> facets;
  for (Index i = 0; i < n; ++i) {
    auto a = i, b = n + i, c = i + 1 < n ? i + 1 : (twist ? n : 0), d = i + 1 < n ? n + i + 1 : (twist ? 0 : n);
    facets.push_back({a, b, d});
    facets.push_back({a, d, c});
  }
  auto x = SimplicialComplex::from_facets(facets).cw();
  // Include the perimeter first, then all remaining edges, then faces.
  Filtration f{Stages(x.vertices, 10), Stages(x.edges.size(), 20), Stages(x.faces.size(), 30), {}};
  std::vector<Index> uses(x.edges.size());
  for (const auto& face : x.faces)
    for (auto s : face.boundary)
      ++uses[s.edge];
  for (Index i = 0; i < uses.size(); ++i)
    if (uses[i] == 1) f.edge[i] = 10;
  return {std::move(x), std::move(f)};
}

inline FilteredChains band(bool twist) {
  auto [x, f] = strip(twist);
  return FilteredChains(x, f);
}

// H_1 is Z/2 at the first prefix and Z/4 at the second.
inline FilteredChains extension() {
  CWComplex x;
  x.vertices = 1;
  x.edges = {{0, 0}, {0, 0}};
  x.faces = {{0, {{0, 1}, {0, 1}}}, {0, {{0, 1}, {1, -1}, {1, -1}}}};
  return FilteredChains(x, Filtration{{10}, {10, 20}, {10, 20}, {}});
}

// A face in prefix three has boundary b+3a. Subtracting the face
// with boundary b from prefix two gives a representative for d^2.
inline FilteredChains correction(Stages events = {}) {
  CWComplex x;
  x.vertices = 1;
  x.edges = {{0, 0}, {0, 0}};
  x.faces = {{0, {{1, 1}}}, {0, {{1, 1}, {0, 1}, {0, 1}, {0, 1}}}};
  return FilteredChains(x, Filtration{{10}, {10, 20}, {20, 30}, {}}, std::move(events));
}
} // namespace integral_examples
