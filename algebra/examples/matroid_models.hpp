// Small graphic and abstract examples from matroid_geometry.md.
#pragma once
#include <morphe/algebra/matroid_duality.hpp>
#include <morphe/algebra/matroid_hodge.hpp>

namespace matroid_examples {
using namespace morphe::algebra::tropical;

inline Matroid fano() {
  // Columns 001 through 111. A triple is a line iff its XOR is zero.
  Flag bases;
  for (Mask s = 1; s < 128; ++s)
    if (std::popcount(s) == 3) {
      Index sum = 0;
      for (auto t = s; t; t &= t - 1)
        sum ^= std::countr_zero(t) + 1;
      if (sum) bases.push_back(s);
    }
  return Matroid::from_bases(7, bases);
}

inline Matroid vamos() {
  // Four consecutive pairs A,B,C,D. Exclude their two-pair unions
  // except B union D, in the Sage catalog ordering.
  Flag bases;
  for (Mask s = 1; s < 256; ++s)
    if (std::popcount(s) == 4 && s != 15 && s != 51 && s != 60 && s != 195 && s != 240) bases.push_back(s);
  return Matroid::from_bases(8, bases);
}

inline Edges complete(Index n) {
  Edges edges;
  for (Index i = 0; i < n; ++i)
    for (Index j = i + 1; j < n; ++j)
      edges.emplace_back(i, j);
  return edges;
}

inline Matroid braid(Index n) {
  const auto edges = complete(n);
  Matrix normals(edges.size(), n);
  for (Index i = 0; i < edges.size(); ++i) {
    normals(i, edges[i].first) = 1;
    normals(i, edges[i].second) = -1;
  }
  return Matroid(morphe::algebra::arrangements::Arrangement(normals));
}

inline Heights test_divisor(const Matroid& m) {
  Heights h;
  for (auto f : m.flats())
    if (f && f != m.all()) h[f] = Q(static_cast<int>((7 * f + 5) % 19) - 9, 3);
  return h;
}
} // namespace matroid_examples
