// A simplicial model of the standard presentation 2-complex with explicit cellular markings.
// See topology/operations.md for the mapping cylinders, sign conventions and complexity.
#pragma once

#include <morphe/algebra/presentation.hpp>
#include <morphe/topology/cohomology_operations.hpp>

#include <algorithm>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace morphe::topology::operations {

struct PresentationSpace {
  SimplicialComplex complex;
  std::vector<Cochain> loops; // oriented 1-chains
  std::vector<Cochain> discs; // oriented 2-chains, boundaries given by exponent sums
  std::vector<Cochain> duals; // degree-one integral cochains dual to the loops
};

namespace detail {
inline std::size_t letter(int x) {
  if (!x) throw std::invalid_argument("a presentation letter cannot be zero");
  return static_cast<std::size_t>(x > 0 ? x - 1 : -(x + 1));
}

struct Disc {
  std::size_t rim = 0, center = 0;
  Simplex image;
  std::vector<Simplex> triangles; // before sorting, preserving the orientation
};

} // namespace detail

inline PresentationSpace presentation_space(const algebra::Presentation& p) {
  using Index = std::size_t;
  constexpr Index limit = std::numeric_limits<Index>::max();
  if (p.generators > (limit - 1) / 2 || p.generators > static_cast<Index>(std::numeric_limits<int>::max()))
    throw std::length_error("too many presentation generators");
  Index vertices = 1 + 2 * p.generators;
  std::vector<Simplex> facets;
  for (Index j = 0; j < p.generators; ++j) {
    const Index a = 2 * j + 1, b = a + 1;
    facets.push_back({0, a});
    facets.push_back({a, b});
    facets.push_back({0, b});
  }
  std::vector<detail::Disc> discs;
  for (const auto& word : p.relators) {
    detail::Disc patch;
    if (word.empty()) {
      if (limit - vertices < 3) throw std::length_error("too many presentation vertices");
      // Attach a 2-sphere at the basepoint for the empty word.
      const Index a = vertices++, b = vertices++, c = vertices++;
      patch.triangles = {{a, b, c}, {0, c, b}, {0, a, c}, {0, b, a}};
    } else {
      if (vertices == limit || word.size() > (limit - vertices - 1) / 3)
        throw std::length_error("too many presentation vertices");
      for (const int x : word) {
        const auto j = detail::letter(x);
        if (j >= p.generators) throw std::invalid_argument("unknown presentation generator");
        const Index a = 2 * j + 1, b = a + 1;
        patch.image.insert(patch.image.end(), {0, x > 0 ? a : b, x > 0 ? b : a});
      }
      const Index n = patch.image.size();
      patch.rim = vertices;
      vertices += n;
      patch.center = vertices++;
      for (Index i = 0; i < n; ++i) {
        const Index j = (i + 1) % n, a = patch.image[i], b = patch.image[j], u = patch.rim + i, v = patch.rim + j;
        patch.triangles.push_back({a, b, u});
        patch.triangles.push_back({u, b, v});
        patch.triangles.push_back({u, v, patch.center});
      }
    }
    facets.insert(facets.end(), patch.triangles.begin(), patch.triangles.end());
    discs.push_back(std::move(patch));
  }
  PresentationSpace out;
  auto& k = out.complex;
  k = SimplicialComplex::from_facets(std::move(facets), vertices, "simplicial presentation space");
  const auto edge = [&](Cochain& x, Index a, Index b, const arithmetic::Integer& value) {
    if (a < b)
      x.at(k.find({a, b})) = value;
    else
      x.at(k.find({b, a})) = -value;
  };
  for (auto& patch : discs) {
    auto chain = zero_cochain(k, 2);
    for (auto& triangle : patch.triangles) {
      const int sign = detail::orientation(triangle);
      chain.at(k.find(triangle)) += sign;
    }
    out.discs.push_back(std::move(chain));
  }
  for (Index g = 0; g < p.generators; ++g) {
    const Index a = 2 * g + 1, b = a + 1;
    auto loop = zero_cochain(k, 1), dual = loop;
    edge(loop, 0, a, 1);
    edge(loop, a, b, 1);
    edge(loop, b, 0, 1);
    edge(dual, 0, a, 1);
    out.loops.push_back(std::move(loop));
    for (const auto& patch : discs) {
      arithmetic::Integer remaining = 0;
      const Index n = patch.image.size();
      for (Index i = 0; i < n; ++i) {
        const Index j = (i + 1) % n, u = patch.rim + i, v = patch.rim + j;
        const auto s = patch.image[i], t = patch.image[j];
        const int period = (s == 0 && t == a) - (s == a && t == 0);
        edge(dual, u, t, period);
        edge(dual, u, v, period);
        edge(dual, u, patch.center, remaining);
        remaining -= period;
      }
    }
    out.duals.push_back(std::move(dual));
  }
  return out;
}

} // namespace morphe::topology::operations
