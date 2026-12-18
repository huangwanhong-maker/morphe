// Weighted flag (clique) filtration with integer edge grades.
#pragma once
#include <morphe/topology/persistence.hpp>
#include <morphe/topology/simplicial.hpp>
#include <algorithm>
#include <cstddef>
#include <map>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace morphe::topology {
struct FlagEdge { std::size_t a, b, stage; };
struct FlagFiltration { SimplicialComplex complex; Filtration filtration; };

// Vertices are present at zero. Missing edges never appear. Recursively
// intersect the forward neighbours, producing each simplex exactly once in
// lexicographic order and carrying the largest edge stage in its clique.
inline FlagFiltration flag_filtration(std::size_t vertices, std::span<const FlagEdge> edges,
                                      std::size_t maximum_dimension) {
  std::vector<std::map<std::size_t,std::size_t>> next(vertices);
  for (auto [a,b,t] : edges) {
    if (a > b) std::swap(a,b);
    if (a == b || b >= vertices || !next[a].emplace(b,t).second)
      throw std::invalid_argument("expected distinct undirected edges between existing vertices");
  }
  FlagFiltration result;
  auto& [k,f] = result;
  k.vertices = vertices;
  k.simplices.resize(1);
  Simplex simplex;
  const auto extend = [&](auto& self, const Simplex& candidates, std::size_t t) -> void {
    const auto d = simplex.size();
    for (std::size_t l = 0; l < candidates.size(); ++l) {
      const auto v = candidates[l];
      auto grade = t;
      for (auto a : simplex) grade = std::max(grade,next[a].at(v));
      simplex.push_back(v);
      if (k.simplices.size() <= d) {
        k.simplices.emplace_back();
        if (d >= 3) f.higher.emplace_back();
      }
      k.simplices[d].push_back(simplex);
      (d == 0 ? f.vertex : d == 1 ? f.edge : d == 2 ? f.face : f.higher[d-3]).push_back(grade);
      if (d < maximum_dimension && !next[v].empty()) {
        Simplex common;
        for (std::size_t r = l+1; r < candidates.size(); ++r)
          if (next[v].contains(candidates[r])) common.push_back(candidates[r]);
        self(self,common,grade);
      }
      simplex.pop_back();
    }
  };
  Simplex all;
  for (std::size_t v = 0; v < vertices; ++v) all.push_back(v);
  extend(extend,all,0);
  return result;
}
}  // namespace morphe::topology
