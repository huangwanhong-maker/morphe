#pragma once

#include <morphe/topology/grid_decomposition.hpp>
#include <morphe/topology/grid_obstructions.hpp>

namespace grid_examples {
namespace t = morphe::topology;
namespace z = t::zigzag;
namespace g = t::grid;
using z::Grade;
using z::Map;
using z::Column;
using z::GridModule;

inline const g::Fan rim{{2,2}, {Grade{0,2}, Grade{1,1}, Grade{2,0}}};
inline const g::Support outer{2,5,6,7,8};
inline const g::Support middle{4,5,7,8};

// Abstract monitored routes. Spokes from station 0 are always available.
// Rim links have competing thresholds for two resources. At the highest
// grade a known filled patch caps either the rim or a quadrilateral.
inline z::GridHomology stations(bool quadrilateral) {
  std::vector<t::Simplex> facets{{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}};
  if (quadrilateral)
    facets.insert(facets.end(),{{0,1,4},{1,2,4},{2,3,4},{0,3,4}});
  else facets.push_back({1,2,3});
  auto k = t::SimplicialComplex::from_facets(facets);
  t::Filtration x{Column(k.vertices),Column(k.count(1)),Column(k.count(2),2),{}}, y = x;
  if (quadrilateral) x.vertex[4] = y.vertex[4] = 2;
  for (std::size_t j = 0; j < k.count(1); ++j) {
    const auto& edge = k.simplices[1][j];
    if (edge[1] == 4) x.edge[j] = y.edge[j] = 2;
    else if (edge[0] == 1 && edge[1] == 2) y.edge[j] = 2;
    else if (edge[0] == 1 && edge[1] == 3) x.edge[j] = y.edge[j] = 1;
    else if (edge[0] == 2 && edge[1] == 3) x.edge[j] = 2;
  }
  const Column levels{0,1,2};
  return z::bifiltration(k,x,y,levels,levels,1);
}

// Four incomparable births carry subspaces graph(I), V+0, 0+V, graph(T)
// in V+V for V=F2^2. Each grade contains their sum. The endomorphism
// algebra is the centralizer of T, a useful test of nonscalar endomorphisms.
inline GridModule four_planes(const Map& transform) {
  z::detail::check(transform,2,2);
  std::vector<Map> planes{{4,{{0,2},{1,3}}},{4,{{0},{1}}},{4,{{2},{3}}},{4,{}}};
  for (std::size_t i = 0; i < 2; ++i) {
    Column v{i};
    for (auto j : transform.columns[i]) v.push_back(j+2);
    planes[3].columns.push_back(std::move(v));
  }
  GridModule a{4,4,{},{},{}};
  std::vector<z::Columns> basis;
  for (std::size_t y = 0; y < 4; ++y)
    for (std::size_t x = 0; x < 4; ++x) {
      z::detail::Echelon space(4);
      z::Columns here;
      for (std::size_t k = 0; k < 4; ++k)
        if (k <= x && 3-k <= y)
          for (const auto& v : planes[k].columns) {
            Column label{here.size()};
            if (space.insert(v,label)) here.push_back(v);
          }
      auto arrow = [&](std::size_t previous) {
        Map f{here.size(),{}};
        for (const auto& v : basis[previous]) f.columns.push_back(space.coordinates(v));
        return f;
      };
      if (x) a.horizontal.push_back(arrow(basis.size()-1));
      if (y) a.vertical.push_back(arrow(basis.size()-4));
      a.dimensions.push_back(here.size());
      basis.push_back(std::move(here));
    }
  z::validate(a);
  return a;
}

// All 2x2 grids with dimension vector (1,2,2,1). Two maps out of a line
// followed by two functionals. Return only commuting squares.
inline std::vector<std::pair<unsigned,GridModule>> diamonds() {
  auto bits = [](unsigned code) {
    Column col;
    if (code & 1) col.push_back(0);
    if (code & 2) col.push_back(1);
    return col;
  };
  auto functional = [](unsigned code) {
    return Map{1,{code & 1 ? Column{0} : Column{},code & 2 ? Column{0} : Column{}}};
  };
  std::vector<std::pair<unsigned,GridModule>> result;
  for (unsigned code = 0; code < 256; ++code) {
    auto a = bits(code), b = bits(code >> 2);
    auto c = functional(code >> 4), d = functional(code >> 6);
    if (z::map_vector(c,a) != z::map_vector(d,b)) continue;
    GridModule m{2,2,{1,2,2,1},{{2,{a}},d},{{2,{b}},c}};
    result.emplace_back(code,std::move(m));
  }
  return result;
}
} // namespace grid_examples
