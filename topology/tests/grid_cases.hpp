#pragma once
#include "../examples/grid_models.hpp"
#include <morphe/check.hpp>
#include <numeric>
#include <random>
#include <string_view>

namespace grid_tests {
using namespace grid_examples;
using morphe::Suite;

template<class Error = std::invalid_argument>
void rejects(Suite& s, std::string_view label, auto f) {
  try {
    f();
  } catch (const Error&) {
    s.require(label,true);
    return;
  }
  s.require(label,false);
}

inline GridModule scramble(GridModule m, std::mt19937& rng) {
  // Independent binary shears at every grade. A shear is its own inverse.
  for (std::size_t i = 0; i < m.dimensions.size(); ++i) {
    auto d = m.dimensions[i];
    if (d < 2) continue;
    for (std::size_t round = 0; round < 3*d; ++round) {
      auto a = rng()%d, b = rng()%d;
      if (a == b) continue;
      auto input = [&](Map& f) { z::detail::add(f.columns[a],f.columns[b]); };
      auto output = [&](Map& f) {
        for (auto& v : f.columns)
          if (std::binary_search(v.begin(),v.end(),a)) z::detail::add(v,{b});
      };
      auto x = i%m.width, y = i/m.width;
      if (x+1 < m.width) input(m.horizontal[y*(m.width-1)+x]);
      if (y+1 < m.height) input(m.vertical[i]);
      if (x) output(m.horizontal[y*(m.width-1)+x-1]);
      if (y) output(m.vertical[i-m.width]);
    }
  }
  z::validate(m);
  return m;
}

inline GridModule dual(const GridModule& a) {
  auto transpose = [](const Map& m) {
    Map n{m.columns.size(),z::Columns(m.rows)};
    for (std::size_t j = 0; j < m.columns.size(); ++j)
      for (auto i : m.columns[j]) n.columns[i].push_back(j);
    return n;
  };
  GridModule result{a.width,a.height,Column(a.dimensions.rbegin(),a.dimensions.rend()),{},{}};
  for (auto it = a.horizontal.rbegin(); it != a.horizontal.rend(); ++it) result.horizontal.push_back(transpose(*it));
  for (auto it = a.vertical.rbegin(); it != a.vertical.rend(); ++it) result.vertical.push_back(transpose(*it));
  z::validate(result);
  return result;
}

inline g::Support support(std::size_t a, std::size_t b) {
  Column result(b-a+1);
  std::iota(result.begin(), result.end(), a);
  return result;
}

// A noninterval module plus one copy of the support whose signed
// coefficient is -1 has precisely the generalized ranks of three bars.
inline std::pair<GridModule,GridModule> same_ranks() {
  auto a = g::direct_sum(stations(false).module, g::interval(3,3,{5,7,8}));
  auto b = g::direct_sum(g::interval(3,3,{2,5,7,8}),g::interval(3,3,middle));
  return {std::move(a), g::direct_sum(std::move(b),g::interval(3,3,{5,6,7,8}))};
}
} // namespace grid_tests
