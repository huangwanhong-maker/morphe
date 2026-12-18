#pragma once
#include <morphe/check.hpp>
#include <morphe/topology/constructions.hpp>
#include <morphe/topology/persistent_one.hpp>

namespace circle_tests {
using morphe::Suite;
using namespace morphe::topology;
using namespace morphe::topology::circular;
template <class F> bool rejected(F f) {
  try {
    f();
  } catch (const std::logic_error&) {
    return true;
  }
  return false;
}
inline SimplicialComplex square() { return SimplicialComplex::from_facets({{0, 1}, {1, 2}, {2, 3}, {0, 3}}); }
inline Filtration constant(const SimplicialComplex& k) { return lower_star_filtration(k, std::vector<Index>(k.vertices)); }
} // namespace circle_tests
