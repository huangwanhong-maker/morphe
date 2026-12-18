#pragma once
#include <morphe/check.hpp>
#include "../examples/integral_cases.hpp"
#include <morphe/topology/integral_persistence.hpp>

namespace integral_tests {
using namespace integral_examples;
using morphe::Suite;
using morphe::algebra::modules::AbelianInvariants;

inline bool group(const AbelianGroup& a, Index rank, std::vector<Integer> factors = {}) {
  return a.invariants() == AbelianInvariants{rank, std::move(factors)};
}

inline Matrix column(std::initializer_list<Integer> v) {
  Matrix z(v.size(), 1);
  z.a = v;
  return z;
}

template <class Error = std::logic_error> bool rejects(auto operation) {
  try {
    operation();
  } catch (const Error&) {
    return true;
  }
  return false;
}
} // namespace integral_tests
