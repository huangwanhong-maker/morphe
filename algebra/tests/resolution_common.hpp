#pragma once

#include <morphe/algebra/polynomial_modules.hpp>
#include <morphe/check.hpp>
#include <algorithm>
#include <stdexcept>

namespace {
using namespace morphe::algebra::ideals;
using morphe::Suite;
template <class E = std::invalid_argument, class F> bool rejects(F f) {
  try {
    f();
  } catch (const E&) {
    return true;
  }
  return false;
}

inline bool zero_vector(const Polys& x) {
  return std::all_of(x.begin(), x.end(), [](const auto& p) { return p.is_zero(); });
}

inline bool zero_map(const ModuleMap& f) { return std::all_of(f.columns.begin(), f.columns.end(), zero_vector); }
} // namespace
