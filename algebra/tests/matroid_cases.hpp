#pragma once
#include "../examples/matroid_models.hpp"
#include <morphe/check.hpp>
#include <random>

using namespace matroid_examples;
using morphe::Suite;
using Sizes = std::vector<Index>;

template <class Error = std::invalid_argument> void rejects(Suite& suite, std::string_view what, auto f) {
  try {
    f();
  } catch (const Error&) {
    suite.require(what, true);
    return;
  }
  suite.require(what, false);
}

inline Heights sum(Heights x, const Heights& y, Q scale = 1) {
  for (auto& [f, z] : y)
    x[f] += scale * z;
  return x;
}

inline std::vector<Matroid> models() {
  return {Matroid::uniform(1, 1),
          Matroid::uniform(3, 1),
          Matroid::uniform(4, 2),
          braid(4),
          Matroid::graphic(4, {{0, 1}, {1, 2}, {2, 0}, {0, 1}, {2, 3}}),
          fano(),
          Matroid::uniform(4, 4),
          Matroid::uniform(5, 4),
          vamos()};
}
