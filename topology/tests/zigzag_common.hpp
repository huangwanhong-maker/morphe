#pragma once

#include <morphe/check.hpp>
#include <morphe/topology/zigzag.hpp>
#include <stdexcept>

namespace {
namespace zz = morphe::topology::zigzag;
using morphe::Suite;
using D = zz::Direction;

template <class F> bool rejects(F f) {
  try {
    f();
  } catch (const std::invalid_argument&) {
    return true;
  }
  return false;
}
} // namespace
