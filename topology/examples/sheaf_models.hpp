// Exact small models used by the executable and its regression checks.
#pragma once
#include <morphe/topology/sheaf_intervals.hpp>

namespace sheaf_examples {
namespace s = morphe::topology::sheaf_persistence;
using morphe::topology::CellularSheaf;
using s::Index;
using s::Matrix;
using s::Q;
using s::Tower;

inline Matrix row(std::initializer_list<Q> a) {
  Matrix out(1, a.size());
  out.a.assign(a);
  return out;
}
inline Matrix diagonal(std::initializer_list<Q> a) {
  Matrix out(a.size(), a.size());
  Index i = 0;
  for (auto x : a) {
    out(i, i) = x;
    ++i;
  }
  return out;
}

// First a and b, then an unobserved two-channel site (x,y) and a free
// scalar c. Additional readings create and eventually fill a bigon.
inline Tower sensors() {
  auto one = row({1});
  CellularSheaf f{{1, 1, 2, 1},
                  {{0, 2, 1, one, row({1, 0})},
                   {2, 1, 1, row({1, 0}), one},
                   {2, 1, 1, row({0, 1}), one},
                   {2, 0, 1, row({1, 1}), one},
                   {0, 2, 1, one, row({1, 0})}},
                  {{1, {{0, one}, {4, row({-1})}}}}};
  return s::filtration(f, {{0, 0, 1, 1}, {1, 1, 2, 2, 3}, {4}}, 5,
                       {diagonal({2, 1, 2, 3, 1}), diagonal({2, 3, 1, 4, 2}), diagonal({5})});
}

// A square is filled by two triangles. The late diagonal must be
// eliminated in degree one. The two faces have unequal energy weights.
inline Tower square() {
  auto one = row({1}), minus = row({-1});
  CellularSheaf f{
      {1, 1, 1, 1},
      {{0, 1, 1, one, one}, {1, 2, 1, one, one}, {2, 3, 1, one, one}, {3, 0, 1, one, one}, {0, 2, 1, one, one}},
      {{1, {{0, one}, {1, one}, {4, minus}}}, {1, {{4, one}, {2, one}, {3, one}}}}};
  return s::filtration(f, {{1, 1, 1, 1}, {2, 2, 2, 2, 3}, {3, 3}}, 4,
                       {Matrix::identity(4), Matrix::identity(5), diagonal({2, 3})});
}

// A non-surjective, non-injective map in degree one. The third image
// coordinate is exact in the target but has no closed literal lift.
inline Tower compression() {
  Matrix a0(4, 2), b0(4, 2);
  a0(0, 0) = a0(3, 1) = b0(0, 0) = b0(2, 1) = 1;
  auto b = diagonal({3, 2, 3, 2});
  for (Index j = 0; j < 3; ++j)
    b(j + 1, j) = b(j, j + 1) = 1;
  s::Complex source{{diagonal({1, 2}), diagonal({1, 2, 3, 4}), diagonal({5})}, {a0, row({0, 0, 1, 0})}};
  s::Complex target{{diagonal({1, 3}), b, diagonal({1})}, {b0, row({0, 0, 0, 1})}};
  s::Map f{diagonal({1, 0}), diagonal({1, 1, 1, 0}), diagonal({0})};
  return {{target, source}, {f}};
}

// Express degree one in different, nonorthogonal channel bases at each
// end. Source coordinates map back by a and target coordinates forward
// by b. All inner products must be transported too.
inline Matrix source_basis() {
  auto a = Matrix::identity(4);
  a(0, 2) = 1;
  a(1, 0) = -1;
  a(2, 3) = 2;
  return a;
}
inline Matrix target_change() {
  auto b = diagonal({2, 1, 1, 1});
  b(1, 0) = b(2, 1) = b(3, 0) = 1;
  b(3, 1) = b(3, 2) = 2;
  return b;
}
inline Tower mixed() {
  auto t = compression();
  auto a = source_basis(), b = target_change();
  auto& source = t.stages[1];
  auto& target = t.stages[0];
  source.differential[0] = a.inverse() * source.differential[0];
  source.differential[1] = source.differential[1] * a;
  source.metric[1] = a.transpose() * source.metric[1] * a;
  target.differential[0] = b * target.differential[0];
  target.differential[1] = target.differential[1] * b.inverse();
  target.metric[1] = b.inverse().transpose() * target.metric[1] * b.inverse();
  auto& f = t.restrictions[0][1];
  f = b * f * a;
  return t;
}
} // namespace sheaf_examples
