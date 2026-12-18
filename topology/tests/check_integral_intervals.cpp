#include <morphe/topology/integral_intervals.hpp>
#include <morphe/topology/constructions.hpp>
#include "filtered_helpers.hpp"

#include <random>

using namespace integral_tests;
using Life = std::pair<Index, Index>;
using Lives = std::vector<Life>;

static Lives lives(const Barcode& bars) {
  Lives result;
  for (const auto& b : bars)
    result.emplace_back(b.birth, b.death.value_or(0));
  std::sort(result.begin(), result.end());
  return result;
}

static bool disguised(std::mt19937& random) {
  // Start with independently born loops, some killed by their own
  // faces, and apply filtration-preserving unimodular basis changes.
  Index n = 3 + random() % 7;
  Stages birth(n), death;
  Lives expected;
  std::vector<Index> killed;
  for (Index j = 0; j < n; ++j) {
    birth[j] = 1 + random() % 3;
    auto d = random() % 4 == 0 ? 0 : birth[j] + 1 + random() % (4 - birth[j]);
    if (d) {
      death.push_back(d);
      killed.push_back(j);
    }
    expected.push_back({birth[j], d});
  }
  std::sort(expected.begin(), expected.end());
  auto shear = [&](Matrix& a, const Stages& labels) {
    if (a.cols < 2) return;
    for (Index i = 0; i < 60; ++i) {
      auto u = random() % a.cols, v = random() % a.cols;
      if (u == v || labels[u] > labels[v]) continue;
      auto q = int(random() % 7) - 3;
      for (Index row = 0; row < a.rows; ++row)
        a(row, v) += q * a(row, u);
    }
  };
  auto change = Matrix::identity(n);
  shear(change, birth);
  Matrix d(n, killed.size());
  for (Index i = 0; i < n; ++i)
    for (Index j = 0; j < d.cols; ++j)
      d(i, j) = change(i, killed[j]);
  shear(d, death);
  ChainComplex c;
  c.n = {1, n, d.cols};
  c.boundary = {{}, {1, n}, {n, d.cols}};
  for (Index j = 0; j < d.cols; ++j)
    for (Index i = 0; i < n; ++i)
      if (!d(i, j).is_zero()) c.boundary[2].columns[j].push_back({i, d(i, j)});
  Persistence h(FilteredChains(c, {{1}, birth, death}, {1, 2, 3, 4}), 1);
  auto answer = decompose(h);
  if (!verify(h, answer) || !std::holds_alternative<Barcode>(answer) || lives(std::get<Barcode>(answer)) != expected)
    return false;
  for (Index i = 1; i <= 4; ++i)
    for (Index j = i; j <= 4; ++j) {
      Index rank = 0;
      for (auto [s, t] : expected)
        if (s <= i && (!t || j < t)) ++rank;
      if (!group(h.arrow(i, j).map.image(), rank)) return false;
    }
  return true;
}

int main() {
  Suite s;
  Persistence twisted(band(true), 1);
  s.require("three free groups on the Möbius band",
            group(twisted.level(1).group, 1) && group(twisted.level(2).group, 9) && group(twisted.level(3).group, 1));
  s.require("both adjacent cokernels free", !obstruction(twisted, 1, 2) && !obstruction(twisted, 2, 3));
  auto obstruction_case = decompose(twisted);
  auto bad = std::get<Obstruction>(obstruction_case);
  s.require("nonprimitive composite detected", bad.from == 1 && bad.to == 3 && bad.order == 2 && verify(twisted, bad));
  s.require("image is infinite cyclic", group(twisted.arrow(1, 3).map.image(), 1));
  s.require("cokernel is order two", group(twisted.arrow(1, 3).map.cokernel(), 0, {2}));
  s.require("essential torsion quotient born on internal edges", group(twisted.piece(2, {}).group, 0, {2}));
  s.require("rank of classes dying at faces", group(twisted.piece(2, 3).group, 8));
  auto corrupt = bad;
  corrupt.order = 3;
  s.require("false modulus refused", !verify(twisted, corrupt));
  corrupt = bad;
  corrupt.filling.a[0] += 1;
  s.require("false filling refused", !verify(twisted, corrupt));
  corrupt = bad;
  corrupt.ancestor.a[0] += 1;
  s.require("false inherited cycle refused", !verify(twisted, corrupt));
  corrupt = bad;
  corrupt.character = Matrix(1, bad.character.cols);
  s.require("zero character refused", !verify(twisted, corrupt));
  corrupt = bad;
  corrupt.cycle.a.pop_back();
  s.require("truncated cycle refused", !verify(twisted, corrupt));
  corrupt = bad;
  corrupt.to = 1;
  s.require("invalid stages refused", !verify(twisted, corrupt));

  Persistence cylinder(band(false), 1);
  auto split = decompose(cylinder);
  auto bars = std::get<Barcode>(split);
  Lives expected{{1, 0}, {1, 3}};
  expected.insert(expected.end(), 7, {2, 3});
  s.require("untwisted surface decomposes", verify(cylinder, split) && lives(bars) == expected);
  auto incomplete = bars;
  incomplete.pop_back();
  s.require("missing bar refused", !verify(cylinder, incomplete));
  auto repeat = bars;
  repeat.push_back(bars.front());
  s.require("duplicate bar refused", !verify(cylinder, repeat));
  auto multiple = bars;
  for (auto& b : multiple)
    if (!b.death)
      for (auto& a : b.cycle.a)
        a *= 2;
  s.require("rational basis of nonunit index refused", !verify(cylinder, multiple));
  auto missing = bars;
  for (auto& b : missing)
    if (b.death) b.filling.reset();
  s.require("absent death witness refused", !verify(cylinder, missing));
  missing = bars;
  for (auto& b : missing)
    if (b.death) b.filling->a[0] += 1;
  s.require("corrupted death witness refused", !verify(cylinder, missing));
  auto zero = bars;
  zero.front().birth = 0;
  s.require("birth at empty prefix refused", !verify(cylinder, zero));

  auto [surface, grades] = strip(false);
  auto mod2 = persistent_homology(surface, grades);
  for (Index k = 0; k <= 2; ++k) {
    auto module = Persistence(FilteredChains(surface, grades), k);
    auto answer = decompose(module);
    Lives ordinary;
    for (const auto& interval : mod2.intervals)
      if (interval.dimension == k)
        ordinary.emplace_back(module.filtered().prefix(interval.birth),
                              interval.death ? module.filtered().prefix(*interval.death) : 0);
    std::sort(ordinary.begin(), ordinary.end());
    s.require("cylinder agrees with F2 barcode in degree " + std::to_string(k),
              verify(module, answer) && lives(std::get<Barcode>(answer)) == ordinary);
  }
  auto [band_x, band_f] = strip(true);
  auto field = persistent_homology(band_x, band_f);
  Index persist = 0;
  for (const auto& item : field.intervals)
    if (item.dimension == 1 && item.birth == 10 && !item.death) ++persist;
  s.require("perimeter dies over F2 despite integral image rank one", persist == 0);
  auto rp = real_projective_space(2);
  Persistence p(FilteredChains(rp, {{0}, {1}, {2}, {}}), 1);
  auto rp_obs = std::get<Obstruction>(decompose(p));
  s.require("pointwise torsion detected from zero prefix", rp_obs.from == 0 && rp_obs.order == 2 && verify(p, rp_obs));
  auto empty = Persistence(FilteredChains(CWComplex{}, {}), 0);
  s.require("empty diagram decomposes trivially", verify(empty, Barcode{}) && std::get<Barcode>(decompose(empty)).empty());
  std::mt19937 random(738);
  for (Index batch = 0; batch < 6; ++batch) {
    bool success = true;
    for (Index j = 0; j < 10; ++j)
      success &= disguised(random);
    s.require("ten disguised interval diagrams " + std::to_string(batch + 1), success);
  }
  return s.done();
}
