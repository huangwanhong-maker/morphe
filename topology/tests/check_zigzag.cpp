#include "zigzag_common.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <random>
#include <vector>

namespace {
// Independent tiny limit-to-colimit oracle. Enumerate all compatible sections
// in the direct sum. Compute their classes in the quotient by edge relations.
// Dense bit masks have no dependence on the library's sparse column reduction.
using Word = std::uint64_t;

std::size_t dense_rank(std::vector<Word> columns) {
  std::size_t pivots = 0;
  for (Word mask = 1; mask; mask <<= 1) {
    std::size_t j = pivots;
    while (j < columns.size() && !(columns[j] & mask))
      ++j;
    if (j == columns.size()) continue;
    std::swap(columns[pivots], columns[j]);
    for (j = pivots + 1; j < columns.size(); ++j)
      if (columns[j] & mask) columns[j] ^= columns[pivots];
    ++pivots;
  }
  return pivots;
}

std::size_t brute(const zz::Path& p, std::size_t left, std::size_t right) {
  std::vector<std::size_t> offset(p.dimensions.size());
  std::size_t size = 0;
  for (auto j = left; j <= right; ++j) {
    offset[j] = size;
    size += p.dimensions[j];
  }
  if (size > 20) throw std::logic_error("small reference only");
  std::vector<Word> relations, equations;
  for (auto i = left; i < right; ++i) {
    const auto& a = p.arrows[i];
    const auto source = a.direction == D::forward ? i : i + 1;
    const auto target = a.direction == D::forward ? i + 1 : i;
    std::vector<Word> rows(p.dimensions[target]);
    for (std::size_t j = 0; j < rows.size(); ++j)
      rows[j] = Word{1} << (offset[target] + j);
    for (std::size_t j = 0; j < a.map.columns.size(); ++j) {
      const auto bit = Word{1} << (offset[source] + j);
      Word relation = bit;
      for (auto k : a.map.columns[j]) {
        rows[k] |= bit;
        relation |= Word{1} << (offset[target] + k);
      }
      relations.push_back(relation);
    }
    equations.insert(equations.end(), rows.begin(), rows.end());
  }
  const auto base = dense_rank(relations);
  for (Word tuple = 0; tuple < (Word{1} << size); ++tuple) {
    bool ok = true;
    for (auto row : equations)
      if (std::popcount(tuple & row) % 2) {
        ok = false;
        break;
      }
    if (ok) relations.push_back(tuple & ((Word{1} << p.dimensions[left]) - 1));
  }
  return dense_rank(relations) - base;
}

zz::Map random_map(std::mt19937& rng, std::size_t from, std::size_t to) {
  zz::Map f{to, zz::Columns(from)};
  for (auto& v : f.columns)
    for (std::size_t i = 0; i < to; ++i)
      if (rng() & 1) v.push_back(i);
  return f;
}

void example(Suite& s) {
  // Both arrows have rank one. The two lines in the middle can coincide
  // or be transverse. Dimensions and single-arrow ranks cannot tell.
  zz::Path p{{1, 2, 1}, {{D::forward, {2, {{0}}}}, {D::backward, {2, {{1}}}}}};
  const auto separate = zz::decompose(p);
  s.require("disjoint lines split", zz::verify(p, separate) && separate.size() == 2 && separate[0].first == 0 &&
                                        separate[0].last() == 1 && separate[1].first == 1 && separate[1].last() == 2);
  s.require("transverse full rank", zz::rank_invariant(p)[0][2] == 0);
  p.arrows.back().map.columns = {{0}};
  const auto same = zz::decompose(p);
  s.require("one spanning and one singleton", zz::verify(p, same) && same.size() == 2 && same[0].last() == 2 &&
                                                  same[1].first == same[1].last() && same[1].first == 1);
  s.require("coincident full rank", zz::rank_invariant(p)[0][2] == 1);
  s.require("Möbius inversion", zz::invert(zz::rank_invariant(p)) == std::vector<zz::Multiplicity>{{0, 2, 1}, {1, 1, 1}});

  const zz::Path q{{1, 2, 1}, {{D::backward, {1, {{0}, {0}}}}, {D::forward, {1, {{0}, {0}}}}}};
  const auto b = zz::decompose(q);
  s.require("outward kernel singleton", zz::verify(q, b) && b.size() == 2 && b[1].at(1) == zz::Column{0, 1});
  auto wrong = b;
  wrong[1].representatives[0] = {1};
  s.require("detect invalid outward image", !zz::verify(q, wrong));
  wrong = b;
  wrong.pop_back();
  s.require("detect missing class", !zz::verify(q, wrong));
  wrong = b;
  wrong.push_back(b[0]);
  s.require("detect dependent histories", !zz::verify(q, wrong));
  wrong = b;
  wrong[0].representatives[1] = {9};
  s.require("detect invalid representative", !zz::verify(q, wrong));
  wrong = b;
  wrong[0].representatives[1] = {};
  s.require("detect zero representative", !zz::verify(q, wrong));
  wrong = b;
  wrong[0].first = 3;
  s.require("detect support overrun", !zz::verify(q, wrong));
  wrong = b;
  wrong[1].representatives.clear();
  s.require("detect empty support", !zz::verify(q, wrong));
  s.require("bounds on representatives", rejects([&] { b[1].at(0); }));
  const zz::Path point{{3}, {}};
  s.require("one vertex", zz::verify(point, zz::decompose(point)) &&
                              zz::invert(zz::rank_invariant(point)) == std::vector<zz::Multiplicity>{{0, 0, 3}});
  const zz::Path empty{{0, 0}, {{D::backward, {0, {}}}}};
  s.require("empty vector spaces", zz::decompose(empty).empty() && zz::verify(empty, {}));
  s.require("map application", zz::map_vector({2, {{0, 1}, {1}}}, {0, 1}) == zz::Column{0});
  s.require("map rank", zz::rank({3, {{0, 1}, {1, 2}, {0, 2}}}) == 2);
}

void random_paths(Suite& s) {
  std::mt19937 rng(534);
  bool spans = true, reference = true, inverted = true, reverse = true, certificate = true;
  for (unsigned trial = 0; trial < 350; ++trial) {
    const auto n = 2 + rng() % 5;
    zz::Path p;
    for (unsigned i = 0; i < n; ++i) {
      p.dimensions.push_back(rng() % 4);
      if (i) {
        const auto a = p.dimensions[i - 1], b = p.dimensions[i];
        const bool f = rng() % 2;
        p.arrows.push_back({f ? D::forward : D::backward, random_map(rng, f ? a : b, f ? b : a)});
      }
    }
    const auto bars = zz::decompose(p);
    certificate &= zz::verify(p, bars);
    const auto ranks = zz::rank_invariant(p);
    const auto counts = zz::invert(ranks);
    auto q = p;
    std::reverse(q.dimensions.begin(), q.dimensions.end());
    std::reverse(q.arrows.begin(), q.arrows.end());
    for (auto& a : q.arrows)
      a.direction = a.direction == D::forward ? D::backward : D::forward;
    const auto reversed = zz::rank_invariant(q);
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = i; j < n; ++j) {
        std::size_t count = 0, expected = 0, actual = 0;
        for (const auto& bar : bars) {
          if (bar.first <= i && j <= bar.last()) ++count;
          if (bar.first == i && bar.last() == j) ++expected;
        }
        for (const auto& b : counts)
          if (b.first == i && b.last == j) actual += b.count;
        spans &= count == ranks[i][j];
        inverted &= expected == actual;
        reverse &= reversed[n - 1 - j][n - 1 - i] == ranks[i][j];
        reference &= brute(p, i, j) == ranks[i][j];
      }
  }
  s.require("350 random decomposition certificates", certificate);
  s.require("bar counts equal independently propagated ranks", spans);
  s.require("every subpath against exhaustive limit to colimit", reference);
  s.require("every multiplicity by inversion", inverted);
  s.require("rank reflection when reversing time", reverse);

  // No bit-width restriction in the production algorithm.
  zz::Path wide{{85, 72, 68, 74},
                {{D::forward, random_map(rng, 85, 72)},
                 {D::backward, random_map(rng, 68, 72)},
                 {D::forward, random_map(rng, 68, 74)}}};
  s.require("wide sparse coordinates", zz::verify(wide, zz::decompose(wide)));
  zz::Path long_path;
  for (std::size_t i = 0; i < 160; ++i) {
    long_path.dimensions.push_back(5);
    if (i) long_path.arrows.push_back({i % 2 ? D::forward : D::backward, random_map(rng, 5, 5)});
  }
  s.require("long changing bases", zz::verify(long_path, zz::decompose(long_path)));
}

// Counts from tests/zigzag_reference.py, which enumerates quotient cosets.
void binary_planes(Suite& s) {
  auto map = [](unsigned bits) {
    zz::Map f{2, zz::Columns(2)};
    for (unsigned j = 0; j < 2; ++j)
      for (unsigned i = 0; i < 2; ++i)
        if (bits & (1u << (i + 2 * j))) f.columns[j].push_back(i);
    return f;
  };
  bool certificates = true, histograms = true;
  for (auto a : {D::forward, D::backward})
    for (auto b : {D::forward, D::backward}) {
      std::array<unsigned, 3> counts{};
      for (unsigned f = 0; f < 16; ++f)
        for (unsigned g = 0; g < 16; ++g) {
          const zz::Path p{{2, 2, 2}, {{a, map(f)}, {b, map(g)}}};
          const auto r = zz::rank_invariant(p);
          ++counts.at(r[0][2]);
          certificates &= zz::verify(p, zz::decompose(p));
        }
      histograms &= (counts == (a == b ? std::array{58u, 162u, 36u} : std::array{85u, 135u, 36u}));
    }
  s.require("all 1024 binary plane diagrams verify", certificates);
  s.require("rank histograms agree with enumerated quotient cosets", histograms);
}

void invalid(Suite& s) {
  s.require("nonempty path", rejects([] { zz::decompose({}); }));
  s.require("consistent shape", rejects([] { zz::rank_invariant({{1, 1}, {}}); }));
  s.require("backward dimensions", rejects([] { zz::decompose({{1, 2}, {{D::backward, {2, {{0}}}}}}); }));
  s.require("repeated position", rejects([] { zz::rank({1, {{0, 0}}}); }));
  s.require("unsorted position", rejects([] { zz::rank({2, {{1, 0}}}); }));
  s.require("out-of-range position", rejects([] { zz::rank({1, {{1}}}); }));
  s.require("invalid vector", rejects([] { zz::map_vector({0, {}}, {1}); }));
  s.require("rank table shape", rejects([] { zz::invert({{1, 0}, {0}}); }));
  s.require("lower triangle", rejects([] { zz::invert({{1, 0}, {1, 1}}); }));
  s.require("rank increases", rejects([] { zz::invert({{1, 2}, {0, 1}}); }));
  s.require("negative mixed difference", rejects([] { zz::invert({{1, 1, 0}, {0, 1, 1}, {0, 0, 1}}); }));
}
} // namespace
int main() {
  Suite s;
  example(s);
  random_paths(s);
  binary_planes(s);
  invalid(s);
  return s.done();
}
