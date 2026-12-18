// Persistent degree-one cohomology with auditable sparse representatives.
// See circular.md for the triangular certificate and the filtration convention.
#pragma once

#include <morphe/topology/cohomology.hpp>
#include <morphe/topology/filtered_morse.hpp>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

namespace morphe::topology::circular {
using arithmetic::Integer;
using arithmetic::Residue;
using Index = std::size_t;
using Sparse = std::map<Index, Residue>;

struct Bar {
  Index birth = 0, creator = 0;       // creator is an original edge index
  std::optional<Index> death, killer; // killer is an original triangle index
  Sparse representative;              // coordinates on original edges immediately before death
  bool alive(Index stage) const { return birth <= stage && (!death || stage < *death); }
};
struct Barcode {
  Residue prime = 0;
  std::vector<Bar> bars; // creator order, including ties of zero length
  Index betti(Index stage) const {
    return static_cast<Index>(std::count_if(bars.begin(), bars.end(), [&](const Bar& b) { return b.alive(stage); }));
  }
};

namespace detail {
inline constexpr Index missing = std::numeric_limits<Index>::max();
inline void prime(Residue p) {
  if (p > static_cast<Residue>(std::numeric_limits<std::int64_t>::max()) || !arithmetic::is_prime(p))
    throw std::invalid_argument("circular: need a prime below 2^63");
}
class Forest {
  std::vector<Index> parent_, size_;

public:
  explicit Forest(Index n) : parent_(n), size_(n, 1) { std::iota(parent_.begin(), parent_.end(), 0); }
  Index root(Index i) {
    while (parent_[i] != i) {
      parent_[i] = parent_[parent_[i]];
      i = parent_[i];
    }
    return i;
  }
  bool merge(Index a, Index b) {
    a = root(a);
    b = root(b);
    if (a == b) return false;
    if (size_[a] < size_[b]) std::swap(a, b);
    parent_[b] = a;
    size_[a] += size_[b];
    return true;
  }
};

using Event = std::tuple<Index, Index, Index>;
inline std::vector<Event> order(const Filtration& f) {
  std::vector<Event> out;
  for (Index i = 0; i < f.edge.size(); ++i)
    out.emplace_back(f.edge[i], 1, i);
  for (Index i = 0; i < f.face.size(); ++i)
    out.emplace_back(f.face[i], 2, i);
  std::sort(out.begin(), out.end());
  return out;
}
inline void add(Sparse& a, const Sparse& b, Residue q, Residue p) {
  for (auto [j, x] : b) {
    Residue& y = a[j];
    y = arithmetic::mod_add(y, arithmetic::mod_mul(q, x, p), p);
    if (!y) a.erase(j);
  }
}
inline Sparse evaluation(const algebra::ChainComplex& c, Index face, const std::vector<Sparse>& rows, Residue prime) {
  Sparse out;
  for (const auto& e : c.boundary[2].columns[face])
    add(out, rows[e.index], e.value.sign() > 0 ? 1 : prime - 1, prime);
  return out;
}
} // namespace detail

// A positive edge creates a class supported on this chord. A triangle
// retires the youngest active row evaluating nontrivially on its boundary.
// Update all older rows by adding a multiple of that row.
inline Barcode persistence(const SimplicialComplex& k, const Filtration& f, Residue prime) {
  detail::prime(prime);
  auto c = filtered_detail::checked_complex(k, f);
  detail::Forest forest(k.vertices);
  Barcode out{prime, {}};
  std::vector<Sparse> rows(k.count(1));
  for (auto [stage, d, i] : detail::order(f)) {
    if (d == 1) {
      const auto& s = k.simplices[1][i];
      if (!forest.merge(s[0], s[1])) {
        rows[i][out.bars.size()] = 1;
        out.bars.push_back({stage, i, {}, {}, {}});
      }
      continue;
    }
    auto v = detail::evaluation(c, i, rows, prime);
    if (v.empty()) continue;
    auto [pivot, a] = *v.rbegin();
    auto& b = out.bars[pivot];
    b.death = stage;
    b.killer = i;
    auto inverse = arithmetic::mod_inverse(a, prime);
    for (Index j = 0; j < rows.size(); ++j) {
      auto it = rows[j].find(pivot);
      if (it == rows[j].end()) continue;
      b.representative.emplace(j, it->second);
      auto multiplier = arithmetic::mod_mul(inverse, prime - it->second, prime);
      detail::add(rows[j], v, multiplier, prime);
    }
  }
  for (Index i = 0; i < rows.size(); ++i)
    for (auto [bar, a] : rows[i])
      out.bars[bar].representative.emplace(i, a);
  return out;
}

// Independently verify a complete certificate. Each row starts with its
// own chord, vanishes on the spanning forest, and has a unique first
// nonzero triangle evaluation (or none). No reduction is repeated.
inline bool verify(const SimplicialComplex& k, const Filtration& f, const Barcode& barcode) {
  const auto p = barcode.prime;
  if (p > static_cast<Residue>(std::numeric_limits<std::int64_t>::max()) || !arithmetic::is_prime(p)) return false;
  auto c = filtered_detail::checked_complex(k, f);
  detail::Forest forest(k.vertices);
  auto events = detail::order(f);
  std::vector<Index> creation(k.count(1), detail::missing);
  Index count = 0;
  for (auto [stage, d, i] : events)
    if (d == 1) {
      const auto& edge = k.simplices[1][i];
      if (!forest.merge(edge[0], edge[1])) {
        if (count == barcode.bars.size()) return false;
        const auto& b = barcode.bars[count];
        if (b.creator != i || b.birth != stage) return false;
        creation[i] = count++;
      }
    }
  if (count != barcode.bars.size()) return false;
  std::vector<Sparse> rows(k.count(1));
  for (Index j = 0; j < count; ++j) {
    const auto& b = barcode.bars[j];
    if (bool(b.death) != bool(b.killer)) return false;
    if (b.killer && (*b.killer >= k.count(2) || *b.death != f.face[*b.killer])) return false;
    auto it = b.representative.find(b.creator);
    if (it == b.representative.end() || it->second != 1) return false;
    for (auto [i, x] : b.representative) {
      if (i >= rows.size() || creation[i] == detail::missing || creation[i] < j || !x || x >= p ||
          (b.death && f.edge[i] > *b.death))
        return false;
      rows[i][j] = x;
    }
  }
  std::vector<bool> dead(count, false);
  for (auto [stage, d, i] : events)
    if (d == 2) {
      bool used = false;
      for (const auto& [j, value] : detail::evaluation(c, i, rows, p))
        if (!dead[j]) {
          if (used || barcode.bars[j].killer != i) return false;
          dead[j] = true;
          used = true;
        }
    }
  for (Index j = 0; j < count; ++j)
    if (dead[j] != bool(barcode.bars[j].death)) return false;
  return true;
}

struct Slice {
  SimplicialComplex complex;                     // two-skeleton at the requested grade
  std::vector<Index> vertices, edges, triangles; // local index -> original index
  Cochain cocycle;                               // centered integer residues in local edge order
  Residue prime = 0;
};

inline Slice at(const SimplicialComplex& k, const Filtration& f, const Barcode& barcode, Index bar, Index stage) {
  if (!verify(k, f, barcode)) throw std::invalid_argument("circular: invalid persistence certificate");
  if (bar >= barcode.bars.size() || !barcode.bars[bar].alive(stage))
    throw std::invalid_argument("circular: requested class absent at this grade");
  Slice out;
  out.prime = barcode.prime;
  auto& s = out.complex;
  const auto& row = barcode.bars[bar].representative;
  std::vector<Index> index(k.vertices, detail::missing);
  s.simplices.resize(std::min<Index>(3, k.simplices.size()));
  for (Index d = 0; d < s.simplices.size(); ++d)
    for (Index i = 0; i < k.count(d); ++i)
      if (f.stage(d, i) <= stage) {
        if (d == 0) index[i] = s.vertices++;
        auto simplex = k.simplices[d][i];
        for (auto& v : simplex)
          v = index[v];
        s.simplices[d].push_back(std::move(simplex));
        (d == 0 ? out.vertices : d == 1 ? out.edges : out.triangles).push_back(i);
        if (d == 1) {
          auto it = row.find(i);
          Residue x = it == row.end() ? 0 : it->second;
          out.cocycle.push_back(x > out.prime / 2 ? Integer(x) - Integer(out.prime) : Integer(x));
        }
      }
  return out;
}
} // namespace morphe::topology::circular
