// Finite type-A diagrams over F2. Right-filtration basis changes carry the
// entire history of each active generator. The resulting interval sequences
// certify the direct sum decomposition by a basis at every vertex.
// See ../../../zigzag.md for conventions, proof and cost.
#pragma once

#include <algorithm>
#include <cstddef>
#include <iterator>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace morphe::topology::zigzag {

using Column = std::vector<std::size_t>; // strictly increasing support of a vector over F2
using Columns = std::vector<Column>;

struct Map {
  std::size_t rows = 0; // target dimension
  Columns columns;      // one per source basis vector
  bool operator==(const Map&) const = default;
};

enum class Direction { forward, backward };

struct Arrow {
  Direction direction = Direction::forward;
  Map map; // always source -> target, including backward arrows
};

struct Path {
  std::vector<std::size_t> dimensions;
  std::vector<Arrow> arrows; // arrow i joins vertices i and i+1
};

namespace detail {
inline void require(bool ok, const char* message) {
  if (!ok) throw std::invalid_argument(message);
}

inline bool valid(const Column& v, std::size_t dimension) {
  return v.empty() ||
         (v.back() < dimension && std::is_sorted(v.begin(), v.end()) && std::adjacent_find(v.begin(), v.end()) == v.end());
}

inline void check(const Map& f, std::size_t source, std::size_t target) {
  require(f.rows == target && f.columns.size() == source, "zigzag: map has wrong dimensions");
  for (const auto& v : f.columns)
    require(valid(v, target), "zigzag: invalid binary support");
}

inline void add(Column& x, const Column& y) {
  Column sum;
  std::set_symmetric_difference(x.begin(), x.end(), y.begin(), y.end(), std::back_inserter(sum));
  x.swap(sum);
}

inline Column image(const Map& f, const Column& x) {
  Column y;
  for (auto j : x)
    add(y, f.columns[j]);
  return y;
}

// Each pivot stores a value and the same elimination applied to its label.
// The label can track a preimage, a cycle coordinate or a change of basis.
class Echelon {
  Columns values_, labels_;
  std::size_t rank_ = 0;

public:
  explicit Echelon(std::size_t rows) : values_(rows), labels_(rows) {}
  std::size_t rank() const { return rank_; }
  const Column& value(std::size_t pivot) const { return values_[pivot]; }
  const Column& label(std::size_t pivot) const { return labels_[pivot]; }

  void reduce(Column& x, Column& label) const {
    while (!x.empty()) {
      const auto pivot = x.back();
      if (values_[pivot].empty()) break;
      add(x, values_[pivot]);
      add(label, labels_[pivot]);
    }
  }

  // A dependence leaves its relation in label. An independent column
  // transfers its reduced value and label to the echelon basis.
  bool insert(Column x, Column& label) {
    reduce(x, label);
    if (x.empty()) return false;
    const auto p = x.back();
    values_[p] = std::move(x);
    labels_[p] = std::move(label);
    ++rank_;
    return true;
  }

  bool span(Column x) {
    Column empty;
    return insert(std::move(x), empty);
  }

  Column coordinates(Column x) const {
    Column c;
    reduce(x, c);
    require(x.empty(), "zigzag: vector outside span");
    return c;
  }

  Columns basis() && {
    Columns result;
    for (auto& v : values_)
      if (!v.empty()) result.push_back(std::move(v));
    return result;
  }
};

inline Map identity(std::size_t dimension) {
  Map m{dimension, {}};
  for (std::size_t j = 0; j < dimension; ++j)
    m.columns.push_back({j});
  return m;
}
} // namespace detail

inline void validate(const Path& path) {
  const auto& d = path.dimensions;
  detail::require(!d.empty() && path.arrows.size() == d.size() - 1,
                  "zigzag: nonempty path with one arrow per step required");
  for (std::size_t i = 0; i < path.arrows.size(); ++i) {
    const auto& a = path.arrows[i];
    if (a.direction == Direction::forward)
      detail::check(a.map, d[i], d[i + 1]);
    else if (a.direction == Direction::backward)
      detail::check(a.map, d[i + 1], d[i]);
    else
      throw std::invalid_argument("zigzag: invalid arrow direction");
  }
}

inline Column map_vector(const Map& f, const Column& x) {
  detail::check(f, f.columns.size(), f.rows);
  detail::require(detail::valid(x, f.columns.size()), "zigzag: invalid input support");
  return detail::image(f, x);
}

inline std::size_t rank(const Map& f) {
  detail::check(f, f.columns.size(), f.rows);
  detail::Echelon basis(f.rows);
  for (const auto& x : f.columns)
    basis.span(x);
  return basis.rank();
}

struct Interval {
  std::size_t first = 0;
  Columns representatives; // coordinates at successive vertices starting at first

  // Intervals are inclusive at both ends. A singleton has one representative.
  std::size_t last() const {
    detail::require(!representatives.empty(), "zigzag: empty interval");
    return first + (representatives.size() - 1);
  }
  const Column& at(std::size_t vertex) const {
    detail::require(vertex >= first && vertex - first < representatives.size(), "zigzag: vertex outside interval");
    return representatives[vertex - first];
  }
};

using Barcode = std::vector<Interval>;

namespace detail {
// Earlier in the right filtration can mean later in time. Adding one active
// representative to a later one only changes their common support. At the
// start of that overlap either the source is a backward birth in the kernel
// or the destination is a forward birth outside the image.
inline void combine(Interval& destination, const Interval& source) {
  const auto n = std::min(destination.representatives.size(), source.representatives.size());
  for (std::size_t i = 1; i <= n; ++i)
    add(destination.representatives[destination.representatives.size() - i],
        source.representatives[source.representatives.size() - i]);
}

inline Barcode forward(Barcode& active, const Map& f, std::size_t step, Barcode& ended) {
  Barcode next;
  const auto none = active.size();
  std::vector<std::size_t> owner(f.rows, none);
  Columns images;
  // Keep each survivor's history at the old length until all changes of
  // basis have been applied at this arrow.
  for (auto& bar : active) {
    auto y = image(f, bar.representatives.back());
    while (!y.empty() && owner[y.back()] != none) {
      const auto j = owner[y.back()];
      add(y, images[j]);
      combine(bar, next[j]);
    }
    if (y.empty())
      ended.push_back(std::move(bar));
    else {
      owner[y.back()] = next.size();
      next.push_back(std::move(bar));
      images.push_back(std::move(y));
    }
  }
  for (std::size_t j = 0; j < next.size(); ++j)
    next[j].representatives.push_back(std::move(images[j]));
  // A basis for the cokernel follows all previous births.
  for (std::size_t i = 0; i < f.rows; ++i)
    if (owner[i] == none) next.push_back({step, {{i}}});
  return next;
}

inline Barcode backward(Barcode& active, const Map& f, std::size_t step, Barcode& ended) {
  Echelon old(active.size()), pullback(active.size());
  for (std::size_t i = 0; i < active.size(); ++i) {
    Column unit{i};
    old.insert(active[i].representatives.back(), unit);
  }
  Barcode next;
  for (std::size_t j = 0; j < f.columns.size(); ++j) {
    Column preimage{j};
    if (!pullback.insert(old.coordinates(f.columns[j]), preimage))
      next.push_back({step, {std::move(preimage)}}); // kernel births precede the survivors
  }
  // Pivot p lifts after adding only indices below p. Visit descending p so
  // every source of such a history addition is still unchanged.
  for (std::size_t p = active.size(); p-- > 0;) {
    const auto& v = pullback.value(p);
    if (v.empty()) continue;
    for (auto q : v)
      if (q != p) combine(active[p], active[q]);
    active[p].representatives.push_back(pullback.label(p));
  }
  for (std::size_t p = 0; p < active.size(); ++p) {
    if (pullback.value(p).empty())
      ended.push_back(std::move(active[p]));
    else
      next.push_back(std::move(active[p]));
  }
  return next;
}
} // namespace detail

inline Barcode decompose(const Path& path) {
  validate(path);
  Barcode active, ended;
  for (std::size_t j = 0; j < path.dimensions[0]; ++j)
    active.push_back({0, {{j}}});
  for (std::size_t i = 0; i < path.arrows.size(); ++i) {
    const auto& a = path.arrows[i];
    active = a.direction == Direction::forward ? detail::forward(active, a.map, i + 1, ended)
                                               : detail::backward(active, a.map, i + 1, ended);
  }
  for (auto& bar : active)
    ended.push_back(std::move(bar));
  std::stable_sort(ended.begin(), ended.end(), [](const Interval& a, const Interval& b) {
    return a.first < b.first || (a.first == b.first && a.last() < b.last());
  });
  return ended;
}

// Check an arbitrary proposed direct sum. An outward arrow at either end
// must kill its last representative. A basis at every vertex also rules out
// incoming components spilling into a new interval.
inline bool verify(const Path& path, const Barcode& bars) {
  validate(path);
  const auto n = path.dimensions.size();
  std::vector<detail::Echelon> basis;
  for (auto dimension : path.dimensions)
    basis.emplace_back(dimension);
  for (const auto& bar : bars) {
    if (bar.first >= n || bar.representatives.empty() || bar.representatives.size() > n - bar.first) return false;
    const auto last = bar.last();
    for (auto i = bar.first; i <= last; ++i) {
      if (!detail::valid(bar.at(i), path.dimensions[i]) || !basis[i].span(bar.at(i))) return false;
    }
    const auto check = [&](std::size_t source, std::size_t target, const Map& f) {
      const auto y = detail::image(f, bar.at(source));
      return target < bar.first || target > last ? y.empty() : y == bar.at(target);
    };
    for (auto i = bar.first; i <= last; ++i) {
      if (i && path.arrows[i - 1].direction == Direction::backward && !check(i, i - 1, path.arrows[i - 1].map))
        return false;
      if (i + 1 < n && path.arrows[i].direction == Direction::forward && !check(i, i + 1, path.arrows[i].map))
        return false;
    }
  }
  for (std::size_t i = 0; i < n; ++i)
    if (basis[i].rank() != path.dimensions[i]) return false;
  return true;
}

namespace detail {
// Propagate the possible right endpoints of compatible sections. On a
// backward arrow use the inverse image of a subspace, computed as the kernel
// of the map followed by the quotient by that subspace.
inline Columns extend(const Columns& space, const Arrow& arrow) {
  const auto& f = arrow.map;
  Echelon basis(f.rows);
  if (arrow.direction == Direction::forward) {
    for (const auto& v : space)
      basis.span(image(f, v));
    return std::move(basis).basis();
  }
  for (const auto& v : space)
    basis.span(v);
  Columns preimage;
  for (std::size_t j = 0; j < f.columns.size(); ++j) {
    Column label{j};
    if (!basis.insert(f.columns[j], label)) preimage.push_back(std::move(label));
  }
  return preimage;
}
} // namespace detail

using RankTable = std::vector<std::vector<std::size_t>>; // upper triangle including diagonal

// Independent of the right-filtration decomposition. On any interval summand,
// endpoints reachable from the full and zero left spaces differ by one
// dimension precisely when the summand spans [i,j].
inline RankTable rank_invariant(const Path& path) {
  validate(path);
  const auto n = path.dimensions.size();
  RankTable ranks(n, std::vector<std::size_t>(n));
  for (std::size_t i = 0; i < n; ++i) {
    auto any = detail::identity(path.dimensions[i]).columns;
    Columns zero;
    ranks[i][i] = any.size();
    for (std::size_t j = i + 1; j < n; ++j) {
      any = detail::extend(any, path.arrows[j - 1]);
      zero = detail::extend(zero, path.arrows[j - 1]);
      ranks[i][j] = any.size() - zero.size();
    }
  }
  return ranks;
}

struct Multiplicity {
  std::size_t first, last, count;
  bool operator==(const Multiplicity&) const = default;
};

// Invert counts of bars containing each query interval. A valid rank table
// has nonnegative mixed differences, including at the outer boundary.
inline std::vector<Multiplicity> invert(const RankTable& r) {
  const auto n = r.size();
  detail::require(n > 0, "zigzag: empty rank table");
  for (std::size_t i = 0; i < n; ++i) {
    detail::require(r[i].size() == n, "zigzag: nonsquare rank table");
    for (std::size_t j = 0; j < i; ++j)
      detail::require(!r[i][j], "zigzag: nonzero lower triangle");
  }
  std::vector<Multiplicity> result;
  for (std::size_t i = 0; i < n; ++i) {
    const auto start = [&](std::size_t j) {
      if (j == n) return std::size_t{0};
      const auto earlier = i ? r[i - 1][j] : 0;
      detail::require(earlier <= r[i][j], "zigzag: rank increases under extension");
      return r[i][j] - earlier;
    };
    for (std::size_t j = i; j < n; ++j) {
      const auto a = start(j), b = start(j + 1);
      detail::require(a >= b, "zigzag: negative interval multiplicity");
      if (a > b) result.push_back({i, j, a - b});
    }
  }
  return result;
}

} // namespace morphe::topology::zigzag
