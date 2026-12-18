// Two-parameter persistence over F2 on a finite product of chains. Pairwise
// ranks admit a signed rectangle expansion. This expansion does not classify
// the module. Local Koszul homology also detects relations among incoming maps.
#pragma once

#include <morphe/topology/zigzag_homology.hpp>

#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <utility>
#include <vector>

namespace morphe::topology::zigzag {

struct Grade {
  std::size_t x, y;
  bool operator==(const Grade&) const = default;
};

struct GridModule {
  std::size_t width = 0, height = 0;
  std::vector<std::size_t> dimensions;   // x + width*y
  std::vector<Map> horizontal, vertical; // (width-1)*height and width*(height-1), row major

  std::size_t index(Grade p) const {
    detail::require(p.x < width && p.y < height && width <= std::numeric_limits<std::size_t>::max() / height,
                    "bifiltration: grade outside grid");
    return p.x + width * p.y;
  }
  const Map& right(Grade p) const {
    index(p);
    detail::require(p.x + 1 < width, "bifiltration: missing horizontal arrow");
    return horizontal.at(p.x + (width - 1) * p.y);
  }
  const Map& up(Grade p) const {
    index(p);
    detail::require(p.y + 1 < height, "bifiltration: missing vertical arrow");
    return vertical.at(p.x + width * p.y);
  }
};

namespace detail {
inline bool precedes(Grade p, Grade q) { return p.x <= q.x && p.y <= q.y; }
inline std::size_t grid_size(std::size_t w, std::size_t h) {
  require(w && h && w <= std::numeric_limits<std::size_t>::max() / h, "bifiltration: invalid grid size");
  return w * h;
}

inline Map compose(const Map& after, const Map& before) {
  Map result{after.rows, {}};
  for (const auto& v : before.columns)
    result.columns.push_back(image(after, v));
  return result;
}

inline Map transport(const GridModule& grid, Grade p, Grade q) {
  Map f = identity(grid.dimensions[grid.index(p)]);
  for (auto x = p.x; x < q.x; ++x)
    f = compose(grid.right({x, p.y}), f);
  for (auto y = p.y; y < q.y; ++y)
    f = compose(grid.up({q.x, y}), f);
  return f;
}
} // namespace detail

inline void validate(const GridModule& g) {
  const auto n = detail::grid_size(g.width, g.height);
  detail::require(g.dimensions.size() == n && g.horizontal.size() == n - g.height && g.vertical.size() == n - g.width,
                  "bifiltration: inconsistent grid or arrow counts");
  // Validate every column before using any as an index into another map.
  for (std::size_t y = 0; y < g.height; ++y)
    for (std::size_t x = 0; x < g.width; ++x) {
      const auto i = g.index({x, y});
      if (x + 1 < g.width) detail::check(g.right({x, y}), g.dimensions[i], g.dimensions[i + 1]);
      if (y + 1 < g.height) detail::check(g.up({x, y}), g.dimensions[i], g.dimensions[i + g.width]);
    }
  for (std::size_t y = 0; y + 1 < g.height; ++y)
    for (std::size_t x = 0; x + 1 < g.width; ++x)
      detail::require(detail::compose(g.up({x + 1, y}), g.right({x, y})) ==
                          detail::compose(g.right({x, y + 1}), g.up({x, y})),
                      "bifiltration: square fails to commute");
}

struct GridHomology {
  GridModule module;
  Column levels_x, levels_y; // actual sampled filtration thresholds
  std::vector<Homology> spaces;
  std::vector<Column> labels;

  std::vector<Simplex> cycle(Grade p, const Column& coefficients) const {
    const auto i = module.index(p);
    const auto& h = spaces.at(i);
    std::vector<Simplex> result;
    for (auto j : h.cycle(coefficients)) {
      auto s = h.complex().simplices.at(h.degree()).at(j);
      for (auto& v : s)
        v = labels.at(i).at(v);
      result.push_back(std::move(s));
    }
    return result;
  }
};

// Intersect two closed sublevels of a common simplicial complex at every
// requested pair of thresholds. Both input filtrations must be face monotone.
inline GridHomology bifiltration(const SimplicialComplex& k, const Filtration& fx, const Filtration& fy,
                                 std::span<const std::size_t> levels_x, std::span<const std::size_t> levels_y,
                                 std::size_t degree) {
  const auto n = detail::grid_size(levels_x.size(), levels_y.size());
  for (const auto levels : {levels_x, levels_y})
    for (std::size_t i = 1; i < levels.size(); ++i)
      detail::require(levels[i - 1] < levels[i], "bifiltration: thresholds must increase strictly");
  filtered_detail::checked_complex(k, fx);
  filtered_detail::checked_complex(k, fy);
  GridHomology h;
  h.levels_x.assign(levels_x.begin(), levels_x.end());
  h.levels_y.assign(levels_y.begin(), levels_y.end());
  h.spaces.reserve(n);
  auto& grid = h.module;
  grid.width = levels_x.size();
  grid.height = levels_y.size();
  for (std::size_t y = 0; y < grid.height; ++y)
    for (std::size_t x = 0; x < grid.width; ++x) {
      detail::Faces faces;
      for (std::size_t d = 0; d < k.simplices.size(); ++d)
        for (std::size_t j = 0; j < k.count(d); ++j)
          if (fx.stage(d, j) <= levels_x[x] && fy.stage(d, j) <= levels_y[y]) faces.insert(k.simplices[d][j]);
      auto node = detail::compress(faces);
      const auto i = grid.index({x, y});
      h.labels.push_back(std::move(node.labels));
      h.spaces.emplace_back(std::move(node.complex), degree);
      grid.dimensions.push_back(h.spaces[i].dimension());
      const auto arrow = [&](std::size_t j) {
        return induced(h.spaces[j], h.spaces[i], detail::relabel(h.labels[j], h.labels[i]));
      };
      if (x) grid.horizontal.push_back(arrow(i - 1));
      if (y) grid.vertical.push_back(arrow(i - grid.width));
    }
  validate(grid);
  return h;
}

// Any walk with comparable consecutive grades yields a zigzag. Repeated
// grades give identity arrows. A monotone walk gives ordinary persistence.
inline Path restrict_path(const GridModule& g, std::span<const Grade> walk) {
  validate(g);
  detail::require(!walk.empty(), "bifiltration: empty walk");
  Path p;
  for (auto a : walk)
    p.dimensions.push_back(g.dimensions[g.index(a)]);
  for (std::size_t i = 1; i < walk.size(); ++i) {
    const auto a = walk[i - 1], b = walk[i];
    if (detail::precedes(a, b))
      p.arrows.push_back({Direction::forward, detail::transport(g, a, b)});
    else if (detail::precedes(b, a))
      p.arrows.push_back({Direction::backward, detail::transport(g, b, a)});
    else
      throw std::invalid_argument("bifiltration: incomparable consecutive grades");
  }
  return p;
}

class GridRanks {
  std::size_t width_, height_;
  std::vector<Column> values_; // row p covers all grades q >= p

public:
  explicit GridRanks(const GridModule& g) : width_(g.width), height_(g.height) {
    validate(g);
    for (std::size_t y = 0; y < height_; ++y)
      for (std::size_t x = 0; x < width_; ++x) {
        auto start = detail::identity(g.dimensions[g.index({x, y})]);
        Column row;
        row.reserve((width_ - x) * (height_ - y));
        for (std::size_t j = y; j < height_; ++j) {
          if (j > y) start = detail::compose(g.up({x, j - 1}), start);
          auto f = start;
          for (std::size_t i = x; i < width_; ++i) {
            if (i > x) f = detail::compose(g.right({i - 1, j}), f);
            row.push_back(rank(f));
          }
        }
        values_.push_back(std::move(row));
      }
  }
  std::size_t width() const { return width_; }
  std::size_t height() const { return height_; }
  std::size_t at(Grade p, Grade q) const {
    detail::require(detail::precedes(p, q) && q.x < width_ && q.y < height_, "bifiltration: invalid rank query");
    return values_.at(p.y * width_ + p.x).at((q.y - p.y) * (width_ - p.x) + q.x - p.x);
  }
};

struct SignedRectangle {
  Grade low, high; // inclusive indices
  std::int64_t coefficient;
  bool operator==(const SignedRectangle&) const = default;
};

// Möbius inversion in the four endpoint coordinates. Missing ranks outside
// the sampled grid are zero. A negative term is part of the rank expansion.
inline std::vector<SignedRectangle> signed_rectangles(const GridRanks& r) {
  std::vector<SignedRectangle> out;
  for (std::size_t y = 0; y < r.height(); ++y)
    for (std::size_t x = 0; x < r.width(); ++x)
      for (std::size_t j = y; j < r.height(); ++j)
        for (std::size_t i = x; i < r.width(); ++i) {
          std::int64_t value = 0;
          for (unsigned mask = 0; mask < 16; ++mask) {
            const auto a = mask & 1, b = (mask >> 1) & 1, c = (mask >> 2) & 1, d = (mask >> 3) & 1;
            if (x < a || y < b || i + c >= r.width() || j + d >= r.height()) continue;
            const auto v = r.at({x - a, y - b}, {i + c, j + d});
            detail::require(v <= std::numeric_limits<std::int64_t>::max() / 16,
                            "bifiltration: rank too large for signed inversion");
            const auto term = static_cast<std::int64_t>(v);
            value += std::popcount(mask) % 2 ? -term : term;
          }
          if (value) out.push_back({{x, y}, {i, j}, value});
        }
  return out;
}

struct BigradedBetti {
  std::size_t generators, relations, syzygies;
  bool operator==(const BigradedBetti&) const = default;
};

// At each p compute the homology dimensions of the three-term Koszul
// complex M(diagonal) -> M(left) + M(below) -> M(p). In characteristic two
// both components carry positive signs. Treat missing predecessors as zero.
inline std::vector<BigradedBetti> bigraded_betti(const GridModule& g) {
  validate(g);
  std::vector<BigradedBetti> result;
  for (std::size_t y = 0; y < g.height; ++y)
    for (std::size_t x = 0; x < g.width; ++x) {
      const auto i = g.index({x, y});
      const auto left = x ? g.dimensions[i - 1] : 0, below = y ? g.dimensions[i - g.width] : 0;
      const auto diagonal = x && y ? g.dimensions[i - 1 - g.width] : 0;
      detail::require(below <= std::numeric_limits<std::size_t>::max() - left, "bifiltration: dimension overflow");
      detail::Echelon first(g.dimensions[i]), second(left + below);
      if (x)
        for (const auto& column : g.right({x - 1, y}).columns)
          first.span(column);
      if (y)
        for (const auto& column : g.up({x, y - 1}).columns)
          first.span(column);
      if (diagonal) {
        const auto& a = g.up({x - 1, y - 1});
        const auto& b = g.right({x - 1, y - 1});
        for (std::size_t j = 0; j < diagonal; ++j) {
          Column v = a.columns[j];
          for (auto z : b.columns[j])
            v.push_back(left + z);
          second.span(std::move(v));
        }
      }
      result.push_back(
          {g.dimensions[i] - first.rank(), left + below - first.rank() - second.rank(), diagonal - second.rank()});
    }
  return result;
}

} // namespace morphe::topology::zigzag
