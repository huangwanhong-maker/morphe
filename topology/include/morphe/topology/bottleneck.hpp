// Exact bottleneck distance on integer persistence diagrams. A perfect
// matching and a deficient set certify optimality independently. Sources
// and graph indexing in topology/cubical.md.
#pragma once

#include <morphe/topology/persistence.hpp>

#include <algorithm>
#include <compare>
#include <cstddef>
#include <limits>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

namespace morphe::topology {

// whole + half/2, without doubling the largest representable stage.
struct BottleneckRadius {
  std::size_t whole = 0;
  bool half = false;
  auto operator<=>(const BottleneckRadius&) const = default;
};

struct BottleneckCertificate {
  std::optional<BottleneckRadius> distance; // nullopt for infinity
  std::vector<std::size_t> matching;        // right index per left index
  std::vector<std::size_t> deficient;       // left subset with too few strictly closer neighbors
};

namespace bottleneck_detail {

class DiagramGraph {
public:
  DiagramGraph(const PersistenceDiagram& a, const PersistenceDiagram& b) : left_(a.intervals), right_(b.intervals) {
    if (left_.size() >= std::numeric_limits<std::size_t>::max() - right_.size())
      throw std::length_error("augmented diagram too large");
    for (auto side : {&left_, &right_}) {
      for (const auto& bar : *side) {
        if (bar.death && *bar.death < bar.birth) throw std::invalid_argument("interval ends before its birth");
        bound_ = std::max(bound_, bar.death.value_or(bar.birth));
      }
    }
  }

  std::size_t size() const { return left_.size() + right_.size(); }
  std::size_t bound() const { return bound_; }

  // Left is A followed by diagonal copies of B. Right is B followed
  // by diagonal copies of A. Each real point only needs its own copy.
  std::optional<BottleneckRadius> cost(std::size_t i, std::size_t j) const {
    const auto m = left_.size(), n = right_.size();
    if (i >= m && j >= n) return BottleneckRadius{};
    if (j >= n) return j - n == i ? diagonal(left_[i]) : std::nullopt;
    if (i >= m) return i - m == j ? diagonal(right_[j]) : std::nullopt;
    const auto& a = left_[i];
    const auto& b = right_[j];
    if (a.dimension != b.dimension || a.essential() != b.essential()) return std::nullopt;
    auto diff = [](std::size_t u, std::size_t v) { return u > v ? u - v : v - u; };
    return BottleneckRadius{std::max(diff(a.birth, b.birth), diff(a.death.value_or(0), b.death.value_or(0)))};
  }

private:
  static std::optional<BottleneckRadius> diagonal(const PersistenceInterval& bar) {
    if (!bar.death) return std::nullopt;
    auto lifetime = *bar.death - bar.birth;
    return BottleneckRadius{lifetime / 2, lifetime % 2 != 0};
  }
  const std::vector<PersistenceInterval>& left_;
  const std::vector<PersistenceInterval>& right_;
  std::size_t bound_ = 0;
};

struct ThresholdTest {
  std::vector<std::size_t> match, obstruction;
  bool perfect() const { return obstruction.empty(); }
};

// Hopcroft and Karp (1973), implicit dense adjacency, explicit DFS stack.
inline ThresholdTest decide(const DiagramGraph& graph, BottleneckRadius radius) {
  const auto n = graph.size();
  std::vector<std::size_t> left(n, n), right(n, n), depth(n), cursor(n), queue, path;
  auto adjacent = [&](std::size_t i, std::size_t j) {
    const auto c = graph.cost(i, j);
    return c && *c <= radius;
  };
  while (true) {
    queue.clear();
    std::fill(depth.begin(), depth.end(), n);
    for (std::size_t i = 0; i < n; ++i)
      if (left[i] == n) {
        depth[i] = 0;
        queue.push_back(i);
      }
    if (queue.empty()) return {std::move(left), {}};
    std::size_t last = n;
    for (std::size_t h = 0; h < queue.size(); ++h) {
      const auto i = queue[h];
      if (depth[i] >= last) break;
      for (std::size_t j = 0; j < n; ++j) {
        if (!adjacent(i, j)) continue;
        const auto next = right[j];
        if (next == n) {
          last = depth[i];
          break;
        }
        if (depth[next] == n) {
          depth[next] = depth[i] + 1;
          queue.push_back(next);
        }
      }
    }
    // Every neighbor of a reached left vertex is matched back into
    // the reached set, which also contains at least one unmatched root.
    if (last == n) return {{}, std::move(queue)};
    std::fill(cursor.begin(), cursor.end(), 0);
    for (std::size_t root = 0; root < n; ++root) {
      if (left[root] != n) continue;
      path.assign(1, root);
      while (!path.empty()) {
        auto i = path.back();
        bool advanced = false;
        while (cursor[i] < n) {
          const auto j = cursor[i]++;
          if (!adjacent(i, j)) continue;
          const auto next = right[j];
          if (next == n && depth[i] == last) {
            auto free = j;
            while (!path.empty()) {
              auto p = path.back();
              path.pop_back();
              right[free] = p;
              std::swap(left[p], free);
              depth[p] = n;
            }
            advanced = true;
            break;
          }
          if (next != n && depth[i] < last && depth[next] == depth[i] + 1) {
            path.push_back(next);
            advanced = true;
            break;
          }
        }
        if (!advanced) {
          depth[i] = n;
          path.pop_back();
        }
      }
    }
  }
}

} // namespace bottleneck_detail

// Maximum over dimensions. No cross-dimensional matching or pairing
// essential classes with the diagonal. Binary search integer radii, then
// test the only possible half-step inside the last bracket.
inline BottleneckCertificate bottleneck(const PersistenceDiagram& a, const PersistenceDiagram& b) {
  const bottleneck_detail::DiagramGraph graph(a, b);
  auto low = decide(graph, {0});
  if (low.perfect()) return {BottleneckRadius{}, std::move(low.match), {}};
  std::size_t lo = 0, hi = graph.bound();
  auto high = decide(graph, {hi});
  if (!high.perfect()) return {std::nullopt, {}, std::move(high.obstruction)};
  while (hi - lo > 1) {
    const auto mid = std::midpoint(lo, hi);
    auto test = decide(graph, {mid});
    if (test.perfect()) {
      hi = mid;
      high = std::move(test);
    } else {
      lo = mid;
      low = std::move(test);
    }
  }
  auto half = decide(graph, {lo, true});
  if (half.perfect()) return {BottleneckRadius{lo, true}, std::move(half.match), std::move(low.obstruction)};
  return {BottleneckRadius{hi}, std::move(high.match), std::move(half.obstruction)};
}

// Check both bounds directly, without running a matching algorithm.
// Invalid intervals throw even when the supplied certificate is empty.
inline bool verify_bottleneck(const PersistenceDiagram& a, const PersistenceDiagram& b,
                              const BottleneckCertificate& cert) {
  const bottleneck_detail::DiagramGraph graph(a, b);
  const auto n = graph.size();
  std::vector<bool> used(n), neighbor(n);
  if (cert.distance) {
    if (cert.matching.size() != n) return false;
    for (std::size_t i = 0; i < n; ++i) {
      auto j = cert.matching[i];
      if (j >= n || used[j]) return false;
      used[j] = true;
      auto c = graph.cost(i, j);
      if (!c || *c > *cert.distance) return false;
    }
    if (*cert.distance == BottleneckRadius{}) return cert.deficient.empty();
  } else if (!cert.matching.empty())
    return false;
  std::fill(used.begin(), used.end(), false);
  std::size_t count = 0;
  for (auto i : cert.deficient) {
    if (i >= n || used[i]) return false;
    used[i] = true;
    for (std::size_t j = 0; j < n; ++j) {
      if (neighbor[j]) continue;
      auto c = graph.cost(i, j);
      if (c && (!cert.distance || *c < *cert.distance)) {
        neighbor[j] = true;
        ++count;
      }
    }
  }
  return count < cert.deficient.size();
}

} // namespace morphe::topology
