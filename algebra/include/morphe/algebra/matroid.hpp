// Exact small loopless matroids on labelled ground sets. The validated
// rank table is shared by Bergman geometry and the ordinary Chow ring.
// See matroid_geometry.md for conventions and size limits.
#pragma once
#include "arrangement.hpp"
#include <numeric>

namespace morphe::algebra::tropical {

using Index = std::size_t;
using Mask = arrangements::Mask;
using Q = arrangements::Q;
using Z = arrangements::Z;
using Vector = arrangements::Vector;
using Matrix = arrangements::Matrix;
using Flag = std::vector<Mask>;
using Edges = std::vector<std::pair<Index, Index>>;

namespace detail {
using arrangements::detail::bit;
using arrangements::detail::count;
using arrangements::detail::low;
using arrangements::detail::subset;
inline Index label(Mask bit) { return std::countr_zero(bit); }
inline void require(bool ok, const char* message) {
  if (!ok) throw std::invalid_argument(message);
}
inline Index entries(Index n, Index budget) {
  require(n > 0, "matroid: empty ground set");
  if (n >= std::numeric_limits<Index>::digits || n >= std::numeric_limits<Mask>::digits || (Index(1) << n) > budget)
    throw std::length_error("matroid: subset budget exceeded");
  return Index(1) << n;
}
inline Q number(Index n) { return Q(static_cast<long long>(n)); } // ranks and label counts only
} // namespace detail

class Matroid {
  Index n_;
  std::vector<Index> ranks_;
  Flag closures_, flats_, circuits_, bases_;

  // Check the local rank axioms along cube edges and square faces.
  void check_table() {
    using namespace detail;
    require(!ranks_.front(), "matroid: rank of empty set");
    for (Mask s = 0; s <= all(); ++s)
      for (auto x = all() ^ s; x; x &= x - 1) {
        auto i = low(x);
        require(ranks_[s] <= ranks_[s | i] && ranks_[s | i] <= ranks_[s] + 1, "matroid: invalid rank increment");
        if (!s) require(ranks_[i] == 1, "matroid: loop");
        for (auto y = x ^ i; y; y &= y - 1) {
          auto j = low(y);
          require(ranks_[s | i | j] <= n_ && ranks_[s | j] <= n_ &&
                      ranks_[s] + ranks_[s | i | j] <= ranks_[s | i] + ranks_[s | j],
                  "matroid: submodularity");
        }
      }
  }
  void build() {
    using namespace detail;
    check_table();
    closures_.resize(ranks_.size());
    for (Mask s = 0; s <= all(); ++s) {
      auto r = ranks_[s];
      auto f = s;
      for (auto t = all() ^ s; t; t &= t - 1)
        if (r == ranks_[s | low(t)]) f |= low(t);
      closures_[s] = f;
      if (f == s) flats_.push_back(s);
      if (r == count(s) && r == rank()) bases_.push_back(s);
      if (r + 1 == count(s)) {
        bool minimal = true;
        for (auto t = s; t; t &= t - 1)
          if (ranks_[s ^ low(t)] != r) {
            minimal = false;
            break;
          }
        if (minimal) circuits_.push_back(s);
      }
    }
  }
  template <class Function> static Matroid tabulate(Index n, Index budget, Function rank) {
    std::vector<Index> table(detail::entries(n, budget));
    for (Mask s = 0; s < table.size(); ++s)
      table[s] = rank(s);
    return Matroid(n, std::move(table), budget);
  }

public:
  static constexpr Index default_budget = 65536;
  Matroid(Index labels, std::vector<Index> ranks, Index budget = default_budget) : n_(labels), ranks_(std::move(ranks)) {
    detail::require(ranks_.size() == detail::entries(n_, budget), "matroid: rank table length");
    build();
  }
  explicit Matroid(const arrangements::Arrangement& a, Index budget = default_budget)
      : Matroid(tabulate(a.labels(), budget, [&](Mask s) { return a.rank(s); })) {}
  static Matroid uniform(Index n, Index rank, Index budget = default_budget) {
    detail::require(rank && rank <= n, "matroid: invalid uniform rank");
    return tabulate(n, budget, [&](Mask s) { return std::min(detail::count(s), rank); });
  }
  static Matroid from_bases(Index n, const Flag& bases, Index budget = default_budget) {
    auto total = detail::entries(n, budget);
    detail::require(!bases.empty(), "matroid: empty family of bases");
    auto r = detail::count(bases.front());
    for (auto b : bases)
      detail::require(b < total && detail::count(b) == r, "matroid: invalid basis");
    // Downward closure gives independent sets. A second subset
    // transform computes the maximum size of an independent subset.
    std::vector<Index> ranks(total);
    for (auto b : bases)
      ranks[b] = r;
    for (Mask s = total - 1; s; --s)
      if (ranks[s])
        for (auto t = s; t; t &= t - 1)
          ranks[s ^ detail::low(t)] = ranks[s] - 1;
    for (Mask s = 1; s < total; ++s)
      for (auto t = s; t; t &= t - 1)
        ranks[s] = std::max(ranks[s], ranks[s ^ detail::low(t)]);
    return Matroid(n, std::move(ranks), budget);
  }
  static Matroid graphic(Index vertices, const Edges& edges, Index budget = default_budget) {
    detail::entries(edges.size(), budget);
    std::map<Index, Index> labels;
    Edges compact;
    for (auto [u, v] : edges) {
      detail::require(u < vertices && v < vertices && u != v, "matroid: invalid graph edge");
      labels.try_emplace(u, labels.size());
      labels.try_emplace(v, labels.size());
      compact.emplace_back(labels.at(u), labels.at(v));
    }
    return tabulate(edges.size(), budget, [&](Mask s) {
      std::vector<Index> parent(labels.size());
      std::iota(parent.begin(), parent.end(), 0);
      auto root = [&](Index k) {
        while (parent[k] != k)
          k = parent[k];
        return k;
      };
      Index rank = 0;
      for (auto t = s; t; t &= t - 1) {
        auto [u, v] = compact[detail::label(t)];
        auto a = root(u), b = root(v);
        if (a != b) {
          parent[b] = a;
          ++rank;
        }
      }
      return rank;
    });
  }

  Index labels() const { return n_; }
  Mask all() const { return ranks_.size() - 1; }
  Index rank() const { return ranks_.back(); }
  Index dimension() const { return rank() - 1; }
  void check(Mask s) const {
    if (s > all()) throw std::out_of_range("matroid: label outside ground set");
  }
  Index rank(Mask s) const {
    check(s);
    return ranks_[s];
  }
  Mask closure(Mask s) const {
    check(s);
    return closures_[s];
  }
  bool flat(Mask s) const { return closure(s) == s; }
  const Flag& flats() const { return flats_; }
  const Flag& circuits() const { return circuits_; }
  const Flag& bases() const { return bases_; }

  // Contract first, then retain the requested labels in increasing
  // order. Loops created by contraction must be explicitly discarded.
  Matroid minor(Mask contract, Mask keep) const {
    check(contract | keep);
    detail::require(keep && !(closure(contract) & keep), "matroid: empty minor or loop retained");
    return tabulate(detail::count(keep), ranks_.size(), [&](Mask s) {
      auto full = contract;
      for (auto t = keep; t; t &= t - 1, s >>= 1)
        if (s & 1) full |= detail::low(t);
      return rank(full) - rank(contract);
    });
  }

  // Coefficients of chi(t) in increasing powers, with matroid rank
  // as degree even if an arrangement used a larger ambient space.
  std::vector<Z> characteristic() const {
    std::vector<Z> result(rank() + 1);
    for (Mask s = 0; s <= all(); ++s)
      result[rank() - rank(s)] += detail::count(s) % 2 ? -1 : 1;
    return result;
  }
  // mu^k = (-1)^k [t^(r-1-k)] chi(t)/(t-1).
  std::vector<Z> reduced_numbers() const {
    auto chi = characteristic();
    std::vector<Z> mu;
    Z running = 0;
    for (Index j = 0; j < rank(); ++j) {
      running += chi[rank() - j];
      mu.push_back(j % 2 ? -running : running);
    }
    return mu;
  }
};
} // namespace morphe::algebra::tropical
