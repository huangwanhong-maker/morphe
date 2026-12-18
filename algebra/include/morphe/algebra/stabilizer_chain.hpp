// Deterministic Schreier-Sims on left permutations. Points are zero based.
// The existing permutation_group interface enumerates the full group table.
// This interface stores only a base, strong generators and orbit representatives.
#pragma once
#include "finite_group.hpp"
#include <morphe/arithmetic/integer.hpp>
#include <limits>
#include <optional>
#include <set>

namespace morphe::algebra {
class StabilizerChain {
  using Z = arithmetic::Integer;
  using Point = uint32_t;
  using Generators = std::vector<Permutation>;
  struct Level {
    Point point;
    std::vector<size_t> generators;
    std::vector<Point> orbit;
    std::map<Point, size_t> rank;
    Generators reps, inverse;
  };
  Permutation id_, base_;
  Generators strong_;
  std::vector<Level> levels_;
  Z order_{1};

  static Permutation compose(const Permutation& p, const Permutation& q) {
    auto r = q;
    for (auto& x : r)
      x = p[x];
    return r;
  }
  static Permutation inverse(const Permutation& p) {
    auto r = p;
    for (size_t i = 0; i < p.size(); i++)
      r[p[i]] = static_cast<Point>(i);
    return r;
  }
  void validate(const Permutation& p) const {
    if (p.size() != id_.size()) throw std::invalid_argument("permutation degree");
    std::vector<bool> seen(p.size());
    for (auto x : p) {
      if (x >= p.size() || seen[x]) throw std::invalid_argument("images must be bijective");
      seen[x] = true;
    }
  }
  void build_levels() {
    levels_.clear();
    order_ = 1;
    std::vector<size_t> active(strong_.size());
    std::iota(active.begin(), active.end(), size_t{0});
    for (auto point : base_) {
      if (active.empty()) break;
      Level l{point, active, {point}, {{point, 0}}, {id_}, {id_}};
      for (size_t k = 0; k < l.orbit.size(); k++)
        for (auto j : active) {
          auto& g = strong_[j];
          auto y = g[l.orbit[k]];
          if (l.rank.contains(y)) continue;
          l.rank.emplace(y, l.orbit.size());
          l.orbit.push_back(y);
          l.reps.push_back(compose(g, l.reps[k]));
          l.inverse.push_back(inverse(l.reps.back()));
        }
      order_ *= Z(l.orbit.size());
      levels_.push_back(std::move(l));
      std::erase_if(active, [&](size_t i) { return strong_[i][point] != point; });
    }
  }
  // Peel off one left transversal at a time. A nonidentity residue
  // witnesses a missing orbit point at its first unsuccessful level.
  Permutation sift(Permutation p, size_t start) const {
    for (size_t j = start; j < levels_.size(); j++) {
      const auto& l = levels_[j];
      auto i = l.rank.find(p[l.point]);
      if (i == l.rank.end()) break;
      if (i->second) p = compose(l.inverse[i->second], p);
    }
    return p;
  }
  std::optional<Permutation> missing() const {
    for (size_t j = levels_.size(); j-- > 0;) {
      const auto& l = levels_[j];
      for (size_t k = 0; k < l.orbit.size(); k++)
        for (auto i : l.generators) {
          auto& g = strong_[i];
          auto r = l.rank.at(g[l.orbit[k]]);
          auto schreier = compose(l.inverse[r], compose(g, l.reps[k]));
          auto p = sift(std::move(schreier), j + 1);
          if (p != id_) return p;
        }
    }
    return {};
  }

public:
  // A partial base is completed by the remaining points in increasing order.
  StabilizerChain(size_t degree, const Generators& generators, Permutation prefix = {}) {
    if (degree > std::numeric_limits<Point>::max()) throw std::length_error("permutation degree");
    id_.resize(degree);
    std::iota(id_.begin(), id_.end(), Point{0});
    std::vector<bool> used(degree);
    for (auto x : prefix) {
      if (x >= degree || used[x]) throw std::invalid_argument("invalid base prefix");
      used[x] = true;
    }
    base_ = std::move(prefix);
    for (auto x : id_)
      if (!used[x]) base_.push_back(x);
    std::set<Permutation> seen{id_};
    for (auto& g : generators) {
      validate(g);
      if (seen.insert(g).second) strong_.push_back(g);
    }
    for (;;) {
      build_levels();
      auto p = missing();
      if (!p) break;
      strong_.push_back(std::move(*p));
    }
  }
  const Z& order() const { return order_; }
  const Permutation& base() const { return base_; }
  const Generators& strong_generators() const { return strong_; }
  bool contains(const Permutation& p) const {
    validate(p);
    return sift(p, 0) == id_;
  }
  std::vector<Permutation> point_orbits() const {
    std::vector<bool> seen(id_.size());
    Generators parts;
    for (auto x : id_)
      if (!seen[x]) {
        Permutation part{x};
        seen[x] = true;
        for (size_t k = 0; k < part.size(); k++)
          for (auto& g : strong_) {
            auto y = g[part[k]];
            if (!seen[y]) {
              seen[y] = true;
              part.push_back(y);
            }
          }
        parts.push_back(std::move(part));
      }
    return parts;
  }
  // Pointwise stabilizer of the specified points in their given order.
  StabilizerChain stabilizer(const Permutation& fixed) const {
    StabilizerChain reordered(id_.size(), strong_, fixed);
    Generators subset;
    if (fixed.size() < reordered.levels_.size())
      for (auto i : reordered.levels_[fixed.size()].generators)
        subset.push_back(reordered.strong_[i]);
    return StabilizerChain(id_.size(), subset);
  }
  std::optional<Generators> factors(Permutation p) const {
    validate(p);
    Generators out;
    for (const auto& l : levels_) {
      auto i = l.rank.find(p[l.point]);
      if (i == l.rank.end()) return {};
      out.push_back(l.reps[i->second]);
      p = compose(l.inverse[i->second], p);
    }
    return p == id_ ? std::optional<Generators>{std::move(out)} : std::nullopt;
  }
  // Index in mixed-radix traversal order. The first orbit varies fastest.
  std::optional<Z> index_of(Permutation p) const {
    validate(p);
    Z multiplier = 1, index = 0;
    for (auto& l : levels_) {
      auto i = l.rank.find(p[l.point]);
      if (i == l.rank.end()) return {};
      index += multiplier * Z(i->second);
      multiplier *= Z(l.orbit.size());
      p = compose(l.inverse[i->second], p);
    }
    if (p != id_) return {};
    return index;
  }
  Permutation element(Z index) const {
    if (index < 0 || index >= order_) throw std::out_of_range("group index");
    auto p = id_;
    for (const auto& l : levels_) {
      auto size = Z(l.orbit.size());
      auto i = (index % size).to_int64();
      p = compose(p, l.reps[i]);
      index /= size;
    }
    return p;
  }
};
} // namespace morphe::algebra
