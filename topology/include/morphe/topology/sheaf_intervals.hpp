// Rational cohomology along a tower of restrictions. Arrow i sends
// stage i+1 to stage i. Interval supports are [begin,end) in input order.
#pragma once

#include <morphe/topology/persistent_sheaf.hpp>

namespace morphe::topology::sheaf_persistence {
struct Tower {
  std::vector<Complex> stages;
  std::vector<Map> restrictions;
};

inline void validate(const Tower& t) {
  detail::require(!t.stages.empty() && t.restrictions.size() == t.stages.size() - 1,
                  "sheaf persistence: missing stage or restriction");
  if (t.stages.size() == 1) validate(t.stages.front());
  for (Index i = 0; i < t.restrictions.size(); ++i)
    validate(t.stages[i + 1], t.stages[i], t.restrictions[i]);
}

// Keep the original order within each degree. A cell appears together
// with all its stalk coordinates. A signed zero map still names a face.
struct Births {
  Indices vertex, edge, face;
};

namespace detail {
inline Matrix select(Index n, const Indices& keep) {
  Matrix r(keep.size(), n);
  for (Index i = 0; i < keep.size(); ++i)
    r(i, keep[i]) = 1;
  return r;
}
} // namespace detail

inline Tower filtration(const CellularSheaf& f, const Births& births, Index count, Matrices metric = {}) {
  using detail::require;
  auto full = complex(f, std::move(metric));
  require(count && births.vertex.size() == f.vertex_dims.size() && births.edge.size() == f.edges.size() &&
              births.face.size() == f.faces.size(),
          "sheaf persistence: birth array length or stage count");
  std::vector<Indices> age(3);
  auto append = [&](Index q, Index index, Index n) {
    require(index < count, "sheaf persistence: birth after final stage");
    age[q].insert(age[q].end(), n, index);
  };
  for (Index i = 0; i < f.vertex_dims.size(); ++i)
    append(0, births.vertex[i], f.vertex_dims[i]);
  for (Index i = 0; i < f.edges.size(); ++i) {
    auto& e = f.edges[i];
    auto b = births.edge[i];
    require(b >= births.vertex[e.head] && b >= births.vertex[e.tail], "sheaf persistence: edge precedes endpoint");
    append(1, b, e.stalk_dim);
  }
  for (Index i = 0; i < f.faces.size(); ++i) {
    auto& face = f.faces[i];
    auto b = births.face[i];
    for (auto& entry : face.edge_maps)
      require(b >= births.edge[entry.first], "sheaf persistence: face precedes edge");
    append(2, b, face.stalk_dim);
  }
  Tower out;
  Matrices previous;
  for (Index t = 0; t < count; ++t) {
    Matrices current;
    Complex a;
    Map restriction;
    for (Index q = 0; q < 3; ++q) {
      Indices keep;
      for (Index i = 0; i < age[q].size(); ++i)
        if (age[q][i] <= t) keep.push_back(i);
      auto r = detail::select(age[q].size(), keep);
      a.metric.push_back(r * full.metric[q] * r.transpose());
      if (q) a.differential.push_back(r * full.differential[q - 1] * current.back().transpose());
      if (t) restriction.push_back(previous[q] * r.transpose());
      current.push_back(std::move(r));
    }
    previous = std::move(current);
    out.stages.push_back(std::move(a));
    if (t) out.restrictions.push_back(std::move(restriction));
  }
  validate(out);
  return out;
}

inline Map restrict_to(const Tower& tower, Index earlier, Index later) {
  validate(tower);
  detail::require(earlier <= later && later < tower.stages.size(), "sheaf persistence: invalid stage pair");
  Map f;
  for (auto& g : tower.stages[later].metric)
    f.push_back(Matrix::identity(g.rows));
  for (Index i = later; i > earlier; --i)
    for (Index q = 0; q < f.size(); ++q)
      f[q] = tower.restrictions[i - 1][q] * f[q];
  return f;
}

inline Laplacian laplacian(const Tower& tower, Index earlier, Index later, Index q) {
  auto f = restrict_to(tower, earlier, later);
  return laplacian(tower.stages[later], tower.stages[earlier], f, q);
}

struct Interval {
  Index begin, end;
  Matrices coordinates; // one column at each supported stage in increasing order
  bool contains(Index i) const { return begin <= i && i < end; }
  const Matrix& at(Index i) const {
    if (!contains(i)) throw std::out_of_range("sheaf persistence: outside interval");
    return coordinates.at(i - begin);
  }
};
struct Barcode {
  Index degree;
  std::vector<Cohomology> spaces;
  Matrices arrows, primitives; // restriction H_{i+1}=H_i arrows[i]+d_i primitives[i]
  std::vector<Indices> ranks;  // [earlier][later], zero below the diagonal
  std::vector<Interval> intervals;

  Matrix representative(Index bar, Index stage) const { return spaces.at(stage).harmonic * intervals.at(bar).at(stage); }
  // If the interval starts here, this witnesses that the restricted
  // cocycle is exact. Otherwise it corrects to the earlier representative.
  Matrix correction(Index bar, Index stage) const {
    detail::require(stage > 0, "sheaf persistence: no preceding stage");
    return primitives.at(stage - 1) * intervals.at(bar).at(stage);
  }
};

namespace detail {
// Process in the direction of the arrows. When an older image cancels
// part of a younger one, subtract that multiple from the younger history
// on every stage where it already exists. Merely reducing the current
// matrix would lose commutativity of the representatives.
inline std::vector<Interval> decompose(const Barcode& b) {
  std::vector<Interval> bars;
  Indices active;
  for (Index end = b.spaces.size(); end > 0; --end) {
    Index i = end - 1, n = b.spaces[i].dimension();
    Indices next, pivots;
    std::vector<bool> used(n);
    for (auto id : active) {
      auto& bar = bars[id];
      auto x = b.arrows[i] * bar.coordinates.front();
      for (Index k = 0; k < pivots.size(); ++k) {
        auto r = pivots[k];
        if (x(r, 0).is_zero()) continue;
        const auto& older = bars[next[k]];
        auto scale = x(r, 0) / older.at(i)(r, 0);
        x = x - scale * older.at(i);
        for (Index j = bar.begin; j < bar.end; ++j) {
          auto& y = bar.coordinates[j - bar.begin];
          y = y - scale * older.at(j);
        }
      }
      Index r = 0;
      while (r < n && x(r, 0).is_zero())
        ++r;
      if (r == n) continue;
      bar.begin = i;
      bar.coordinates.insert(bar.coordinates.begin(), std::move(x));
      pivots.push_back(r);
      used[r] = true;
      next.push_back(id);
    }
    for (Index j = 0; j < n; ++j)
      if (!used[j]) {
        Matrix x(n, 1);
        x(j, 0) = 1;
        next.push_back(bars.size());
        bars.push_back({i, end, {std::move(x)}});
      }
    active = std::move(next);
  }
  return bars;
}
} // namespace detail

inline Barcode barcode(const Tower& t, Index q) {
  validate(t);
  Index n = t.stages.size();
  Barcode out{q, {}, {}, {}, std::vector<Indices>(n, Indices(n)), {}};
  for (auto& stage : t.stages)
    out.spaces.push_back(detail::classes(stage, q));
  for (Index i = 0; i + 1 < n; ++i) {
    auto& a = out.spaces[i];
    auto restricted = t.restrictions[i].at(q) * out.spaces[i + 1].harmonic;
    auto m = a.coordinates * restricted;
    auto d = t.stages[i].incoming(q);
    auto p = detail::section(d, t.stages[i].metric[q]) * (restricted - a.harmonic * m);
    out.arrows.push_back(std::move(m));
    out.primitives.push_back(std::move(p));
  }
  for (Index i = 0; i < n; ++i) {
    auto product = Matrix::identity(out.spaces[i].dimension());
    for (Index j = i; j < n; ++j) {
      if (j > i) product = product * out.arrows[j - 1];
      out.ranks[i][j] = product.rank();
    }
  }
  out.intervals = detail::decompose(out);
  return out;
}

inline bool verify(const Tower& t, const Barcode& b) {
  validate(t);
  auto n = t.stages.size(), q = b.degree;
  if (q >= t.stages.front().metric.size() || b.spaces.size() != n || b.arrows.size() != n - 1 ||
      b.primitives.size() != n - 1 || b.ranks.size() != n)
    return false;
  try {
    for (auto& v : b.intervals)
      if (v.begin >= v.end || v.end > n || v.end - v.begin != v.coordinates.size()) return false;
    for (Index i = 0; i < n; ++i) {
      if (b.ranks[i].size() != n) return false;
      auto& a = t.stages[i];
      auto& h = b.spaces[i];
      auto d = a.incoming(q), e = a.outgoing(q);
      auto& g = a.metric[q];
      Index k = g.rows - e.rank() - d.rank();
      detail::shape(h.harmonic, g.rows, k);
      if (h.harmonic.rank() != k || !(e * h.harmonic).is_zero() || !(d.transpose() * g * h.harmonic).is_zero() ||
          h.coordinates != detail::dual(h.harmonic, g))
        return false;
      if (i) {
        auto& previous = b.spaces[i - 1];
        auto lower = t.stages[i - 1].incoming(q);
        detail::shape(b.arrows[i - 1], previous.dimension(), k);
        detail::shape(b.primitives[i - 1], lower.cols, k);
        if (t.restrictions[i - 1][q] * h.harmonic != previous.harmonic * b.arrows[i - 1] + lower * b.primitives[i - 1])
          return false;
      }
      Matrix basis(k, k);
      Index j = 0;
      Indices ranks(n);
      for (auto& bar : b.intervals)
        if (bar.contains(i)) {
          if (j >= k) return false;
          auto& x = bar.at(i);
          detail::shape(x, k, 1);
          for (Index r = 0; r < k; ++r)
            basis(r, j) = x(r, 0);
          ++j;
          if (i) {
            auto y = b.arrows[i - 1] * x;
            if (i == bar.begin ? !y.is_zero() : y != bar.at(i - 1)) return false;
          }
          for (Index u = i; u < bar.end; ++u)
            ++ranks[u];
        }
      if (j != k || basis.rank() != k || ranks != b.ranks[i]) return false;
    }
    return true;
  } catch (const std::invalid_argument&) {
    return false;
  } catch (const std::length_error&) {
    return false;
  }
}
} // namespace morphe::topology::sheaf_persistence
