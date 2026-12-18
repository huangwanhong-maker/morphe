// The max convention for Bergman fans. On each circuit the largest
// weight is attained at least twice. Thus the proper LOWER level sets
// are flats and the primitive rays modulo constants are -1_F.
#pragma once
#include "matroid.hpp"
#include <iterator>

namespace morphe::algebra::tropical {
struct Peak {
  Mask circuit;
  Index element;
  bool operator==(const Peak&) const = default;
};
namespace detail {
inline void weights(const Matroid& m, const Vector& w) {
  require(w.size() == m.labels(), "bergman: expected one weight per label");
}
inline std::map<Q, Mask> levels(const Matroid& m, const Vector& w) {
  weights(m, w);
  std::map<Q, Mask> result;
  for (Index i = 0; i < m.labels(); ++i)
    result[w[i]] |= bit(i);
  return result;
}
inline bool proper_chain(const Matroid& m, const Flag& f) {
  Mask previous = 0;
  for (auto x : f) {
    if (x >= m.all() || x == previous || !subset(previous, x) || !m.flat(x)) return false;
    previous = x;
  }
  return true;
}
inline void speeds(const Matroid& m, const Vector& speed) {
  weights(m, speed);
  for (auto& x : speed)
    require(x.sign() >= 0, "bergman: negative error scale");
}
} // namespace detail

inline std::optional<Peak> violation(const Matroid& m, const Vector& w) {
  detail::weights(m, w);
  for (auto c : m.circuits()) {
    Mask top = 0;
    for (auto t = c; t; t &= t - 1) {
      auto i = detail::label(t);
      if (!top || w[i] > w[detail::label(top)])
        top = detail::low(t);
      else if (w[i] == w[detail::label(top)])
        top |= detail::low(t);
    }
    if (std::has_single_bit(top)) return Peak{c, detail::label(top)};
  }
  return {};
}

struct ConePoint {
  Q translation;
  Flag flats;
  Vector lengths;
};
inline std::optional<ConePoint> locate(const Matroid& m, const Vector& w) {
  auto groups = detail::levels(m, w);
  ConePoint p{groups.rbegin()->first, {}, {}};
  Mask flat = 0;
  for (auto it = groups.begin(); it != groups.end(); ++it) {
    flat |= it->second;
    if (flat == m.all()) break;
    if (!m.flat(flat)) return {};
    p.flats.push_back(flat);
    p.lengths.push_back(std::next(it)->first - it->first);
  }
  return p;
}

inline Vector coordinates(const Matroid& m, const ConePoint& point) {
  detail::require(detail::proper_chain(m, point.flats) && point.lengths.size() == point.flats.size(),
                  "bergman: invalid flag or length count");
  Vector w(m.labels(), point.translation);
  for (Index j = 0; j < point.flats.size(); ++j) {
    auto& x = point.lengths[j];
    detail::require(x.sign() >= 0, "bergman: negative cone coefficient");
    for (auto t = point.flats[j]; t; t &= t - 1)
      w[detail::label(t)] -= x;
  }
  return w;
}

// At an ultrametric the minimum-weight bases define a loopless initial
// matroid. It splits over successive differences of the nested flats.
inline Matroid initial(const Matroid& m, const Vector& w) {
  auto p = locate(m, w);
  detail::require(bool(p), "bergman: initial matroid would have loops");
  Flag chosen;
  for (auto b : m.bases()) {
    bool minimal = true;
    for (auto f : p->flats)
      if (detail::count(b & f) != m.rank(f)) {
        minimal = false;
        break;
      }
    if (minimal) chosen.push_back(b);
  }
  return Matroid::from_bases(m.labels(), chosen, m.all() + 1);
}

// Largest M-ultrametric <= upper. The first threshold at which e enters
// the closure of a lower level set forces its largest possible height.
inline Vector subdominant(const Matroid& m, const Vector& upper) {
  auto groups = detail::levels(m, upper);
  Vector point(m.labels());
  Mask seen = 0;
  for (const auto& [h, labels] : groups) {
    auto next = m.closure(seen | labels);
    for (auto t = next ^ seen; t; t &= t - 1)
      point[detail::label(t)] = h;
    seen = next;
  }
  return point;
}

struct Box {
  Vector greatest; // empty on failure
  std::optional<Peak> obstruction;
  bool feasible() const { return !obstruction.has_value(); }
};

// Feasibility of interval data, with a circuit separating the box
// when the subdominant falls below a lower endpoint.
inline Box intersect_box(const Matroid& m, const Vector& lower, const Vector& upper) {
  detail::weights(m, lower);
  detail::weights(m, upper);
  for (Index i = 0; i < m.labels(); ++i)
    detail::require(lower[i] <= upper[i], "bergman: reversed interval");
  auto p = subdominant(m, upper);
  for (Index i = 0; i < m.labels(); ++i)
    if (p[i] < lower[i]) {
      Mask earlier = 0;
      for (Index j = 0; j < m.labels(); ++j)
        if (upper[j] < lower[i]) earlier |= detail::bit(j);
      for (auto c : m.circuits())
        if ((c & ~earlier) == detail::bit(i)) return {{}, Peak{c, i}};
      throw std::logic_error("bergman: missing box obstruction");
    }
  return {std::move(p), {}};
}

struct Fit {
  std::optional<Q> radius;         // absent if frozen labels conflict at every radius
  Vector point;                    // greatest optimal point when feasible
  std::optional<Peak> obstruction; // active lower bound or frozen conflict
};

// Minimize t subject to |x_i-data_i| <= t*speed_i. A zero speed freezes
// that coordinate. Each offending circuit yields a necessary first
// contact time. Simultaneous contact is sufficient by intersect_box.
inline Fit nearest(const Matroid& m, const Vector& data, const Vector& speed) {
  detail::weights(m, data);
  detail::speeds(m, speed);
  Q radius = 0;
  std::optional<Peak> proof;
  for (auto c : m.circuits()) {
    Index i = detail::label(c);
    for (auto t = c; t; t &= t - 1)
      if (data[detail::label(t)] > data[i]) i = detail::label(t);
    std::optional<Q> contact;
    for (auto t = c ^ detail::bit(i); t; t &= t - 1) {
      auto j = detail::label(t);
      auto sum = speed[i] + speed[j];
      if (data[i] == data[j]) {
        contact = 0;
        break;
      }
      if (sum.is_zero()) continue;
      auto cost = (data[i] - data[j]) / sum;
      if (!contact || cost < *contact) contact = cost;
    }
    if (!contact) return {{}, {}, Peak{c, i}};
    if (*contact > radius) {
      radius = *contact;
      proof = Peak{c, i};
    }
  }
  Vector upper = data;
  for (Index i = 0; i < m.labels(); ++i)
    upper[i] += radius * speed[i];
  return {radius, subdominant(m, upper), proof};
}
inline Fit nearest(const Matroid& m, const Vector& data) { return nearest(m, data, Vector(m.labels(), 1)); }

// Check a feasible optimum and an independent lower witness. This
// accepts *any* optimal point accompanied by a valid peak certificate.
inline bool verify(const Matroid& m, const Vector& data, const Vector& speed, const Fit& fit) {
  detail::weights(m, data);
  detail::speeds(m, speed);
  if (fit.radius) {
    auto t = *fit.radius;
    if (t.sign() < 0 || fit.point.size() != m.labels() || violation(m, fit.point)) return false;
    for (Index i = 0; i < m.labels(); ++i)
      if (fit.point[i] > data[i] + t * speed[i] || fit.point[i] < data[i] - t * speed[i]) return false;
    if (t.is_zero()) return !fit.obstruction;
  } else if (!fit.point.empty())
    return false;
  if (!fit.obstruction) return false;
  auto [c, i] = *fit.obstruction;
  if (i >= m.labels() || !(c & detail::bit(i)) || !std::binary_search(m.circuits().begin(), m.circuits().end(), c))
    return false;
  for (auto t = c ^ detail::bit(i); t; t &= t - 1) {
    auto j = detail::label(t);
    if (data[i] <= data[j]) return false;
    auto sum = speed[i] + speed[j];
    if (!fit.radius ? !sum.is_zero() : data[i] - data[j] < (*fit.radius) * sum) return false;
  }
  return true;
}
} // namespace morphe::algebra::tropical
