// Finite filtrations of free integral chains, in original cell coordinates.
// All filtration calculations use prefix numbers 0..length(). Prefix zero
// is empty. Keep the event grid explicit when comparing spectral sequences.
#pragma once

#include <morphe/algebra/chain_maps.hpp>
#include <morphe/topology/persistence.hpp>

#include <algorithm>
#include <cstddef>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

namespace morphe::topology::integral {
using Index = std::size_t;
using Stages = std::vector<Index>;
using Grades = std::vector<Stages>;
using algebra::ChainComplex;
using algebra::Matrix;
using algebra::modules::AbelianGroup;
using algebra::modules::Homomorphism;
using algebra::modules::Submodule;
using arithmetic::Integer;
using Presentation = algebra::chain_maps::Homology;

namespace detail {
inline bool shape(const Matrix& a, Index rows, Index cols) {
  return a.rows == rows && a.cols == cols && (!cols || rows <= a.a.max_size() / cols) && a.a.size() == rows * cols;
}
inline Matrix columns(const Matrix& a, Index start, Index n) {
  if (start > a.cols || n > a.cols - start) throw std::invalid_argument("invalid column slice");
  Matrix m(a.rows, n);
  for (Index i = 0; i < a.rows; ++i)
    for (Index j = 0; j < n; ++j)
      m(i, j) = a(i, j + start);
  return m;
}
inline Matrix join(const Matrix& a, const Matrix& b) {
  if (a.rows != b.rows) throw std::invalid_argument("incompatible ambient spaces");
  Matrix c(a.rows, a.cols + b.cols);
  for (Index i = 0; i < a.rows; ++i) {
    for (Index j = 0; j < a.cols; ++j)
      c(i, j) = a(i, j);
    for (Index j = 0; j < b.cols; ++j)
      c(i, j + a.cols) = b(i, j);
  }
  return c;
}
inline Matrix add(Matrix a, const Matrix& b) {
  if (!shape(b, a.rows, a.cols)) throw std::invalid_argument("incompatible dimensions");
  for (Index i = 0; i < a.a.size(); ++i)
    a.a[i] += b.a[i];
  return a;
}
inline Matrix scaled(Matrix a, const Integer& d) {
  for (auto& x : a.a)
    x *= d;
  return a;
}
inline Matrix coefficients(const Matrix& basis, const Matrix& v) {
  auto r = Submodule(basis).reduce(v);
  if (!r.exact()) throw std::logic_error("lost integral submodule inclusion");
  return std::move(r.coefficients);
}
inline Presentation quotient(Matrix basis, const Matrix& denominator) {
  auto relations = coefficients(basis, denominator);
  return {std::move(basis), AbelianGroup(std::move(relations))};
}

inline Grades cw_grades(const CWComplex& x, const Filtration& f) {
  if (f.vertex.size() != x.vertices || f.edge.size() != x.edges.size() || f.face.size() != x.faces.size() ||
      f.higher.size() != (x.dimension() >= 3 ? x.dimension() - 2 : 0))
    throw std::invalid_argument("cell grades do not fit the complex");
  Grades grades;
  for (Index k = 0; k <= x.dimension(); ++k) {
    if (k >= 3 && f.higher[k - 3].size() != x.cells(k)) throw std::invalid_argument("missing higher grades");
    grades.emplace_back();
    for (Index i = 0; i < x.cells(k); ++i)
      grades.back().push_back(f.stage(k, i));
  }
  // Even loops, empty face words and cancelling attaching steps carry
  // incidence data that an abelianized boundary cannot detect.
  for (Index i = 0; i < x.edges.size(); ++i)
    for (auto v : x.edges[i])
      if (v >= x.vertices || f.vertex[v] > f.edge[i])
        throw std::invalid_argument("edge precedes an endpoint or has an invalid endpoint");
  for (Index j = 0; j < x.faces.size(); ++j) {
    auto v = x.faces[j].base;
    if (v >= x.vertices || f.vertex[v] > f.face[j]) throw std::invalid_argument("face has no active base vertex");
    for (auto step : x.faces[j].boundary)
      if (step.edge >= x.edges.size() || f.edge[step.edge] > f.face[j])
        throw std::invalid_argument("face uses an absent edge");
  }
  for (Index k = 3; k <= x.dimension(); ++k)
    for (Index j = 0; j < x.cells(k); ++j)
      for (auto e : x.higher[k - 3][j])
        if (e.index >= x.cells(k - 1) || e.value.is_zero() || f.stage(k - 1, e.index) > f.stage(k, j))
          throw std::invalid_argument("invalid or late higher incidence");
  return grades;
}
} // namespace detail

class FilteredChains {
  ChainComplex chains_;
  Grades prefixes_;
  Stages events_;

  void check() {
    if (chains_.n.empty() || chains_.n.size() != prefixes_.size() || chains_.boundary.size() != prefixes_.size())
      throw std::invalid_argument("expected chain groups, boundaries and grades including degree zero");
    for (Index k = 0; k < chains_.n.size(); ++k) {
      if (chains_.n[k] > 384) throw std::length_error("dense integral chain width exceeds 384");
      if (chains_.n[k] != prefixes_[k].size()) throw std::invalid_argument("one grade per basis element required");
      if (!k) continue;
      const auto& d = chains_.boundary[k];
      if (d.cols() != chains_.n[k] || d.rows != chains_.n[k - 1]) throw std::invalid_argument("boundary has wrong shape");
      for (Index j = 0; j < d.cols(); ++j) {
        const auto& col = d.columns[j];
        for (Index i = 0; i < col.size(); ++i) {
          auto row = col[i].index;
          if (row >= d.rows || col[i].value.is_zero() || (i && col[i - 1].index >= row))
            throw std::invalid_argument("expected canonical sparse boundary");
          if (prefixes_[k - 1][row] > prefixes_[k][j]) throw std::invalid_argument("boundary raises filtration");
        }
      }
    }
    chains_.validate();
    if (events_.empty()) {
      for (const auto& degree : prefixes_)
        events_.insert(events_.end(), degree.begin(), degree.end());
      std::sort(events_.begin(), events_.end());
      events_.erase(std::unique(events_.begin(), events_.end()), events_.end());
    } else if (!std::is_sorted(events_.begin(), events_.end()) ||
               std::adjacent_find(events_.begin(), events_.end()) != events_.end())
      throw std::invalid_argument("event labels must increase strictly");
    if (events_.size() > 256) throw std::length_error("integral filtration exceeds 256 events");
    for (auto& degree : prefixes_)
      for (auto& label : degree) {
        auto p = prefix(label);
        if (!p || events_[p - 1] != label) throw std::invalid_argument("grid omits cell birth");
        label = p;
      }
  }

public:
  FilteredChains(ChainComplex c, Grades grades, Stages events = {})
      : chains_(std::move(c)), prefixes_(std::move(grades)), events_(std::move(events)) {
    check();
  }
  FilteredChains(const CWComplex& x, const Filtration& f, Stages events = {})
      : prefixes_(detail::cw_grades(x, f)), events_(std::move(events)) {
    x.validate();
    chains_ = x.chain_complex();
    check();
  }

  Index length() const { return events_.size(); }
  const Stages& events() const { return events_; }
  Index prefix(Index label) const {
    return static_cast<Index>(std::upper_bound(events_.begin(), events_.end(), label) - events_.begin());
  }
  Index enters(Index k, Index cell) const { return prefixes_.at(k).at(cell); }
  const ChainComplex& chains() const { return chains_; }
  Index dimension() const { return chains_.dimension(); }
  Index width(Index k) const { return k < chains_.n.size() ? chains_.n[k] : 0; }
  Matrix boundary(Index k) const {
    if (!k) return Matrix(0, width(0));
    if (k > dimension()) return Matrix(width(k - 1), 0);
    return chains_.boundary[k].dense();
  }
  Matrix basis(Index k, Index p) const {
    if (p > length()) throw std::out_of_range("prefix exceeds filtration");
    if (!width(k)) return Matrix(0, 0);
    const auto& birth = prefixes_[k];
    Matrix result(width(k), std::count_if(birth.begin(), birth.end(), [&](auto t) { return t <= p; }));
    for (Index i = 0, j = 0; i < birth.size(); ++i)
      if (birth[i] <= p) result(i, j++) = 1;
    return result;
  }
  bool contains(Index k, Index p, const Matrix& chain) const {
    if (p > length() || !detail::shape(chain, width(k), 1)) return false;
    for (Index i = 0; i < width(k); ++i)
      if (prefixes_[k][i] > p && !chain(i, 0).is_zero()) return false;
    return true;
  }

  // Basis for {z in F_p C_k : dz in F_q C_(k-1)}.
  // Remove rows already in F_q before taking the integral kernel.
  Matrix cycles(Index k, Index p, Index q = 0) const {
    if (q > length()) throw std::out_of_range("boundary prefix exceeds filtration");
    auto active = basis(k, p);
    if (!k || q >= p || !width(k - 1)) return active;
    auto d = boundary(k) * active;
    for (Index i = 0; i < d.rows; ++i)
      if (prefixes_[k - 1][i] <= q)
        for (Index j = 0; j < d.cols; ++j)
          d(i, j) = 0;
    return active * Submodule(d).kernel();
  }
  Presentation homology(Index k, Index p) const {
    if (k > dimension()) throw std::out_of_range("absent chain degree");
    return detail::quotient(cycles(k, p), boundary(k + 1) * basis(k + 1, p));
  }
};
} // namespace morphe::topology::integral
