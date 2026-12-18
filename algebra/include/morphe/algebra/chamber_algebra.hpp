// Exact Varchenko-Gelfand filtration, deformation and signed symmetries
// of a real arrangement. See arrangements.md.
#pragma once

#include "arrangement.hpp"

#include <algorithm>
#include <cstddef>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace morphe::algebra::arrangements {

class ChamberAlgebra {
  Arrangement a_;
  std::vector<Signs> chambers_;
  std::vector<Mask> basis_;
  Matrix eval_, inverse_;

  void check(std::span<const Q> v) const {
    if (v.size() != basis_.size()) throw std::invalid_argument("chamber algebra: wrong vector length");
  }
  Vector apply(const Matrix& map, std::span<const Q> v) const {
    check(v);
    Vector out(v.size());
    for (std::size_t i = 0; i < out.size(); i++)
      for (std::size_t j = 0; j < v.size(); j++)
        if (!map(i, j).is_zero() && !v[j].is_zero()) out[i] += map(i, j) * v[j];
    return out;
  }
  // Evaluate each homogeneous block in the filtered basis separately.
  Matrix slices(std::span<const Q> v) const {
    Matrix out(a_.rank() + 1, v.size());
    for (std::size_t j = 0; j < v.size(); j++)
      if (!v[j].is_zero()) {
        const auto k = detail::count(basis_[j]);
        for (std::size_t c = 0; c < v.size(); c++)
          if (!eval_(c, j).is_zero()) out(k, c) += v[j];
      }
    return out;
  }

public:
  // Coordinates are ordered by grade, then by increasing NBC mask.
  // Values are ordered by the positive masks of the chambers.
  explicit ChamberAlgebra(Arrangement a, std::size_t entry_budget = 1048576, std::size_t face_budget = 100000)
      : a_(std::move(a)) {
    for (std::size_t k = 0; k <= a_.rank(); ++k)
      basis_.insert(basis_.end(), a_.basis(k).begin(), a_.basis(k).end());
    const auto n = basis_.size();
    detail::dense(n, 2 * n, entry_budget);
    chambers_ = Fan(a_, face_budget).chambers();
    if (chambers_.size() != n) throw std::logic_error("chamber algebra: inconsistent chamber count");
    eval_ = Matrix(n, n);
    for (std::size_t i = 0; i < n; i++)
      for (std::size_t j = 0; j < n; j++)
        if (detail::subset(basis_[j], chambers_[i].positive)) eval_(i, j) = 1;
    inverse_ = eval_.inverse();
  }
  const Arrangement& geometry() const { return a_; }
  const std::vector<Signs>& chambers() const { return chambers_; }
  const std::vector<Mask>& basis() const { return basis_; }
  const Matrix& evaluation() const { return eval_; }
  Vector values(std::span<const Q> coordinates) const { return apply(eval_, coordinates); }
  Vector interpolate(std::span<const Q> values) const { return apply(inverse_, values); }

  // Indicator of chambers meeting all specified signs. Here a zero
  // denotes an unspecified sign, even when the pattern is not a face.
  Vector indicator(Signs pattern) const {
    a_.check(pattern.support());
    if (pattern.positive & pattern.negative) throw std::invalid_argument("chamber algebra: conflicting signs at a label");
    Vector v(basis_.size());
    for (std::size_t i = 0; i < v.size(); i++)
      if (pattern.below(chambers_[i])) v[i] = 1;
    return interpolate(v);
  }

  // Rees product. t=1 gives pointwise multiplication in chamber values.
  // t=0 retains only the top degree of every pair of homogeneous inputs.
  Vector product(std::span<const Q> x, std::span<const Q> y, Q t = 1) const {
    check(x);
    check(y);
    const auto n = basis_.size(), r = a_.rank();
    if (t == Q(1)) {
      auto v = values(x);
      const auto w = values(y);
      for (std::size_t i = 0; i < n; i++)
        v[i] *= w[i];
      return interpolate(v);
    }
    const auto a = slices(x), b = slices(y);
    Vector out(n), power(2 * r + 1, 1);
    for (std::size_t k = 1; k < power.size(); k++)
      power[k] = power[k - 1] * t;
    for (std::size_t k = 0; k <= 2 * r; ++k) {
      if (t.is_zero() && k > r) break;
      Vector v(n);
      for (std::size_t i = k > r ? k - r : 0; i <= std::min(k, r); i++)
        for (std::size_t c = 0; c < n; c++)
          if (!a(i, c).is_zero() && !b(k - i, c).is_zero()) v[c] += a(i, c) * b(k - i, c);
      const auto h = interpolate(v);
      for (std::size_t j = 0; j < n; j++)
        if (!h[j].is_zero()) {
          const auto degree = detail::count(basis_[j]);
          if (degree > k) throw std::logic_error("chamber algebra: degree filtration violated");
          out[j] += power[k - degree] * h[j];
        }
    }
    return out;
  }

  // Substitute h_i -> h_image[i] or 1-h_image[i] when bit i of negate
  // is set. Return the associated graded action in the NBC basis.
  Matrix graded_action(std::span<const std::size_t> image, Mask negate, std::size_t k) const {
    a_.check(negate);
    if (image.size() != a_.labels()) throw std::invalid_argument("chamber algebra: wrong label count");
    Mask seen = 0;
    for (auto j : image) {
      if (j >= a_.labels() || (seen & detail::bit(j)))
        throw std::invalid_argument("chamber algebra: expected permutation");
      seen |= detail::bit(j);
    }
    const auto& grade = a_.basis(k);
    Matrix out(grade.size(), grade.size());
    std::size_t offset = 0;
    while (offset < basis_.size() && detail::count(basis_[offset]) < k)
      ++offset;
    for (std::size_t c = 0; c < chambers_.size(); ++c) {
      Mask positive = negate;
      for (std::size_t i = 0; i < image.size(); i++)
        if (chambers_[c].positive & detail::bit(image[i])) positive ^= detail::bit(i);
      const Signs pulled{positive, a_.all() ^ positive};
      if (!std::binary_search(chambers_.begin(), chambers_.end(), pulled))
        throw std::domain_error("chamber algebra: signed permutation breaks chamber set");
      for (std::size_t j = 0; j < grade.size(); ++j)
        if (detail::subset(grade[j], positive))
          for (std::size_t i = 0; i < grade.size(); ++i)
            out(i, j) += inverse_(offset + i, c);
    }
    return out;
  }
};

} // namespace morphe::algebra::arrangements
