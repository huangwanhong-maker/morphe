// Positive rank-one updates of a fixed constrained energy. The
// rank-changing case uses the free interior directions explicitly.
// See persistent_sheaf.md for the two identities and their derivations.
#pragma once
#include <morphe/topology/sheaf_energy.hpp>

namespace morphe::topology::sheaf_persistence {

struct Increment {
  bool removes_ambiguity;
  Matrix response; // one row, old reading as a function of boundary data
  Q coefficient;   // change in form = coefficient * response^T response
};

class Measurements {
  Matrix k_, g_, r_;
  Shorting reduction_;
  Matrix free_, green_;
  static Matrix covariance(const Matrix& basis, const Matrix& form) {
    return basis * detail::gram(basis, form).inverse() * basis.transpose();
  }

public:
  Measurements(Matrix k, Matrix g, Matrix r)
      : k_(std::move(k)), g_(std::move(g)), r_(std::move(r)), reduction_(shorten(k_, g_, r_)) {
    auto interior = detail::kernel(r_);
    free_ = covariance(reduction_.ambiguity, g_);
    auto resolved = detail::image(interior - free_ * g_ * interior);
    green_ = covariance(resolved, k_);
  }
  const Matrix& energy() const { return k_; }
  const Shorting& reduction() const { return reduction_; }
  // Maps a covector to the displacement with zero boundary and no
  // free component. Loads along the free directions are projected out.
  const Matrix& compliance() const { return green_; }
  const Matrix& free_covariance() const { return free_; }

  // Add weight*(row*x)^2 in quadratic field-operation cost.
  Increment add(const Matrix& row, const Q& weight) {
    detail::shape(row, 1, k_.rows);
    detail::require(weight > Q(0), "sheaf persistence: use positive measurement weight");
    auto u = row.transpose();
    auto response = row * reduction_.extension;
    auto w = free_ * u, v = green_ * u;
    auto omega = (row * w)(0, 0), c = (row * v)(0, 0);
    auto updated = k_ + weight * (u * row);
    if (!omega.is_zero()) {
      // There is a free displacement z with row*z=1. For every
      // boundary request the new penalty can be made exactly zero.
      auto z = (Q(1) / omega) * w;
      auto& basis = reduction_.ambiguity;
      auto value = row * basis;
      Index pivot = 0;
      while (pivot < basis.cols && value(0, pivot).is_zero())
        ++pivot;
      if (pivot == basis.cols) throw std::logic_error("sheaf persistence: missing free pivot");
      Matrix remaining(basis.rows, basis.cols - 1);
      for (Index j = 0; j < basis.cols; ++j)
        if (j != pivot) {
          auto ratio = value(0, j) / value(0, pivot);
          for (Index i = 0; i < basis.rows; ++i)
            remaining(i, j - (j > pivot)) = basis(i, j) - ratio * basis(i, pivot);
        }
      auto zz = z * z.transpose();
      auto compliance = green_ - z * v.transpose() - v * z.transpose() + (c + Q(1) / weight) * zz;
      reduction_.extension = reduction_.extension - z * response;
      basis = std::move(remaining);
      green_ = std::move(compliance);
      free_ = free_ - omega * zz;
      k_ = std::move(updated);
      return {true, std::move(response), 0};
    }
    // The resolved interior is unchanged. Apply the positive
    // Sherman-Morrison update on that subspace.
    Q alpha = weight / (Q(1) + weight * c);
    reduction_.form = reduction_.form + alpha * (response.transpose() * response);
    reduction_.extension = reduction_.extension - alpha * (v * response);
    green_ = green_ - alpha * (v * v.transpose());
    k_ = std::move(updated);
    return {false, std::move(response), alpha};
  }
  // Cubic audit of the retained response and interior inverse.
  bool verify() const {
    if (!sheaf_persistence::verify(k_, g_, r_, reduction_)) return false;
    auto interior = detail::kernel(r_);
    return free_ == covariance(reduction_.ambiguity, g_) && green_ == green_.transpose() && (r_ * green_).is_zero() &&
           (free_ * g_ * green_).is_zero() && green_ * k_ * interior == interior - free_ * g_ * interior;
  }
};
} // namespace morphe::topology::sheaf_persistence
