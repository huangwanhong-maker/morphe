// Exact minimization of quadratic energies and spectral certificates.
// Schur restrictions follow Gülen, Mémoli, Wan and Wang (2023).
// The constraint matrix below is an arbitrary surjection.
#pragma once
#include <morphe/topology/sheaf_complex.hpp>

namespace morphe::topology::sheaf_persistence {
struct Shorting {
  Matrix extension; // choose minimum metric norm among minimum energy lifts
  Matrix form;      // minimized energy, in boundary coordinates
  Matrix ambiguity; // basis of ker R intersect ker K
};

namespace detail {
inline void energy(const Matrix& k, const Matrix& g) {
  metric(g, g.rows);
  shape(k, g.rows, g.rows);
  require(!algebra::ideals::inertia(k).negative, "sheaf persistence: negative energy");
}
inline Shorting minimize(const Matrix& k, const Matrix& g, const Matrix& r) {
  // First let x=J y+N z describe the fibre R x=y. Project the
  // stationary equations onto independent interior coordinates only.
  auto rt = r.transpose();
  auto lift = rt * (r * rt).inverse();
  auto n = kernel(r);
  auto interior = gram(n, k);
  auto flat = n * kernel(interior);
  auto pivots = interior.echelon();
  auto active = columns(n, pivots);
  lift = lift - active * gram(active, k).inverse() * active.transpose() * k * lift;
  lift = lift - projector(flat, g) * lift;
  auto s = gram(lift, k);
  if (r * lift != identity(r.rows) || k * lift != rt * s)
    throw std::logic_error("sheaf persistence: failed Schur equations");
  return {std::move(lift), std::move(s), std::move(flat)};
}
} // namespace detail

// Minimize x^T K x subject to R x = y for every y. G is used only
// to choose the canonical minimizer when the interior is singular.
inline Shorting shorten(const Matrix& k, const Matrix& g, const Matrix& r) {
  detail::energy(k, g);
  detail::shape(r, r.rows, g.rows);
  detail::require(r.rank() == r.rows, "sheaf persistence: dependent constraints");
  return detail::minimize(k, g, r);
}

// Validity follows from feasibility and stationarity, without using
// the eliminator's choice of pivots. Return false for malformed witnesses.
inline bool verify(const Matrix& k, const Matrix& g, const Matrix& r, const Shorting& witness) {
  try {
    detail::energy(k, g);
    detail::shape(r, r.rows, g.rows);
    auto& [e, s, z] = witness;
    detail::shape(e, g.rows, r.rows);
    detail::shape(s, r.rows, r.rows);
    detail::shape(z, g.rows, z.cols);
    return r * e == Matrix::identity(r.rows) && k * e == r.transpose() * s && (r * z).is_zero() && (k * z).is_zero() &&
           z.rank() == z.cols && z.cols == g.rows - (k + r.transpose() * r).rank() && (z.transpose() * g * e).is_zero();
  } catch (const std::invalid_argument&) {
    return false;
  } catch (const std::length_error&) {
    return false;
  }
}

struct Bracket {
  Q lower, upper; // closed interval, exact iff the endpoints coincide
  bool exact() const { return lower == upper; }
};
struct Count {
  Index below, equal, above;
};

class Spectrum {
  Matrix k_, g_, action_;
  Index nullity_;

public:
  // Generalized symmetric eigenproblem K v=lambda G v.
  Spectrum(Matrix k, Matrix g) : k_(std::move(k)), g_(std::move(g)) {
    detail::energy(k_, g_);
    nullity_ = g_.rows - k_.rank();
    action_ = g_.inverse() * k_;
  }
  const Matrix& form() const { return k_; }
  const Matrix& metric() const { return g_; }
  const Matrix& action() const { return action_; }
  Index nullity() const { return nullity_; }

  // Sylvester inertia of K - t G counts eigenvalues relative to t.
  Count count(const Q& t) const {
    auto x = algebra::ideals::inertia(k_ - t * g_);
    return {x.negative, x.zero, x.positive};
  }
  bool encloses(Index index, const Bracket& b) const {
    if (index >= k_.rows || b.upper < b.lower) return false;
    auto top = count(b.upper);
    return count(b.lower).below <= index && top.below + top.equal > index;
  }
  Bracket bracket(Index index, Index bisections = 32) const {
    if (index >= k_.rows) throw std::out_of_range("sheaf persistence: spectral index");
    if (index < nullity_) return {0, 0};
    Q l = 0, u = action_.trace();
    if (k_.rows - nullity_ == 1) return {u, u};
    for (Index j = 0; j < bisections; ++j) {
      auto m = (l + u) / Q(2);
      auto c = count(m);
      if (index < c.below)
        u = m;
      else if (index >= c.below + c.equal)
        l = m;
      else
        return {m, m};
    }
    return {l, u};
  }

  // Coefficients in descending powers, beginning with 1. The
  // Faddeev-LeVerrier recurrence requires no algebraic root choices.
  std::vector<Q> characteristic() const {
    auto unit = Matrix::identity(k_.rows);
    auto b = unit;
    std::vector<Q> result{1};
    for (Index j = 1; j <= k_.rows; ++j) {
      auto product = action_ * b;
      auto c = -product.trace() / Q(static_cast<long long>(j));
      result.push_back(c);
      b = product + c * unit;
    }
    return result;
  }

  // Inverse of the action on the G-orthogonal complement of its
  // kernel. This is the Green operator on cochains, not on covectors.
  Matrix green() const {
    auto p = detail::projector(detail::kernel(k_), g_);
    return (action_ + p).inverse() - p;
  }

  // Solve K x=b with x orthogonal to the kernel in metric G. A load b
  // is a covector. Return no solution for a nonzero harmonic component.
  std::optional<Matrix> potential(const Matrix& b) const {
    detail::shape(b, g_.rows, 1);
    if (!(detail::kernel(k_).transpose() * b).is_zero()) return {};
    return green() * g_.inverse() * b;
  }
};
} // namespace morphe::topology::sheaf_persistence
