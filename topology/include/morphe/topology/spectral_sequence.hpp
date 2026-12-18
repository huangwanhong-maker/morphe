// Homological spectral sequence of a finite filtered chain complex.
// Arguments (r,p,k) mean page r, filtration prefix p and TOTAL degree k.
// Different pages can present the same group with different coordinates.
#pragma once
#include <morphe/topology/integral_persistence.hpp>

namespace morphe::topology::integral {

// E^r_{p,k-p}. Prefix zero denotes the empty group. The first stable
// page guaranteed uniformly for a filtration of length m is E^m.
inline Presentation term(const FilteredChains& c, Index r, Index p, Index k) {
  if (r > c.length() || p > c.length() || k > c.dimension()) throw std::out_of_range("invalid spectral sequence index");
  if (!p) return {Matrix(c.width(k), 0), AbelianGroup(Matrix(0, 0))};
  if (!r) return detail::quotient(c.basis(k, p), c.basis(k, p - 1));
  auto low = p > r ? p - r : 0;
  auto z = c.cycles(k, p, low);
  auto lower = c.cycles(k, p - 1, low);
  // Before clipping the source its filtration is p+r-1. The
  // boundary cutoff stays p even when p+r-1 exceeds the grid.
  auto incoming = c.cycles(k + 1, std::min(c.length(), p + r - 1), p);
  return detail::quotient(std::move(z), detail::join(lower, c.boundary(k + 1) * incoming));
}

namespace detail {
inline Arrow descended(const Presentation& source, const Presentation& target, const Matrix& chains) {
  auto a = target.coordinates(chains);
  auto map = Homomorphism(source.group, target.group, a);
  return {std::move(a), std::move(map)};
}
inline Presentation absent(Index width) { return {Matrix(width, 0), AbelianGroup(Matrix(0, 0))}; }
} // namespace detail

struct Page {
  Presentation source, center, target;
  Arrow incoming, outgoing;
};

// A three-term window with both incident d^r maps, including d^0.
inline Page page(const FilteredChains& c, Index r, Index p, Index k) {
  if (!p) throw std::out_of_range("page window requires a positive prefix");
  auto center = term(c, r, p, k);
  auto source = p + r <= c.length() && k < c.dimension() ? term(c, r, p + r, k + 1) : detail::absent(c.width(k + 1));
  auto target = p > r && k ? term(c, r, p - r, k - 1) : detail::absent(k ? c.width(k - 1) : 0);
  auto in = detail::descended(source, center, c.boundary(k + 1) * source.cycles);
  auto out = detail::descended(center, target, c.boundary(k) * center.cycles);
  if (!(out.matrix * in.matrix).is_zero())
    throw std::logic_error("spectral sequence differential does not square to zero");
  return {std::move(source), std::move(center), std::move(target), std::move(in), std::move(out)};
}

// A chain-representative comparison. The source representative belongs
// to the target numerator. Backward lifts agree modulo target relations.
struct Comparison {
  Presentation source, target;
  Matrix forward, backward;
};

inline bool verify(const Comparison& t) {
  const auto& x = t.source;
  const auto& y = t.target;
  const auto& a = t.forward;
  const auto& b = t.backward;
  auto n = x.group.generators(), m = y.group.generators();
  if (x.cycles.rows > 384 || n > 384 || m > 384 || !detail::shape(a, m, n) || !detail::shape(b, n, m) ||
      !detail::shape(x.cycles, x.cycles.rows, n) || !detail::shape(y.cycles, x.cycles.rows, m) ||
      y.cycles * a != x.cycles || !y.group.zero(a * x.group.relations()) || !x.group.zero(b * y.group.relations()))
    return false;
  auto left = b * a, right = a * b;
  for (Index i = 0; i < n; ++i)
    left(i, i) -= 1;
  for (Index i = 0; i < m; ++i)
    right(i, i) -= 1;
  return x.group.zero(left) && y.group.zero(right);
}

namespace detail {
inline Comparison compare(Presentation source, Presentation target) {
  auto a = descended(source, target, source.cycles);
  auto inverse = a.map.lift(Matrix::identity(target.group.generators()));
  if (!inverse) throw std::logic_error("spectral comparison not onto");
  Comparison result{std::move(source), std::move(target), std::move(a.matrix), std::move(inverse->elements)};
  if (!verify(result)) throw std::logic_error("failed spectral sequence comparison");
  return result;
}
} // namespace detail

// Compare representatives on E^(r+1) with ker d^r / im d^r.
// For a cycle z on page r, the backward map chooses a representative
// whose actual chain boundary drops the additional filtration step.
inline Comparison turn(const FilteredChains& c, Index r, Index p, Index k) {
  if (r >= c.length()) throw std::out_of_range("no page turn beyond stable page");
  auto window = page(c, r, p, k);
  auto cycles = window.outgoing.map.kernel().inclusion;
  auto relations = detail::join(window.center.group.relations(), window.incoming.matrix);
  auto h = detail::quotient(cycles, relations);
  h.cycles = window.center.cycles * h.cycles;
  return detail::compare(term(c, r + 1, p, k), std::move(h));
}

// The stable page is the associated graded of total homology.
// The persistent module retains the additional extension data.
inline Comparison stable(const Persistence& h, Index p) {
  return detail::compare(term(h.filtered(), h.length(), p, h.degree()), h.piece(p, {}));
}
} // namespace morphe::topology::integral
