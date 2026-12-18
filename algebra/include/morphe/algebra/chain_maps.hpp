// Induced morphisms of integral homology and constructive chain homotopies.
#pragma once
#include "integer_modules.hpp"
#include "chain_complex.hpp"

namespace morphe::algebra::chain_maps {
using Maps = std::vector<Matrix>;
using modules::AbelianGroup;
using modules::Homomorphism;
using modules::Submodule;

namespace detail {
inline std::size_t size(const ChainComplex& c, std::size_t k) { return k < c.n.size() ? c.n[k] : 0; }
inline Matrix differential(const ChainComplex& c, std::size_t k) {
  return k == 0 ? Matrix(0, size(c, 0)) : k < c.n.size() ? c.boundary[k].dense() : Matrix(size(c, k - 1), 0);
}
inline void check(const ChainComplex& a) {
  a.validate();
  for (auto n : a.n)
    if (n > 1024) throw std::length_error("dense chain group limit exceeded");
  // SparseMatrix::dense assigns each entry once. Reject noncanonical
  // storage instead of silently overwriting duplicate coefficients.
  for (std::size_t k = 1; k < a.n.size(); ++k)
    for (const auto& c : a.boundary[k].columns)
      for (std::size_t j = 0; j < c.size(); ++j)
        if (c[j].value.is_zero() || (j && c[j].index <= c[j - 1].index))
          throw std::invalid_argument("expected canonical sparse boundary columns");
}
inline void check(const Matrix& a, std::size_t rows, std::size_t cols) {
  if (a.rows != rows || a.cols != cols || !modules::detail::valid(a))
    throw std::invalid_argument("invalid map dimensions");
}
inline Matrix subtract(Matrix left, const Matrix& right) {
  check(right, left.rows, left.cols);
  for (std::size_t j = 0; j < left.a.size(); ++j)
    left.a[j] -= right.a[j];
  return left;
}
} // namespace detail

inline void validate(const ChainComplex& a, const ChainComplex& b, const Maps& f) {
  detail::check(a);
  detail::check(b);
  if (f.size() != std::max(a.n.size(), b.n.size())) throw std::invalid_argument("one component per degree required");
  for (std::size_t k = 0; k < f.size(); ++k) {
    detail::check(f[k], detail::size(b, k), detail::size(a, k));
    if (k && detail::differential(b, k) * f[k] != f[k - 1] * detail::differential(a, k))
      throw std::invalid_argument("square fails to commute");
  }
}

struct Homology {
  Matrix cycles; // integral basis of the kernel, in original chain coordinates
  AbelianGroup group;
  Matrix coordinates(const Matrix& chain) const {
    auto r = Submodule(cycles).reduce(chain);
    if (!r.exact()) throw std::domain_error("chain is not a cycle");
    return r.coefficients;
  }
  Matrix representative(const Matrix& chain) const { return cycles * group.canonical(coordinates(chain)); }
  std::optional<Matrix> filling(const Matrix& chain) const {
    auto r = Submodule(group.relations()).reduce(coordinates(chain));
    if (!r.exact()) return {};
    return r.coefficients;
  }
};

inline Homology presented(const ChainComplex& c, std::size_t k) {
  detail::check(c);
  if (k >= c.n.size()) return {Matrix(0, 0), AbelianGroup(Matrix(0, 0))};
  auto cycles = Submodule(detail::differential(c, k)).kernel();
  auto relations = Submodule(cycles).reduce(detail::differential(c, k + 1));
  if (!relations.exact()) throw std::logic_error("boundary outside cycles");
  return {std::move(cycles), AbelianGroup(std::move(relations.coefficients))};
}

inline Homomorphism induced(const ChainComplex& a, const ChainComplex& b, const Maps& f, std::size_t k) {
  validate(a, b, f);
  auto x = presented(a, k), y = presented(b, k);
  auto map = y.coordinates(f.at(k) * x.cycles);
  return Homomorphism(std::move(x.group), std::move(y.group), std::move(map));
}

// Cone(f)_k = B_k + A_{k-1}, with d(b,a)=(db+f(a),-da).
inline ChainComplex cone(const ChainComplex& a, const ChainComplex& b, const Maps& f) {
  validate(a, b, f);
  ChainComplex out;
  auto count = std::max(b.n.size(), a.n.empty() ? std::size_t(0) : a.n.size() + 1);
  for (std::size_t k = 0; k < count; ++k) {
    const auto right = detail::size(b, k);
    const auto width = right + (k ? detail::size(a, k - 1) : 0);
    if (width > 1024) throw std::length_error("mapping cone exceeds dense group limit");
    out.n.push_back(width);
    auto& boundary = out.boundary.emplace_back(k ? out.n[k - 1] : 0, width);
    if (!k) continue;
    const auto top = detail::size(b, k - 1);
    if (k < b.n.size())
      for (std::size_t j = 0; j < right; ++j)
        boundary.columns[j] = b.boundary[k].columns[j];
    for (std::size_t j = 0; j < width - right; ++j) {
      for (std::size_t i = 0; i < top; ++i)
        if (!f[k - 1](i, j).is_zero()) boundary.columns[j + right].push_back({i, f[k - 1](i, j)});
      if (k > 1)
        for (const auto& e : a.boundary[k - 1].columns[j])
          boundary.columns[j + right].push_back({e.index + top, -e.value});
    }
  }
  out.validate();
  return out;
}

// Check f-g=dH+Hd without using the solver.
inline bool verify_homotopy(const ChainComplex& a, const ChainComplex& b, const Maps& f, const Maps& g, const Maps& h) {
  validate(a, b, f);
  validate(a, b, g);
  if (h.size() != f.size()) return false;
  for (std::size_t k = 0; k < h.size(); ++k) {
    if (h[k].rows != detail::size(b, k + 1) || h[k].cols != detail::size(a, k) || !modules::detail::valid(h[k]))
      return false;
    auto residual = detail::subtract(detail::subtract(f[k], g[k]), detail::differential(b, k + 1) * h[k]);
    if (k) residual = detail::subtract(residual, h[k - 1] * detail::differential(a, k));
    if (!residual.is_zero()) return false;
  }
  return true;
}

// Solve all integral homotopy equations simultaneously. Separate column
// fillings would not enforce compatibility across successive dimensions.
inline std::optional<Maps> homotopy(const ChainComplex& a, const ChainComplex& b, const Maps& f, const Maps& g,
                                    std::size_t limit = 512) {
  validate(a, b, f);
  validate(a, b, g);
  std::size_t rows = 0, cols = 0;
  std::vector<std::size_t> offset;
  for (std::size_t k = 0; k < f.size(); ++k) {
    offset.push_back(cols);
    const auto nr = f[k].a.size(), nc = detail::size(b, k + 1) * f[k].cols;
    if (nr > limit - rows || nc > limit - cols) throw std::length_error("homotopy system exceeds dimension limit");
    rows += nr;
    cols += nc;
  }
  auto system = modules::detail::allocate(rows, cols);
  Matrix rhs(rows, 1);
  std::size_t row = 0;
  for (std::size_t k = 0; k < f.size(); ++k) {
    auto da = detail::differential(a, k), db = detail::differential(b, k + 1);
    for (std::size_t i = 0; i < f[k].rows; ++i)
      for (std::size_t j = 0; j < f[k].cols; ++j, ++row) {
        rhs(row, 0) = f[k](i, j) - g[k](i, j);
        for (std::size_t l = 0; l < db.cols; ++l)
          system(row, offset[k] + l * f[k].cols + j) = db(i, l);
        if (k)
          for (std::size_t l = 0; l < da.rows; ++l)
            system(row, offset[k - 1] + i * da.rows + l) = da(l, j);
      }
  }
  const auto result = Submodule(system).reduce(rhs);
  if (!result.exact()) return {};
  Maps h;
  for (std::size_t k = 0; k < f.size(); ++k) {
    auto& m = h.emplace_back(detail::size(b, k + 1), f[k].cols);
    for (std::size_t i = 0; i < m.a.size(); ++i)
      m.a[i] = result.coefficients(offset[k] + i, 0);
  }
  return h;
}
} // namespace morphe::algebra::chain_maps
