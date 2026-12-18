// Dense exact tensors. Rightmost coordinate varies fastest.
// Row j of a mode map contains the coefficients for output coordinate j.
#pragma once
#include "field_matrix.hpp"
#include <morphe/arithmetic/rational.hpp>
#include <algorithm>
#include <limits>
#include <numeric>
#include <optional>
namespace morphe::algebra::tensor {
using Q = arithmetic::Rational;
using Matrix = FieldMatrix<Q>;
using Shape = std::vector<size_t>;

inline size_t product(size_t a, size_t b) {
  if (b && a > std::numeric_limits<size_t>::max() / b) throw std::overflow_error("tensor size");
  return a * b;
}
inline size_t volume(const Shape& shape) {
  size_t n = 1;
  for (auto d : shape) {
    if (!d) throw std::invalid_argument("empty tensor mode");
    n = product(n, d);
  }
  return n;
}
inline Shape index(const Shape& shape, size_t k) {
  Shape v(shape.size());
  for (size_t i = v.size(); i-- > 0;) {
    if (!shape[i]) throw std::invalid_argument("empty tensor mode");
    v[i] = k % shape[i];
    k /= shape[i];
  }
  if (k) throw std::out_of_range("tensor offset");
  return v;
}
inline std::vector<bool> mask(size_t n, const Shape& modes) {
  std::vector<bool> used(n);
  for (auto i : modes) {
    if (i >= n || used[i]) throw std::invalid_argument("invalid or repeated mode");
    used[i] = true;
  }
  return used;
}

class Tensor {
  Shape dims_;
  std::vector<Q> data_;

public:
  explicit Tensor(Shape dims) : dims_(std::move(dims)), data_(volume(dims_)) {}
  Tensor(Shape dims, std::vector<Q> values) : dims_(std::move(dims)), data_(std::move(values)) {
    if (data_.size() != volume(dims_)) throw std::invalid_argument("tensor size mismatch");
  }
  const Shape& shape() const { return dims_; }
  size_t size() const { return data_.size(); }
  Q& operator[](size_t i) { return data_.at(i); }
  const Q& operator[](size_t i) const { return data_.at(i); }
  size_t offset(const Shape& v) const {
    if (v.size() != dims_.size()) throw std::invalid_argument("tensor arity");
    size_t k = 0;
    for (size_t i = 0; i < v.size(); i++) {
      if (v[i] >= dims_[i]) throw std::out_of_range("mode index");
      k = k * dims_[i] + v[i];
    }
    return k;
  }
  Q& at(const Shape& v) { return data_[offset(v)]; }
  const Q& at(const Shape& v) const { return data_[offset(v)]; }
  Q norm_squared() const {
    Q n;
    for (auto& c : data_)
      n += c * c;
    return n;
  }
  friend bool operator==(const Tensor&, const Tensor&) = default;
  friend Tensor operator+(Tensor a, const Tensor& b) {
    if (a.shape() != b.shape()) throw std::invalid_argument("different tensor shapes");
    for (size_t i = 0; i < a.size(); i++)
      a[i] += b[i];
    return a;
  }
  Matrix flatten(const Shape& left) const {
    auto used = mask(dims_.size(), left);
    size_t n = 1;
    for (auto i : left)
      n *= dims_[i];
    Matrix m(n, size() / n);
    for (size_t k = 0; k < size(); k++) {
      auto v = index(dims_, k);
      size_t a = 0, b = 0;
      for (auto i : left)
        a = a * dims_[i] + v[i];
      for (size_t i = 0; i < v.size(); i++)
        if (!used[i]) b = b * dims_[i] + v[i];
      m(a, b) = data_[k];
    }
    return m;
  }
  Tensor map(size_t axis, const Matrix& m) const {
    if (m.cols != dims_.at(axis) || m.rows == 0 || product(m.rows, m.cols) != m.a.size())
      throw std::invalid_argument("local map shape");
    auto shape = dims_;
    shape[axis] = m.rows;
    Tensor out(shape);
    size_t stride = 1;
    for (size_t i = axis + 1; i < shape.size(); i++)
      stride *= shape[i];
    for (size_t i = 0; i < size(); i++)
      if (!data_[i].is_zero()) {
        size_t j = (i / stride) % m.cols, base = (i / stride / m.cols) * m.rows * stride + i % stride;
        for (size_t r = 0; r < m.rows; r++)
          if (!m(r, j).is_zero()) out[base + r * stride] += m(r, j) * data_[i];
      }
    return out;
  }
  Tensor restrict_by(const std::vector<Matrix>& maps) const {
    if (maps.size() != dims_.size()) throw std::invalid_argument("one map per mode");
    auto t = *this;
    for (size_t i = 0; i < maps.size(); i++)
      t = t.map(i, maps[i]);
    return t;
  }
};

// Contract equally sized modes pairwise. Free modes of a precede those of b.
inline Tensor contract(const Tensor& a, const Tensor& b, const Shape& ax, const Shape& bx) {
  if (ax.size() != bx.size()) throw std::invalid_argument("contraction arity");
  auto am = mask(a.shape().size(), ax), bm = mask(b.shape().size(), bx);
  for (size_t i = 0; i < ax.size(); i++)
    if (a.shape()[ax[i]] != b.shape()[bx[i]]) throw std::invalid_argument("contracted dimensions");
  Shape result;
  for (size_t i = 0; i < am.size(); i++)
    if (!am[i]) result.push_back(a.shape()[i]);
  for (size_t i = 0; i < bm.size(); i++)
    if (!bm[i]) result.push_back(b.shape()[i]);
  volume(result);
  auto m = a.flatten(ax).transpose() * b.flatten(bx);
  return Tensor(result, std::move(m.a));
}

inline Tensor grouped_product(const Tensor& a, const Tensor& b) {
  auto shape = a.shape();
  if (shape.size() != b.shape().size()) throw std::invalid_argument("different site counts");
  for (size_t i = 0; i < shape.size(); i++)
    shape[i] = product(shape[i], b.shape()[i]);
  Tensor t(shape);
  for (size_t i = 0; i < a.size(); i++)
    if (!a[i].is_zero()) {
      auto u = index(a.shape(), i);
      for (size_t j = 0; j < b.size(); j++)
        if (!b[j].is_zero()) {
          auto v = index(b.shape(), j);
          for (size_t k = 0; k < v.size(); k++)
            v[k] += u[k] * b.shape()[k];
          t.at(v) = a[i] * b[j];
        }
    }
  return t;
}
inline Tensor direct_sum(const Tensor& a, const Tensor& b) {
  auto shape = a.shape();
  if (shape.empty() || shape.size() != b.shape().size()) throw std::invalid_argument("need equal positive arities");
  for (size_t i = 0; i < shape.size(); i++) {
    if (shape[i] > std::numeric_limits<size_t>::max() - b.shape()[i]) throw std::overflow_error("direct sum");
    shape[i] += b.shape()[i];
  }
  Tensor t(shape);
  for (size_t i = 0; i < a.size(); i++)
    t.at(index(a.shape(), i)) = a[i];
  for (size_t i = 0; i < b.size(); i++) {
    auto v = index(b.shape(), i);
    for (size_t k = 0; k < v.size(); k++)
      v[k] += a.shape()[k];
    t.at(v) = b[i];
  }
  return t;
}
} // namespace morphe::algebra::tensor
