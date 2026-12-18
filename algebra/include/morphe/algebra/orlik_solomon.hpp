// Exact complement cohomology and resonance over Q. See arrangements.md
// for the Orlik-Solomon relations and the deletion-restriction sequence.
#pragma once

#include "arrangement.hpp"
#include "exterior.hpp"

#include <algorithm>
#include <bit>
#include <cstddef>
#include <map>
#include <iterator>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace morphe::algebra::arrangements {

using Form = exterior::Multivector;

// Boundary derivation, sending every degree-one basis vector to 1.
inline Form boundary(const Form& a) {
  Form b(a.dimension());
  for (const auto& [m, x] : a.terms()) {
    bool minus = false;
    for (auto t = m; t; t &= t - 1) {
      b.accumulate(m ^ detail::low(t), minus ? -x : x);
      minus = !minus;
    }
  }
  return b;
}

struct Aomoto {
  std::vector<Matrix> differential;
  std::vector<std::vector<Form>> representatives;
  std::vector<std::size_t> dimensions() const {
    std::vector<std::size_t> b;
    for (const auto& degree : representatives)
      b.push_back(degree.size());
    return b;
  }
};

class OrlikSolomon {
  Arrangement a_;
  void check(const Form& f) const {
    if (f.dimension() != a_.labels()) throw std::invalid_argument("arrangement: wrong exterior dimension");
  }

public:
  explicit OrlikSolomon(Arrangement a) : a_(std::move(a)) {}
  const Arrangement& geometry() const { return a_; }
  Form generator(std::size_t i) const { return reduce(Form::basis(a_.labels(), i)); }

  // A dependent blade vanishes. If an independent blade e_m contains a
  // broken circuit C-i (i=min C), use e_m = e_i wedge boundary(e_m).
  // Terms omitting a label outside C remain dependent. Every surviving
  // term replaces a larger bit by i. Descending mask order thus terminates.
  Form reduce(const Form& f) const {
    check(f);
    auto terms = f.terms();
    Form result(a_.labels());
    while (!terms.empty()) {
      auto node = terms.extract(std::prev(terms.end()));
      const Mask m = node.key();
      const auto& x = node.mapped();
      if (x.is_zero() || a_.rank(m) != detail::count(m)) continue;
      const Mask c = a_.obstruction(m);
      if (!c) {
        result.accumulate(m, x);
        continue;
      }
      const auto rhs = exterior::wedge(Form::blade(a_.labels(), detail::low(c), x), boundary(Form::blade(a_.labels(), m)));
      for (const auto& [k, y] : rhs.terms()) {
        if (a_.rank(k) != detail::count(k)) continue;
        if (k >= m) throw std::logic_error("arrangement: invalid straightening order");
        terms[k] += y;
      }
    }
    return result;
  }
  Form product(const Form& a, const Form& b) const {
    check(a);
    check(b);
    return reduce(exterior::wedge(a, b));
  }
  Vector coordinates(std::size_t k, const Form& f) const {
    const auto a = reduce(f);
    Vector v;
    for (const auto& [m, x] : a.terms())
      if (detail::count(m) != k) throw std::invalid_argument("arrangement: inhomogeneous class");
    for (auto b : a_.basis(k))
      v.push_back(a.coefficient(b));
    return v;
  }
  Form form(std::size_t k, std::span<const Q> v) const {
    const auto& basis = a_.basis(k);
    if (v.size() != basis.size()) throw std::invalid_argument("arrangement: wrong class length");
    Form f(a_.labels());
    for (std::size_t i = 0; i < v.size(); i++)
      f.accumulate(basis[i], v[i]);
    return f;
  }

  // Columns of linear are images of the degree-one label generators.
  // Checking all circuit boundaries gives a graded algebra homomorphism.
  // Its k-th matrix has target NBC rows and source NBC columns.
  Matrix induced(const OrlikSolomon& target, const Matrix& linear, std::size_t k,
                 std::size_t entry_budget = 1048576) const {
    detail::validate(linear);
    if (linear.cols != a_.labels() || linear.rows != target.geometry().labels())
      throw std::invalid_argument("arrangement: incompatible generator map");
    for (const auto& c : a_.circuits()) {
      const auto relation = boundary(Form::blade(a_.labels(), c.signs.support()));
      if (!target.reduce(exterior::exterior_power(linear, relation)).is_zero())
        throw std::domain_error("arrangement: map does not descend to cohomology");
    }
    const auto& src = a_.basis(k);
    const auto n = target.geometry().basis(k).size();
    detail::dense(n, src.size(), entry_budget);
    Matrix out(n, src.size());
    for (std::size_t j = 0; j < src.size(); j++) {
      const auto v = target.coordinates(k, exterior::exterior_power(linear, Form::blade(a_.labels(), src[j])));
      for (std::size_t i = 0; i < n; i++)
        out(i, j) = v[i];
    }
    return out;
  }

  Matrix aomoto_map(std::span<const Q> weights, std::size_t k, std::size_t entry_budget = 1048576) const {
    if (weights.size() != a_.labels()) throw std::invalid_argument("arrangement: one weight per label");
    const auto& source = a_.basis(k);
    if (k >= a_.rank()) return Matrix(0, source.size());
    const auto p = a_.basis(k + 1).size();
    detail::dense(p, source.size(), entry_budget);
    const auto a = Form::vector(Vector(weights.begin(), weights.end()));
    Matrix d(p, source.size());
    for (std::size_t j = 0; j < source.size(); j++) {
      const auto col = coordinates(k + 1, exterior::wedge(a, Form::blade(a_.labels(), source[j])));
      for (std::size_t i = 0; i < p; i++)
        d(i, j) = col[i];
    }
    return d;
  }

  // Aomoto complex d_a(x)=a wedge x. Choose explicit cocycles by
  // extending the boundary span to a basis of the kernel at each grade.
  Aomoto aomoto(std::span<const Q> weights, std::size_t entry_budget = 1048576) const {
    if (weights.size() != a_.labels()) throw std::invalid_argument("arrangement: one weight per label");
    Aomoto out;
    std::size_t remaining = entry_budget;
    for (std::size_t k = 0; k <= a_.rank(); k++) {
      const auto& source = a_.basis(k);
      const auto n = source.size(), p = a_.basis(k + 1).size();
      const auto prev = k ? out.differential.back().cols : 0;
      detail::dense(p, n, remaining);
      remaining -= p * n;
      detail::dense(n, std::max(p, prev) + n, entry_budget);
      auto d = aomoto_map(weights, k, entry_budget);
      const auto z = detail::relations(d.transpose());
      Matrix combined(n, prev + z.cols);
      for (std::size_t i = 0; i < n; i++) {
        for (std::size_t j = 0; j < prev; j++)
          combined(i, j) = out.differential.back()(i, j);
        for (std::size_t j = 0; j < z.cols; j++)
          combined(i, prev + j) = z(i, j);
      }
      out.representatives.emplace_back();
      for (auto j : combined.echelon())
        if (j >= prev) {
          Vector v(n);
          for (std::size_t i = 0; i < n; i++)
            v[i] = z(i, j - prev);
          out.representatives.back().push_back(form(k, v));
        }
      out.differential.push_back(std::move(d));
    }
    return out;
  }
};

// Delete one distinct hyperplane, then restrict the others to its kernel.
// Parallel copies created by restriction keep their original labels in
// order; their generators become equal in the smaller algebra.
class DeletionRestriction {
  OrlikSolomon whole_;
  std::size_t label_;
  Matrix embedding_;
  OrlikSolomon deletion_, restriction_;

  Matrix embedding(std::size_t entry_budget) const {
    const auto& a = whole_.geometry();
    if (label_ >= a.labels()) throw std::out_of_range("arrangement: unknown hyperplane");
    const auto b = detail::bit(label_);
    if (a.closure(b) != b) throw std::domain_error("arrangement: delete a distinct hyperplane");
    const auto d = a.ambient();
    detail::dense(d, d - 1, entry_budget);
    Matrix frame(d, d - 1);
    // Solve for a pivot coordinate in terms of the other d-1.
    std::size_t pivot = 0;
    while (a.normals()(label_, pivot).is_zero())
      ++pivot;
    for (std::size_t j = 0; j + 1 < d; ++j) {
      const auto i = j + (j >= pivot);
      frame(i, j) = 1;
      frame(pivot, j) = -a.normals()(label_, i) / a.normals()(label_, pivot);
    }
    return frame;
  }
  Matrix remaining() const {
    const auto& a = whole_.geometry();
    Matrix m(a.labels() - 1, a.ambient());
    for (std::size_t i = 0; i < m.rows; i++)
      for (std::size_t j = 0; j < m.cols; j++)
        m(i, j) = a.normals()(i + (i >= label_), j);
    return m;
  }

public:
  DeletionRestriction(OrlikSolomon ring, std::size_t label, std::size_t entry_budget = 1048576)
      : whole_(std::move(ring)), label_(label), embedding_(embedding(entry_budget)),
        deletion_(Arrangement(remaining(), whole_.geometry().all() + 1)),
        restriction_(Arrangement(deletion_.geometry().normals() * embedding_, whole_.geometry().all() + 1)) {}

  const OrlikSolomon& whole() const { return whole_; }
  const OrlikSolomon& deletion() const { return deletion_; }
  const OrlikSolomon& restriction() const { return restriction_; }
  const Matrix& parameterization() const { return embedding_; }

  Matrix inclusion(std::size_t k, std::size_t entry_budget = 1048576) const {
    Matrix lift(whole_.geometry().labels(), deletion_.geometry().labels());
    for (std::size_t j = 0; j < lift.cols; j++)
      lift(j + (j >= label_), j) = 1;
    return deletion_.induced(whole_, lift, k, entry_budget);
  }

  // Residue convention: move the removed label to the left first.
  Form residue(const Form& a) const {
    if (a.dimension() != whole_.geometry().labels()) throw std::invalid_argument("arrangement: residue domain");
    Form out(a.dimension() - 1);
    const auto bit = detail::bit(label_);
    for (const auto& [m, x] : a.terms())
      if (m & bit) {
        const Mask low = m & (bit - 1);
        const Mask high = (m & ~(bit | (bit - 1))) >> 1;
        out.accumulate(low | high, detail::count(low) % 2 ? -x : x);
      }
    return restriction_.reduce(out);
  }
  Matrix residue_map(std::size_t k, std::size_t entry_budget = 1048576) const {
    const auto& src = whole_.geometry().basis(k);
    const auto n = k ? restriction_.geometry().basis(k - 1).size() : 0;
    detail::dense(n, src.size(), entry_budget);
    Matrix out(n, src.size());
    if (!k) return out;
    for (std::size_t j = 0; j < src.size(); j++) {
      auto v = restriction_.coordinates(k - 1, residue(Form::blade(whole_.geometry().labels(), src[j])));
      for (std::size_t i = 0; i < n; i++)
        out(i, j) = v[i];
    }
    return out;
  }
};

} // namespace morphe::algebra::arrangements
