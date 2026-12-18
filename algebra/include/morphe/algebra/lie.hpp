// Finite dimensional Lie algebras and Chevalley--Eilenberg cohomology over Q.
// Vectors are columns. Stored subspace bases are independent matrix columns.
#pragma once

#include <morphe/algebra/field_matrix.hpp>
#include <morphe/arithmetic/rational.hpp>

#include <algorithm>
#include <cstddef>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

namespace morphe::algebra::lie {

using Q = arithmetic::Rational;
using Matrix = FieldMatrix<Q>;
using Vector = std::vector<Q>;
using Tuple = std::vector<std::size_t>;

struct Term {
  std::size_t i, j, k;  // [e_i,e_j] contains coefficient * e_k, with i < j
  Q coefficient;
};

// One left action matrix per Lie basis element. Explicit dimension also
// specifies modules of the zero Lie algebra.
struct Module {
  std::size_t dimension;
  std::vector<Matrix> action;
};

namespace detail {

inline std::size_t product(std::size_t a, std::size_t b) {
  if (a && b > Vector().max_size()/a) throw std::length_error("lie: dense dimension overflow");
  return a*b;
}

inline void check_shape(const Matrix& a) {
  if (product(a.rows,a.cols) != a.a.size()) throw std::invalid_argument("lie: malformed matrix");
}

inline Vector column(const Matrix& m, std::size_t j) {
  Vector v(m.rows);
  for (std::size_t i = 0; i < m.rows; ++i) v[i] = m(i,j);
  return v;
}

inline Matrix columns(const Matrix& m, const Tuple& select) {
  Matrix out(m.rows,select.size());
  for (std::size_t j = 0; j < select.size(); ++j)
    for (std::size_t i = 0; i < m.rows; ++i) out(i,j) = m(i,select[j]);
  return out;
}

inline Matrix image(const Matrix& m) { return columns(m,Matrix(m).echelon()); }

inline Matrix join(const Matrix& a, const Matrix& b) {
  check_shape(a);
  check_shape(b);
  if (a.rows != b.rows || b.cols > Vector().max_size() || a.cols > Vector().max_size()-b.cols)
    throw std::invalid_argument("lie: incompatible subspaces");
  product(a.rows,a.cols+b.cols);
  Matrix m(a.rows,a.cols+b.cols);
  for (std::size_t i = 0; i < m.rows; ++i) {
    for (std::size_t j = 0; j < a.cols; ++j) m(i,j) = a(i,j);
    for (std::size_t j = 0; j < b.cols; ++j) m(i,j+a.cols) = b(i,j);
  }
  return m;
}

inline Matrix kernel(Matrix m) {
  const auto pivots = m.echelon();
  product(m.cols,m.cols-pivots.size());
  Matrix basis(m.cols,m.cols-pivots.size());
  std::size_t next = 0;
  for (std::size_t j = 0; j < m.cols; ++j) {
    if (next < pivots.size() && j == pivots[next]) {
      ++next;
      continue;
    }
    const auto f = j-next;
    basis(j,f) = 1;
    for (std::size_t r = next; r-- > 0;) {
      Q v = 0;
      for (std::size_t k = pivots[r]+1; k <= j; ++k)
        if (!m(r,k).is_zero() && !basis(k,f).is_zero()) v -= m(r,k)*basis(k,f);
      basis(pivots[r],f) = v/m(r,pivots[r]);
    }
  }
  return basis;
}

// Coordinates in an independent family. A pivot in the augmented column
// certifies that the requested vector lies outside the subspace.
inline Vector coordinates(const Matrix& basis, const Vector& x) {
  if (basis.rows != x.size()) throw std::invalid_argument("lie: wrong vector length");
  Matrix v(x.size(),1);
  v.a = x;
  auto m = join(basis,v);
  const auto pivots = m.echelon();
  if (!pivots.empty() && pivots.back() == basis.cols) throw std::invalid_argument("lie: vector outside span");
  if (pivots.size() != basis.cols) throw std::invalid_argument("lie: dependent basis");
  Vector c(basis.cols);
  for (std::size_t i = basis.cols; i-- > 0;) {
    Q s = m(i,basis.cols);
    for (std::size_t j = i+1; j < basis.cols; ++j) s -= m(i,j)*c[j];
    c[i] = s/m(i,i);
  }
  return c;
}

inline std::size_t choose(std::size_t n, std::size_t k) {
  if (k > n) return 0;
  k = std::min(k,n-k);
  std::size_t c = 1;
  for (std::size_t i = 1; i <= k; ++i) {
    const auto g = std::gcd(n-i+1,i);
    c = product(c/(i/g),(n-i+1)/g);
  }
  return c;
}

}  // namespace detail

class Algebra {
 public:
  explicit Algebra(std::size_t n, const std::vector<Term>& terms = {}) {
    detail::product(detail::product(n,n),n);
    if (n) ad_.assign(n,Matrix(n,n));
    for (const auto& [i,j,k,c] : terms) {
      if (i >= j || j >= n || k >= n || c.is_zero() || !ad_[i](k,j).is_zero())
        throw std::invalid_argument("lie: expected unique nonzero entries with i < j and all indices in range");
      ad_[i](k,j) = c;
      ad_[j](k,i) = -c;
    }
    // [ad(x),ad(y)] = ad([x,y]) for basis pairs is exactly Jacobi.
    if (!intertwines(ad_)) throw std::invalid_argument("lie: Jacobi identity failed");
  }

  // Compute structure constants from independent matrices closed under XY-YX.
  static Algebra from_matrices(const std::vector<Matrix>& basis) {
    const auto n = basis.size();
    if (!n) return Algebra(0);
    const auto d = basis[0].rows, entries = detail::product(d,d);
    if (n > entries) throw std::invalid_argument("lie: too many matrices for independent basis");
    detail::product(entries,n);
    Matrix v(entries,n);
    for (std::size_t i = 0; i < n; ++i) {
      detail::check_shape(basis[i]);
      if (basis[i].rows != d || basis[i].cols != d) throw std::invalid_argument("lie: expected equal square matrices");
      for (std::size_t j = 0; j < entries; ++j) v(j,i) = basis[i].a[j];
    }
    if (v.rank() != n) throw std::invalid_argument("lie: dependent matrices");
    std::vector<Term> terms;
    for (std::size_t i = 0; i < n; ++i) for (std::size_t j = i+1; j < n; ++j) {
      const auto c = detail::coordinates(v,(basis[i]*basis[j]-basis[j]*basis[i]).a);
      for (std::size_t k = 0; k < n; ++k) if (!c[k].is_zero()) terms.push_back({i,j,k,c[k]});
    }
    return Algebra(n,terms);
  }

  std::size_t dimension() const { return ad_.size(); }
  const Matrix& adjoint(std::size_t i) const { return ad_.at(i); }
  const Q& constant(std::size_t i, std::size_t j, std::size_t k) const {
    if (j >= dimension() || k >= dimension()) throw std::out_of_range("lie: invalid bracket index");
    return adjoint(i)(k,j);
  }

  Vector bracket(const Vector& x, const Vector& y) const {
    const auto n = dimension();
    if (x.size() != n || y.size() != n) throw std::invalid_argument("lie: wrong bracket argument length");
    Vector out(n);
    for (std::size_t i = 0; i < n; ++i) if (!x[i].is_zero())
      for (std::size_t j = 0; j < n; ++j) if (!y[j].is_zero())
        for (std::size_t k = 0; k < n; ++k)
          if (!ad_[i](k,j).is_zero()) out[k] += x[i]*y[j]*ad_[i](k,j);
    return out;
  }

  Module adjoint_module() const { return {dimension(),ad_}; }
  Module trivial_module(std::size_t m = 1) const {
    if (!dimension()) return {m,{}};
    detail::product(detail::product(m,m),dimension());
    return {m,std::vector<Matrix>(dimension(),Matrix(m,m))};
  }
  void check_module(const Module& v) const {
    if (v.action.size() != dimension()) throw std::invalid_argument("lie: expected one action per basis vector");
    for (const auto& a : v.action) {
      detail::check_shape(a);
      if (a.rows != v.dimension || a.cols != v.dimension)
        throw std::invalid_argument("lie: inconsistent action dimension");
    }
    if (!intertwines(v.action)) throw std::invalid_argument("lie: action does not preserve brackets");
  }

  Matrix killing() const {
    const auto n = dimension();
    Matrix k(n,n);
    for (std::size_t i = 0; i < n; ++i) for (std::size_t j = i; j < n; ++j) {
      Q trace = 0;
      for (std::size_t r = 0; r < n; ++r) for (std::size_t c = 0; c < n; ++c)
        if (!ad_[i](r,c).is_zero() && !ad_[j](c,r).is_zero()) trace += ad_[i](r,c)*ad_[j](c,r);
      k(i,j) = k(j,i) = trace;
    }
    return k;
  }

  Matrix center() const {
    const auto n = dimension();
    Matrix a(n*n,n);
    for (std::size_t i = 0; i < n; ++i)
      std::copy(ad_[i].a.begin(),ad_[i].a.end(),a.a.begin()+i*n*n);
    return detail::kernel(std::move(a));
  }

  // The lists include the initial algebra and stop at zero or at the
  // first stable nonzero ideal. A stable term occurs just once.
  std::vector<Matrix> derived_series() const { return series(true); }
  std::vector<Matrix> lower_central_series() const { return series(false); }
  bool solvable() const { return derived_series().back().cols == 0; }
  bool nilpotent() const { return lower_central_series().back().cols == 0; }
  bool semisimple() const { return killing().rank() == dimension(); }

  Matrix radical() const {
    // Cartan's criterion over Q gives rad(g) = [g,g]^perp under K.
    const auto g = Matrix::identity(dimension());
    return detail::kernel(commutators(g,g).transpose()*killing());
  }

  // A scalar two-cocycle adds a final central generator. Jacobi in the
  // extended bracket checks the cocycle condition without building d_2.
  Algebra central_extension(const Vector& omega) const {
    const auto n = dimension();
    if (omega.size() != detail::choose(n,2)) throw std::invalid_argument("lie: wrong two-form dimension");
    std::vector<Term> terms;
    std::size_t l = 0;
    for (std::size_t i = 0; i < n; ++i) for (std::size_t j = i+1; j < n; ++j) {
      for (std::size_t k = 0; k < n; ++k)
        if (!ad_[i](k,j).is_zero()) terms.push_back({i,j,k,ad_[i](k,j)});
      if (!omega[l].is_zero()) terms.push_back({i,j,n,omega[l]});
      ++l;
    }
    return Algebra(n+1,terms);
  }

 private:
  std::vector<Matrix> ad_;

  bool intertwines(const std::vector<Matrix>& rho) const {
    for (std::size_t i = 0; i < dimension(); ++i) for (std::size_t j = i+1; j < dimension(); ++j) {
      auto delta = rho[i]*rho[j]-rho[j]*rho[i];
      for (std::size_t k = 0; k < dimension(); ++k)
        if (!ad_[i](k,j).is_zero()) delta = delta-ad_[i](k,j)*rho[k];
      if (!delta.is_zero()) return false;
    }
    return true;
  }

  Matrix commutators(const Matrix& a, const Matrix& b) const {
    Matrix span(dimension(),a.cols*b.cols);
    for (std::size_t i = 0; i < a.cols; ++i) {
      const auto x = detail::column(a,i);
      for (std::size_t j = 0; j < b.cols; ++j) {
        const auto z = bracket(x,detail::column(b,j));
        for (std::size_t k = 0; k < dimension(); ++k) span(k,i*b.cols+j) = z[k];
      }
    }
    return detail::image(span);
  }

  std::vector<Matrix> series(bool derived) const {
    std::vector<Matrix> result{Matrix::identity(dimension())};
    while (result.back().cols) {
      auto next = commutators(derived ? result.back() : result.front(),result.back());
      if (next.cols == result.back().cols) break;  // nested ideals of equal dimension coincide
      result.push_back(std::move(next));
    }
    return result;
  }
};

struct Cohomology {
  Matrix cocycles, coboundaries, representatives;
  std::size_t dimension() const { return representatives.cols; }
  Vector coordinates(const Vector& cocycle) const {
    const auto c = detail::coordinates(detail::join(coboundaries,representatives),cocycle);
    return Vector(c.begin()+coboundaries.cols,c.end());
  }
};

// C^p(g,V) = Hom(wedge^p g,V). Order the increasing p-tuples
// lexicographically, with the module coordinate changing fastest.
class ChevalleyEilenberg {
 public:
  explicit ChevalleyEilenberg(const Algebra& g) : ChevalleyEilenberg(g,g.trivial_module()) {}

  ChevalleyEilenberg(const Algebra& g, const Module& v, std::size_t max_entries = 1'000'000)
      : m_(v.dimension), scalar_(m_ == 1) {
    const auto n = g.dimension();
    g.check_module(v);
    for (const auto& a : v.action) if (!a.is_zero()) scalar_ = false;
    // Preflight combinatorial growth before generating any subsets. Bound
    // stored differential entries and each possible kernel basis separately.
    std::size_t budget = max_entries, previous = 0;
    for (std::size_t k = 0; k <= n; ++k) {
      const auto count = detail::choose(n,k), size = detail::product(count,m_);
      const auto cost = detail::product(previous,size);
      if (count > max_entries || detail::product(size,size) > max_entries || cost > budget)
        throw std::length_error("lie: cochain complex exceeds dense entry limit");
      budget -= cost;
      previous = size;
    }
    for (std::size_t k = 0; k <= n; ++k) {
      auto& layer = basis_.emplace_back();
      layer.reserve(detail::choose(n,k));
      Tuple t(k);
      std::iota(t.begin(),t.end(),0);
      while (true) {
        layer.push_back(t);
        std::size_t j = k;
        while (j && t[j-1] == n-k+j-1) --j;
        if (!j) break;
        ++t[j-1];
        for (std::size_t i = j; i < k; ++i) t[i] = t[i-1]+1;
      }
    }
    for (std::size_t k = 0; k < n; ++k) {
      Matrix d(m_*basis_[k+1].size(),m_*basis_[k].size());
      for (std::size_t r = 0; r < basis_[k+1].size(); ++r) {
        const auto& t = basis_[k+1][r];
        for (std::size_t i = 0; i <= k; ++i) {
          Tuple omit = t;
          omit.erase(omit.begin()+i);
          if (!v.action[t[i]].is_zero()) {
            // (-1)^i rho(x_i) omega(..., omit i, ...)
            const auto col = index(k,omit);
            for (std::size_t a = 0; a < m_; ++a) for (std::size_t b = 0; b < m_; ++b) {
              const auto& entry = v.action[t[i]](a,b);
              d(m_*r+a,m_*col+b) += i%2 ? -entry : entry;
            }
          }
          for (std::size_t j = i+1; j <= k; ++j) {
            Tuple rest = omit;
            rest.erase(rest.begin()+(j-1));
            for (std::size_t h = 0; h < n; ++h) {
              const auto& c = g.constant(t[i],t[j],h);
              if (c.is_zero()) continue;
              // (-1)^(i+j) omega([x_i,x_j], ...). Moving e_h from
              // the front to its ordered slot contributes the last sign.
              const auto p = std::lower_bound(rest.begin(),rest.end(),h);
              if (p != rest.end() && *p == h) continue;
              const bool negative = (i+j+(p-rest.begin()))%2;
              auto args = rest;
              args.insert(args.begin()+(p-rest.begin()),h);
              const auto col = index(k,args);
              for (std::size_t a = 0; a < m_; ++a) d(m_*r+a,m_*col+a) += negative ? -c : c;
            }
          }
        }
      }
      maps_.push_back(std::move(d));
    }
    maps_.emplace_back(0,m_);  // top degree maps to zero
  }

  const std::vector<Tuple>& tuples(std::size_t k) const { return basis_.at(k); }
  const Matrix& differential(std::size_t k) const { return maps_.at(k); }

  Vector apply(std::size_t k, const Vector& x) const {
    const auto& d = differential(k);
    if (x.size() != d.cols) throw std::invalid_argument("lie: wrong cochain dimension");
    Matrix a(x.size(),1);
    a.a = x;
    return (d*a).a;
  }

  Tuple betti_numbers() const {
    Tuple result;
    std::size_t previous = 0;
    for (const auto& d : maps_) {
      const auto current = d.rank();
      result.push_back(d.cols-previous-current);
      previous = current;
    }
    return result;
  }

  Cohomology cohomology(std::size_t k) const {
    auto cycles = detail::kernel(differential(k));
    auto boundaries = k ? detail::image(differential(k-1)) : Matrix(cycles.rows,0);
    auto pivots = detail::join(boundaries,cycles).echelon();
    Tuple chosen;
    for (auto j : pivots) if (j >= boundaries.cols) chosen.push_back(j-boundaries.cols);
    auto reps = detail::columns(cycles,chosen);
    return {std::move(cycles),std::move(boundaries),std::move(reps)};
  }

  Vector wedge(std::size_t p, const Vector& x, std::size_t q, const Vector& y) const {
    if (!scalar_ || x.size() != tuples(p).size() || y.size() != tuples(q).size())
      throw std::invalid_argument("lie: wedge needs scalar cochains with trivial action");
    if (p+q >= basis_.size()) return {};
    Vector result(basis_[p+q].size());
    for (std::size_t i = 0; i < x.size(); ++i) if (!x[i].is_zero()) {
      for (std::size_t j = 0; j < y.size(); ++j) if (!y[j].is_zero()) {
        Tuple t = basis_[p][i];
        bool odd = false;
        for (auto h : basis_[q][j]) {
          auto pos = std::lower_bound(t.begin(),t.end(),h);
          if (pos != t.end() && *pos == h) break;
          if ((t.end()-pos)%2) odd = !odd;
          t.insert(pos,h);
        }
        if (t.size() == p+q) result[index(p+q,t)] += odd ? -(x[i]*y[j]) : x[i]*y[j];
      }
    }
    return result;
  }

 private:
  std::size_t m_;
  bool scalar_;
  std::vector<std::vector<Tuple>> basis_;
  std::vector<Matrix> maps_;

  std::size_t index(std::size_t k, const Tuple& t) const {
    const auto& b = basis_[k];
    return static_cast<std::size_t>(std::lower_bound(b.begin(),b.end(),t)-b.begin());
  }
};

}  // namespace morphe::algebra::lie
