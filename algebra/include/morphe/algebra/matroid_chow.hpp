// Ordinary Chow ring of a loopless matroid over Q. Feichtner--Yuzvinsky
// maximal building set presentation, including the full flat E. See
// matroid_geometry.md for the term order, degree map and conventions.
#pragma once
#include "tropical_cycles.hpp"

namespace morphe::algebra::tropical {

using Monomial = Flag; // sorted nonempty flats, with multiplicity
struct Element {
  Index grade;
  Vector coefficients; // coordinates in the standard monomial basis
  bool operator==(const Element&) const = default;
  bool zero() const {
    for (auto& x : coefficients)
      if (!x.is_zero()) return false;
    return true;
  }
};
struct RingLimits {
  Index basis = 50000;
  Index reductions = 200000;
  Index summands = 2000000;
  Index dense_entries = 1000000;
  Index flat_visits = 8000000;
};

class Chow {
  using Sparse = std::map<Index, Z>;
  Matroid m_;
  RingLimits limits_;
  std::vector<std::vector<Monomial>> bases_;
  std::map<Monomial, Index> index_;
  // Modest dense cohomology groups can still have many nonstandard
  // products. Cache only normal forms reached by actual calculations.
  mutable std::map<Monomial, Sparse> cache_;
  mutable Index work_ = 0;
  mutable Index visits_ = 0;

  void visit_flat() const {
    if (visits_ >= limits_.flat_visits) throw std::length_error("Chow: flat traversal budget exceeded");
    ++visits_;
  }

  void enumerate(Monomial& path, Mask previous) {
    auto& list = bases_[path.size()];
    if (index_.size() >= limits_.basis) throw std::length_error("Chow: basis budget exceeded");
    index_[path] = list.size();
    list.push_back(path);
    if (m_.rank() - m_.rank(previous) < 2) return;
    for (auto f : m_.flats()) {
      visit_flat();
      if (f == previous || !detail::subset(previous, f)) continue;
      auto gap = m_.rank(f) - m_.rank(previous);
      auto before = path.size();
      for (Index e = 1; e < gap; ++e) {
        path.push_back(f);
        enumerate(path, f);
      }
      path.resize(before);
    }
  }
  void charge() const {
    if (work_ >= limits_.summands) throw std::length_error("Chow: expansion budget exceeded");
    ++work_;
  }
  // If x_F^d occurs after a lower flat P (or the empty flat), with
  // d = rank(F)-rank(P), use x_P (sum_{G >= F} x_G)^d = 0. All
  // surviving replacement terms strictly raise the sum of ranks.
  Sparse expand(const Monomial& word, Index offset, Index d) const {
    const auto f = word[offset];
    Monomial base = word;
    base.erase(base.begin() + offset, base.begin() + offset + d);
    Sparse result;
    // Enumerate each multiset once, charging its multinomial factor.
    // Variables indexed by incomparable flats have zero product.
    auto visit = [&](auto&& self, const Z& factor, Index left, Mask previous) -> void {
      if (!left) {
        charge();
        auto sorted = base;
        std::sort(sorted.begin(), sorted.end());
        for (auto& [i, c] : normal(sorted))
          result[i] -= factor * c;
        return;
      }
      const auto& flats = m_.flats();
      for (auto it = std::upper_bound(flats.begin(), flats.end(), previous); it != flats.end(); ++it) {
        visit_flat();
        auto g = *it;
        if (!detail::subset(f, g) || !detail::subset(previous, g)) continue;
        bool chain = true;
        for (auto h : base)
          if (!detail::subset(h, g) && !detail::subset(g, h)) {
            chain = false;
            break;
          }
        if (!chain) continue;
        const auto old = base.size();
        for (Index j = 1; j <= left; ++j) {
          if (g == f && j == d) break; // the leading monomial itself
          base.push_back(g);
          self(self, factor * arithmetic::binomial(left, j), left - j, g);
        }
        base.resize(old);
      }
    };
    visit(visit, Z(1), d, 0);
    std::erase_if(result, [](const auto& x) { return x.second.is_zero(); });
    return result;
  }
  const Sparse& normal(const Monomial& word) const {
    static const Sparse null;
    if (word.size() > dimension()) return null;
    if (auto it = cache_.find(word); it != cache_.end()) return it->second;
    Mask previous = 0;
    Index offset = 0, excess = 0;
    for (Index i = 0, j = 0; i < word.size(); i = j) {
      auto f = word[i];
      if (!detail::subset(previous, f)) return null;
      j = i + 1;
      while (j < word.size() && word[j] == f)
        ++j;
      auto gap = m_.rank(f) - m_.rank(previous);
      if (!excess && j - i >= gap) {
        offset = i;
        excess = gap;
      }
      previous = f;
    }
    auto reduced = excess ? expand(word, offset, excess) : Sparse{{index_.at(word), 1}};
    if (cache_.size() >= limits_.reductions) throw std::length_error("Chow: reduction budget exceeded");
    return cache_.emplace(word, std::move(reduced)).first->second;
  }
  void add_word(Vector& out, const Monomial& sorted, const Q& value) const {
    if (!value.is_zero())
      for (auto& [i, z] : normal(sorted))
        out[i] += Q(z) * value;
  }

public:
  explicit Chow(Matroid m, RingLimits limits = {}) : m_(std::move(m)), limits_(limits), bases_(m_.rank()) {
    Monomial path;
    enumerate(path, 0);
  }
  const Matroid& matroid() const { return m_; }
  Index dimension() const { return m_.dimension(); }
  Index dimension(Index q) const { return q <= dimension() ? bases_[q].size() : 0; }
  std::vector<Index> hilbert() const {
    std::vector<Index> h;
    for (auto& b : bases_)
      h.push_back(b.size());
    return h;
  }
  const std::vector<Monomial>& basis(Index q) const { return bases_.at(q); }
  Index cached() const { return cache_.size(); }
  Index summands() const { return work_; }
  Index dense_budget() const { return limits_.dense_entries; }
  void check(const Element& x) const {
    detail::require(x.coefficients.size() == dimension(x.grade), "Chow: wrong coordinate length");
  }
  Element zero(Index grade) const { return {grade, Vector(dimension(grade))}; }
  Element unit() const { return {0, {1}}; }
  Element generator(Index grade, Index column) const {
    auto x = zero(grade);
    x.coefficients.at(column) = 1;
    return x;
  }
  // Accept factors in any order. The full ground set is a valid
  // variable here. Its class equals -alpha in the proper-flat ring.
  Element monomial(Monomial word) const {
    for (auto f : word)
      detail::require(f && m_.flat(f), "Chow: invalid nonempty flat");
    auto x = zero(word.size());
    if (word.size() > dimension()) return x;
    std::sort(word.begin(), word.end());
    add_word(x.coefficients, word, 1);
    return x;
  }
  Element divisor(const Heights& h) const {
    validate(m_, h);
    auto x = zero(1);
    for (auto& [f, v] : h)
      add_word(x.coefficients, {f}, v);
    return x;
  }
  Element add(Element x, const Element& y, Q factor = 1) const {
    check(x);
    check(y);
    detail::require(x.grade == y.grade, "Chow: addition across degrees");
    for (Index i = 0; i < x.coefficients.size(); ++i)
      x.coefficients[i] += factor * y.coefficients[i];
    return x;
  }
  Element product(const Element& x, const Element& y) const {
    check(x);
    check(y);
    if (x.grade > std::numeric_limits<Index>::max() - y.grade) throw std::length_error("Chow: degree overflow");
    auto out = zero(x.grade + y.grade);
    if (out.grade > dimension()) return out;
    for (Index i = 0; i < x.coefficients.size(); ++i)
      if (!x.coefficients[i].is_zero())
        for (Index j = 0; j < y.coefficients.size(); ++j)
          if (!y.coefficients[j].is_zero()) {
            const auto& a = bases_[x.grade][i];
            const auto& b = bases_[y.grade][j];
            Monomial sorted(out.grade);
            std::merge(a.begin(), a.end(), b.begin(), b.end(), sorted.begin());
            add_word(out.coefficients, sorted, x.coefficients[i] * y.coefficients[j]);
          }
    return out;
  }
  Element power(Element x, Index e) const {
    check(x);
    auto p = unit();
    while (e) {
      if (e & 1) p = product(p, x);
      e >>= 1;
      if (e) x = product(x, x);
    }
    return p;
  }
  Q degree(const Element& x) const {
    check(x);
    detail::require(x.grade == dimension(), "Chow: degree is defined on the top graded component");
    // Top basis x_E^d = (-alpha)^d, deg(alpha^d)=1.
    return dimension() % 2 ? -x.coefficients.front() : x.coefficients.front();
  }
  Matrix multiplication(const Element& x, Index source) const {
    check(x);
    detail::require(source <= dimension(), "Chow: invalid multiplication domain");
    if (x.grade > std::numeric_limits<Index>::max() - source) throw std::length_error("Chow: degree overflow");
    auto rows = dimension(source + x.grade), cols = dimension(source);
    arrangements::detail::dense(rows, cols, limits_.dense_entries);
    Matrix out(rows, cols);
    if (rows)
      for (Index i = 0; i < cols; ++i) {
        auto y = product(x, generator(source, i));
        for (Index j = 0; j < rows; ++j)
          out(j, i) = y.coefficients[j];
      }
    return out;
  }
  Matrix pairing(Index q) const {
    detail::require(q <= dimension(), "Chow: invalid pairing degree");
    auto r = dimension() - q;
    arrangements::detail::dense(dimension(q), dimension(r), limits_.dense_entries);
    Matrix a(dimension(q), dimension(r));
    for (Index i = 0; i < a.rows; ++i)
      for (Index j = 0; j < a.cols; ++j) {
        auto word = basis(q)[i];
        auto& second = basis(r)[j];
        word.insert(word.end(), second.begin(), second.end());
        a(i, j) = degree(monomial(std::move(word)));
      }
    return a;
  }
  Q integrate(std::span<const Heights> h) const {
    detail::require(h.size() == dimension(), "Chow: expected a top intersection");
    auto p = unit();
    for (auto& x : h)
      p = product(p, divisor(x));
    return degree(p);
  }
};

inline Vector reduced_degrees(const Chow& ring, Index label = 0) {
  auto a = ring.divisor(alpha(ring.matroid(), label)), b = ring.divisor(beta(ring.matroid(), label));
  Vector mu;
  for (Index j = 0; j <= ring.dimension(); ++j) {
    auto x = ring.product(ring.power(a, ring.dimension() - j), ring.power(b, j));
    mu.push_back(ring.degree(x));
  }
  return mu;
}
} // namespace morphe::algebra::tropical
