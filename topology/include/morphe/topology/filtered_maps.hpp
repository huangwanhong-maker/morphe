// Degree-preserving filtered chain maps and the integral cone sequence.
#pragma once
#include <morphe/topology/spectral_sequence.hpp>

#include <array>

namespace morphe::topology::integral {

using Components = algebra::chain_maps::Maps;

// H_k(A) -> H_k(B) -> H_k(Cone f) -> H_(k-1)(A) -> H_(k-1)(B).
// Column coordinates in the five presentations, in this order.
struct ConeSequence {
  std::array<Presentation, 5> terms;
  std::array<Matrix, 4> arrows;
};

// Exactness at the three internal terms, over Z including finite parts.
// This checks the displayed algebraic sequence. Attachment to a
// particular input map requires checking the chain inclusions as well.
inline bool exact(const ConeSequence& sequence) {
  for (Index j = 0; j < 4; ++j) {
    const auto& a = sequence.terms[j].group;
    const auto& b = sequence.terms[j + 1].group;
    const auto& f = sequence.arrows[j];
    if (a.generators() > 384 || b.generators() > 384 || !detail::shape(f, b.generators(), a.generators()) ||
        !b.zero(f * a.relations()))
      return false;
    if (!j) continue;
    auto ker = Homomorphism(a, b, f).kernel().inclusion;
    auto im = detail::join(sequence.arrows[j - 1], a.relations());
    if (!Submodule(ker).contains(im) || !Submodule(im).contains(ker)) return false;
  }
  return true;
}

class FilteredMap {
  FilteredChains a_, b_;
  Components f_;

  void check_degree(Index k) const {
    if (k >= f_.size()) throw std::out_of_range("filtered map degree exceeds both complexes");
  }
  static Presentation group(const FilteredChains& c, Index p, Index k) {
    return k > c.dimension() ? detail::absent(0) : c.homology(k, p);
  }

public:
  FilteredMap(FilteredChains source, FilteredChains target, Components components)
      : a_(std::move(source)), b_(std::move(target)), f_(std::move(components)) {
    if (a_.events() != b_.events()) throw std::invalid_argument("filtered maps require a common event grid");
    algebra::chain_maps::validate(a_.chains(), b_.chains(), f_);
    for (Index k = 0; k < f_.size(); ++k)
      for (Index i = 0; i < f_[k].rows; ++i)
        for (Index j = 0; j < f_[k].cols; ++j)
          if (!f_[k](i, j).is_zero() && b_.enters(k, i) > a_.enters(k, j))
            throw std::invalid_argument("chain map raises filtration");
  }
  const FilteredChains& source() const { return a_; }
  const FilteredChains& target() const { return b_; }
  const Components& components() const { return f_; }

  Arrow homology(Index p, Index k) const {
    check_degree(k);
    auto h = group(a_, p, k);
    return detail::descended(h, group(b_, p, k), f_[k] * h.cycles);
  }

  Arrow spectral(Index r, Index p, Index k) const {
    check_degree(k);
    auto x = k <= a_.dimension() ? term(a_, r, p, k) : detail::absent(0);
    auto y = k <= b_.dimension() ? term(b_, r, p, k) : detail::absent(0);
    return detail::descended(x, y, f_[k] * x.cycles);
  }

  // Cone(f)_k = B_k + A_(k-1), with the inherited filtration.
  FilteredChains cone() const {
    auto c = algebra::chain_maps::cone(a_.chains(), b_.chains(), f_);
    Grades grades(c.n.size());
    for (Index k = 0; k < c.n.size(); ++k) {
      auto& labels = grades[k];
      for (Index j = 0; j < b_.width(k); ++j)
        labels.push_back(b_.events()[b_.enters(k, j) - 1]);
      if (k)
        for (Index j = 0; j < a_.width(k - 1); ++j)
          labels.push_back(a_.events()[a_.enters(k - 1, j) - 1]);
    }
    return FilteredChains(std::move(c), std::move(grades), a_.events());
  }

  ConeSequence sequence(Index p, Index k) const {
    auto d = cone();
    if (k > d.dimension()) throw std::out_of_range("degree exceeds cone");
    auto ak = group(a_, p, k), bk = group(b_, p, k), ck = d.homology(k, p);
    auto low_a = k ? group(a_, p, k - 1) : detail::absent(0);
    auto low_b = k ? group(b_, p, k - 1) : detail::absent(0);
    Matrix include(d.width(k), b_.width(k));
    for (Index j = 0; j < include.cols; ++j)
      include(j, j) = 1;
    Matrix project(low_a.cycles.rows, d.width(k));
    for (Index j = 0; j < project.rows; ++j)
      project(j, b_.width(k) + j) = 1;
    auto first = k < f_.size() ? bk.coordinates(f_[k] * ak.cycles) : Matrix(0, 0);
    auto second = ck.coordinates(include * bk.cycles);
    auto third = low_a.coordinates(project * ck.cycles);
    auto last = k ? low_b.coordinates(f_[k - 1] * low_a.cycles) : Matrix(0, 0);
    ConeSequence seq{{std::move(ak), std::move(bk), std::move(ck), std::move(low_a), std::move(low_b)},
                     {std::move(first), std::move(second), std::move(third), std::move(last)}};
    if (!exact(seq)) throw std::logic_error("cone sequence failed exactness");
    return seq;
  }
};
} // namespace morphe::topology::integral
