// Tor_i and internally graded Ext^i over a polynomial ring over Q.
// Return presentations, not only strand dimensions. See derived.md.
#pragma once

#include <morphe/algebra/comparison.hpp>

namespace morphe::algebra::ideals {

enum class Derived { tor, ext };

namespace graded_detail {

inline std::size_t product(std::size_t a, std::size_t b) {
  if (b && a > std::numeric_limits<std::size_t>::max() / b) throw std::length_error("derived: rank product overflow");
  return a * b;
}

inline ModuleMap transpose(const ModuleMap& a) {
  auto t = empty(a.ring, a.columns.size(), a.rows);
  for (std::size_t j = 0; j < a.columns.size(); ++j)
    for (std::size_t i = 0; i < a.rows; ++i)
      t.columns[i][j] = a.columns[j][i];
  return t;
}

// A acts on the outer free index. B acts inside each block.
inline ModuleMap blocks(const ModuleMap& a, const ModuleMap& b) {
  module_detail::check(a);
  module_detail::check(b);
  require(a.ring == b.ring, "derived: different rings");
  auto m = empty(a.ring, product(a.rows, b.rows), product(a.columns.size(), b.columns.size()));
  for (std::size_t i = 0; i < a.columns.size(); ++i)
    for (std::size_t j = 0; j < b.columns.size(); ++j) {
      auto& col = m.columns[i * b.columns.size() + j];
      for (std::size_t s = 0; s < a.rows; ++s)
        if (!a.columns[i][s].is_zero())
          for (std::size_t t = 0; t < b.rows; ++t)
            if (!b.columns[j][t].is_zero()) col[s * b.rows + t] = a.columns[i][s] * b.columns[j][t];
    }
  return m;
}

inline ModuleMap repeated(std::size_t n, const ModuleMap& f) {
  auto g = empty(f.ring, product(n, f.rows), product(n, f.columns.size()));
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < f.columns.size(); ++j)
      for (std::size_t k = 0; k < f.rows; ++k)
        g.columns[i * f.columns.size() + j][i * f.rows + k] = f.columns[j][k];
  return g;
}

} // namespace graded_detail

// Resolve the first argument once. In both constructions the degree-i
// term is a direct sum of shifted copies of the second presentation.
// No finite-dimensional or internal-degree cutoffs are assumed.
class DerivedComplex {
  Derived functor_;
  GradedResolution first_;
  GradedModule second_;
  ModuleOptions options_;

public:
  DerivedComplex(Derived functor, GradedResolution first, GradedModule second, ModuleOptions options = {})
      : functor_(functor), first_(std::move(first)), second_(std::move(second)), options_(options) {
    module_detail::require(functor == Derived::tor || functor == Derived::ext, "derived: invalid functor");
    module_detail::require(first_.input().ring() == second_.ring(), "derived: different rings");
    module_detail::check(options.order);
  }

  DerivedComplex(Derived functor, GradedModule first, GradedModule second, ModuleOptions options = {})
      : DerivedComplex(functor, GradedResolution(std::move(first), options), std::move(second), options) {}

  Derived functor() const { return functor_; }
  const GradedResolution& first() const { return first_; }
  const GradedModule& second() const { return second_; }
  ModuleOptions options() const { return options_; }
  std::size_t length() const { return first_.length(); }

  GradedModule term(std::size_t i) const {
    Degrees degrees;
    for (Degree d : first_.degrees(i))
      for (Degree e : second_.degrees())
        degrees.push_back(functor_ == Derived::tor ? graded_detail::add(e, d) : graded_detail::subtract(e, d));
    return GradedModule(graded_detail::repeated(first_.rank(i), second_.relations()), std::move(degrees));
  }

  // Outgoing boundary for Tor, outgoing coboundary for Ext.
  ModuleMap differential(std::size_t i) const {
    if (functor_ == Derived::ext && i > length()) return {second_.ring(), 0, {}};
    auto d = functor_ == Derived::tor ? first_.differential(i) : graded_detail::transpose(first_.differential(i + 1));
    return graded_detail::blocks(d, second_.identity());
  }

  GradedSubquotient at(std::size_t i) const {
    auto middle = term(i);
    auto r = second_.ring();
    bool tor = functor_ == Derived::tor;
    if (i > length()) {
      auto incoming = !tor && i - 1 == length() ? differential(i - 1) : ModuleMap{r, 0, {}};
      return GradedSubquotient(middle, {r, 0, {}}, incoming, options_);
    }
    auto target = tor && !i ? graded_free(r, {}) : term(tor ? i - 1 : i + 1);
    auto incoming = !tor && !i ? ModuleMap{r, middle.generators(), {}} : differential(tor ? i + 1 : i - 1);
    auto cycles = module_pullback(differential(i), target.relations(), options_).left;
    return GradedSubquotient(middle, cycles, incoming, options_);
  }
};

inline GradedSubquotient tor(std::size_t i, GradedModule a, GradedModule b, ModuleOptions options = {}) {
  return DerivedComplex(Derived::tor, std::move(a), std::move(b), options).at(i);
}

inline GradedSubquotient ext(std::size_t i, GradedModule a, GradedModule b, ModuleOptions options = {}) {
  return DerivedComplex(Derived::ext, std::move(a), std::move(b), options).at(i);
}

struct InducedMap {
  GradedModule source;
  GradedModule target;
  ModuleMap matrix;
  Polys apply(const Polys& x, ModuleOptions options = {}) const {
    check_morphism(source, target, matrix, options);
    return module_groebner(target.relations(), options).reduce(module_image(matrix, x)).remainder;
  }
};

// A first-slot map is covariant for Tor and contravariant for Ext.
// Use an explicit lift when checking independence of comparison choices.
inline InducedMap induced_from_lift(const DerivedComplex& source, const DerivedComplex& target, std::size_t i,
                                    const ModuleMap& first, const ModuleMap& second, const Comparison& lift) {
  auto options = target.options();
  module_detail::require(source.functor() == target.functor(), "derived map: unequal functors");
  bool tor = source.functor() == Derived::tor;
  const auto& a = tor ? source.first() : target.first();
  const auto& b = tor ? target.first() : source.first();
  module_detail::require(verify_comparison(a, b, first, lift, options), "derived map: invalid comparison");
  check_morphism(source.second(), target.second(), second, options);
  auto left = i < lift.size() ? lift[i] : graded_detail::empty(first.ring, b.rank(i), 0);
  if (!tor) left = graded_detail::transpose(left);
  auto action = graded_detail::blocks(left, second);
  auto domain = source.at(i);
  auto codomain = target.at(i);
  auto f = codomain.classes_of(module_compose(action, domain.representatives()));
  auto x = domain.module(), y = codomain.module();
  check_morphism(x, y, f, options);
  return {std::move(x), std::move(y), std::move(f)};
}

inline InducedMap derived_map(const DerivedComplex& source, const DerivedComplex& target, std::size_t i,
                              const ModuleMap& first, const ModuleMap& second) {
  module_detail::require(source.functor() == target.functor(), "derived map: unequal functors");
  bool tor = source.functor() == Derived::tor;
  auto lift =
      lift_morphism(tor ? source.first() : target.first(), tor ? target.first() : source.first(), first, target.options());
  return induced_from_lift(source, target, i, first, second, lift);
}

} // namespace morphe::algebra::ideals
