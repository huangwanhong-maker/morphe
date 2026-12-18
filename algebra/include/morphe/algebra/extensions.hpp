// Connecting morphisms in the second variable and the degree-zero
// part of graded Ext^1 as short exact sequences. See derived.md.
#pragma once

#include <morphe/algebra/derived.hpp>

namespace morphe::algebra::ideals {

struct ShortExact {
  GradedModule sub, middle, quotient;
  ModuleMap inclusion, projection;
};

inline void check_short_exact(const ShortExact& e, ModuleOptions options = {}) {
  using module_detail::require;
  require(exact_at(e.sub, e.middle, e.quotient, e.inclusion, e.projection, options), "extension: not exact in middle");
  auto ker = module_pullback(e.inclusion, e.middle.relations(), options);
  require(resolution_detail::belongs(ker.left, module_groebner(e.sub.relations(), options)),
          "extension: first map is not injective");
  auto image = graded_detail::join(e.projection, e.quotient.relations());
  require(resolution_detail::belongs(e.quotient.identity(), module_groebner(image, options)),
          "extension: last map is not surjective");
}

// From Tor_i(M,C) to Tor_{i-1}(M,A), or Ext^i(M,C) to Ext^{i+1}(M,A).
// Lift a cycle to B, apply the differential, then lift back along A -> B.
inline InducedMap connecting_map(Derived functor, const GradedResolution& m, const ShortExact& e, std::size_t i,
                                 ModuleOptions options = {}) {
  check_short_exact(e, options);
  bool tor = functor == Derived::tor;
  module_detail::require(!tor || i, "connecting map: Tor starts at i=1");
  if (!tor && i == std::numeric_limits<std::size_t>::max()) throw std::overflow_error("connecting map: index overflow");
  std::size_t j = tor ? i - 1 : i + 1;
  DerivedComplex a(functor, m, e.sub, options), b(functor, m, e.middle, options), c(functor, m, e.quotient, options);
  auto source = c.at(i), target = a.at(j);
  auto pre = graded_detail::lift(graded_detail::repeated(m.rank(i), e.projection), source.representatives(),
                                 c.term(i).relations(), options);
  auto d = module_compose(b.differential(i), pre);
  auto post = graded_detail::lift(graded_detail::repeated(m.rank(j), e.inclusion), d, b.term(j).relations(), options);
  auto f = target.classes_of(post);
  auto x = source.module(), y = target.module();
  check_morphism(x, y, f, options);
  return {std::move(x), std::move(y), std::move(f)};
}

namespace graded_detail {
inline Polys flatten(const ModuleMap& m) {
  Polys x;
  for (const auto& v : m.columns)
    x.insert(x.end(), v.begin(), v.end());
  return x;
}

inline ModuleMap unflatten(const Polys& x, Ring r, std::size_t rows, std::size_t cols) {
  module_detail::check(x, r, product(rows, cols));
  auto m = empty(r, rows, cols);
  for (std::size_t j = 0; j < cols; ++j)
    for (std::size_t i = 0; i < rows; ++i)
      m.columns[j][i] = x[j * rows + i];
  return m;
}

inline ModuleMap cocycle(const DerivedComplex& ext, std::size_t i, const Polys& coordinates, bool degree_zero = true) {
  require(ext.functor() == Derived::ext, "extension: expected Ext");
  auto h = ext.at(i);
  auto cls = module_groebner(h.module().relations(), ext.options()).reduce(coordinates).remainder;
  if (degree_zero) {
    auto d = homogeneous(cls, h.module().degrees());
    require(!d || !*d, "extension: expected a degree-zero class");
  }
  auto x = module_image(h.representatives(), cls);
  return unflatten(x, ext.second().ring(), ext.second().generators(), ext.first().rank(i));
}
} // namespace graded_detail

// Ext^p(B,C) times Ext^q(A,B) -> Ext^{p+q}(A,C), including all
// internal degrees. Use the unsigned comparison of resolution tails
// (Yoneda splicing). Keep the first resolution and options from 'before'.
inline Polys yoneda_product(const DerivedComplex& after, std::size_t p, const Polys& v, const DerivedComplex& before,
                            std::size_t q, const Polys& u) {
  module_detail::require(after.first().input() == before.second(), "Yoneda: different middle presentations");
  if (p > std::numeric_limits<std::size_t>::max() - q) throw std::overflow_error("Yoneda: degree overflow");
  auto f = graded_detail::cocycle(before, q, u, false);
  auto g = graded_detail::cocycle(after, p, v, false);
  if (p + q > before.length()) return {};
  auto lifted = module_compose(after.first().normalized().projection, f);
  for (std::size_t i = 1; i <= p; ++i) {
    auto defect = module_compose(lifted, before.first().differential(q + i));
    lifted = graded_detail::factor(after.first().differential(i), defect, after.options());
  }
  auto product = graded_detail::flatten(module_compose(g, lifted));
  DerivedComplex out(Derived::ext, before.first(), after.second(), before.options());
  return out.at(p + q).class_of(product);
}

// Between Hom(M,N) and the degree-zero strand of internal Ext^0(M,N).
inline Polys hom_class(const DerivedComplex& ext, const ModuleMap& f) {
  module_detail::require(ext.functor() == Derived::ext, "Hom: expected Ext");
  check_morphism(ext.first().input(), ext.second(), f, ext.options());
  auto lifted = module_compose(f, ext.first().normalized().section);
  return ext.at(0).class_of(graded_detail::flatten(lifted));
}

inline ModuleMap hom_morphism(const DerivedComplex& ext, const Polys& coordinates) {
  auto f = module_compose(graded_detail::cocycle(ext, 0, coordinates), ext.first().normalized().projection);
  check_morphism(ext.first().input(), ext.second(), f, ext.options());
  return f;
}

// Push out the first syzygy inclusion along the chosen cocycle phi.
// E = (N + F_0) / {(-phi(u),d_1(u))}. The sign makes the connecting
// homomorphism carry id_M to the requested class.
inline ShortExact make_extension(const DerivedComplex& ext, const Polys& coordinates) {
  auto phi = graded_detail::cocycle(ext, 1, coordinates);
  const auto& n = ext.second();
  const auto& m = ext.first();
  auto r = n.ring();
  auto d = m.differential(1);
  auto degrees = n.degrees();
  auto free = m.degrees(0);
  degrees.insert(degrees.end(), free.begin(), free.end());
  auto inclusion = n.identity();
  auto relations = n.relations();
  for (auto* f : {&inclusion, &relations}) {
    f->rows = degrees.size();
    for (auto& col : f->columns)
      col.resize(f->rows, Polynomial(r));
  }
  for (std::size_t j = 0; j < d.columns.size(); ++j) {
    auto v = phi.columns[j];
    for (auto& p : v)
      p = Q(-1) * p;
    v.insert(v.end(), d.columns[j].begin(), d.columns[j].end());
    relations.columns.push_back(std::move(v));
  }
  auto projection =
      graded_detail::join(graded_detail::empty(r, m.input().generators(), n.generators()), m.normalized().section);
  ShortExact e{n, GradedModule(std::move(relations), std::move(degrees)), m.input(), std::move(inclusion),
               std::move(projection)};
  check_short_exact(e, ext.options());
  return e;
}

struct ExtensionClass {
  GradedSubquotient group;
  Polys coordinates;
  std::optional<ModuleMap> splitting; // section of projection when the class vanishes
};

// Lift F_0 -> M to the middle module. Its defect on d_1 is the
// classifying cocycle. A filling of this defect supplies a splitting.
inline ExtensionClass extension_class(const ShortExact& e, ModuleOptions options = {}) {
  check_short_exact(e, options);
  DerivedComplex ext(Derived::ext, e.quotient, e.sub, options);
  const auto& m = ext.first();
  auto b = graded_detail::lift(e.projection, m.normalized().section, e.quotient.relations(), options);
  auto defect = module_compose(b, m.differential(1));
  auto phi = graded_detail::lift(e.inclusion, defect, e.middle.relations(), options);
  auto x = graded_detail::flatten(phi);
  auto group = ext.at(1);
  auto cls = group.class_of(x);
  std::optional<ModuleMap> splitting;
  if (auto fill = group.filling(x)) {
    auto r = e.sub.ring();
    auto rows = e.sub.generators(), cols = m.rank(0);
    auto size = graded_detail::product(rows, cols);
    if (fill->size() < size) throw std::logic_error("extension: incomplete filling");
    fill->resize(size, Polynomial(r));
    auto correction = graded_detail::unflatten(*fill, r, rows, cols);
    auto lifted = graded_detail::difference(b, module_compose(e.inclusion, correction));
    splitting = module_compose(lifted, m.normalized().projection);
    check_morphism(e.quotient, e.middle, *splitting, options);
    if (!same_morphism(e.quotient, e.quotient, module_compose(e.projection, *splitting), e.quotient.identity(), options))
      throw std::logic_error("extension: invalid splitting");
  }
  return {std::move(group), std::move(cls), std::move(splitting)};
}

} // namespace morphe::algebra::ideals
