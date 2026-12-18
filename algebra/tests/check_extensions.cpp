#include "resolution_common.hpp"
#include <morphe/algebra/extensions.hpp>

namespace {
ShortExact small(Ring r) {
  auto x = Polynomial::variable(r, 0), y = Polynomial::variable(r, 1), one = Polynomial(r, 1);
  return {graded_quotient(r, {x, y}, 1),
          graded_quotient(r, {x * x, y}),
          graded_quotient(r, {x, y}),
          {r, 1, {{x}}},
          {r, 1, {{one}}}};
}

bool long_exact(const GradedModule& m, const ShortExact& e, Derived op) {
  DerivedComplex a(op, m, e.sub), b(op, m, e.middle), c(op, m, e.quotient);
  std::vector<InducedMap> sequence;
  bool tor = op == Derived::tor;
  std::size_t n = a.length();
  for (std::size_t j = 0; j <= n; ++j) {
    auto i = tor ? n - j : j;
    if (tor && !j) sequence.push_back(connecting_map(op, a.first(), e, n + 1));
    sequence.push_back(derived_map(a, b, i, m.identity(), e.inclusion));
    sequence.push_back(derived_map(b, c, i, m.identity(), e.projection));
    if (!tor || i) sequence.push_back(connecting_map(op, a.first(), e, i));
  }
  if (tor) {
    auto last = sequence.back().target;
    sequence.push_back({last, graded_free(m.ring(), {}), ModuleMap{m.ring(), 0, std::vector<Polys>(last.generators())}});
  } else {
    auto first = sequence.front().source;
    sequence.insert(sequence.begin(),
                    InducedMap{graded_free(m.ring(), {}), first, ModuleMap{m.ring(), first.generators(), {}}});
  }
  for (std::size_t j = 1; j < sequence.size(); ++j) {
    const auto& f = sequence[j - 1];
    const auto& g = sequence[j];
    if (f.target != g.source || !exact_at(f.source, g.source, g.target, f.matrix, g.matrix)) return false;
  }
  return true;
}

void sequences(Suite& s) {
  Ring r{2};
  auto x = Polynomial::variable(r, 0), y = Polynomial::variable(r, 1), one = Polynomial(r, 1), o = Polynomial(r);
  auto e = small(r);
  auto k = e.quotient, fat = graded_quotient(r, {x * x, x * y, y * y});
  s.require("residue-field long exact Tor including endpoints", long_exact(k, e, Derived::tor));
  s.require("residue-field long exact Ext including endpoints", long_exact(k, e, Derived::ext));
  s.require("non-Koszul long exact Tor", long_exact(fat, e, Derived::tor));
  s.require("non-Koszul long exact Ext", long_exact(fat, e, Derived::ext));
  auto m = GradedResolution(k);
  auto t1 = connecting_map(Derived::tor, m, e, 1), t2 = connecting_map(Derived::tor, m, e, 2);
  s.require("connecting Tor first two dimensions", t1.source.generators() == 2 && t1.target.generators() == 1 &&
                                                       t2.source.generators() == 1 && t2.target.generators() == 2);
  s.require("connecting maps detect nonsplit extension", !zero_map(t1.matrix) && !zero_map(t2.matrix));
  auto classified = extension_class(e);
  s.require("double point class nonzero", !classified.splitting && !zero_vector(classified.coordinates));
  DerivedComplex end(Derived::ext, k, k);
  auto id = hom_class(end, k.identity());
  auto boundary = connecting_map(Derived::ext, m, e, 0);
  s.require("boundary of identity is extension class", boundary.apply(id) == classified.coordinates);
  auto reconstructed = make_extension(DerivedComplex(Derived::ext, k, e.sub), classified.coordinates);
  s.require("recover class of a double point", extension_class(reconstructed).coordinates == classified.coordinates);
  s.require("reconstructed middle module", GradedResolution(reconstructed.middle).dimension_at(0) == 1 &&
                                               GradedResolution(reconstructed.middle).dimension_at(1) == 1 &&
                                               GradedResolution(reconstructed.middle).dimension_at(2) == 0);
  // The chosen lift of the free term is u. Its defect x*u=x*v forces
  // a nontrivial correction, giving the section 1 -> u-v.
  auto free = graded_free(r, {0});
  ShortExact split{
      free, GradedModule({r, 2, {{x, o - x}}}), graded_quotient(r, {x}), {r, 2, {{o, one}}}, {r, 1, {{one}, {o}}}};
  auto result = extension_class(split);
  s.require("split middle with a nonzero cocycle representative", result.splitting && zero_vector(result.coordinates));
  s.require("explicit correction to the lift",
            result.splitting && result.splitting->columns == std::vector<Polys>{{one, o - one}});
  s.require("verified section", result.splitting && same_morphism(split.quotient, split.quotient,
                                                                  module_compose(split.projection, *result.splitting),
                                                                  split.quotient.identity()));
  auto trivial = make_extension(DerivedComplex(Derived::ext, free, free), {});
  s.require("free quotient automatically splits", extension_class(trivial).splitting.has_value());
  auto z = graded_free(r, {});
  s.require("zero module in extension",
            extension_class(make_extension(DerivedComplex(Derived::ext, k, z), {})).splitting.has_value());
  s.require("reject zero Tor connecting index", rejects([&] { connecting_map(Derived::tor, m, e, 0); }));
  s.require("reject enormous connecting index", rejects<std::overflow_error>([&] {
              connecting_map(Derived::ext, m, e, std::numeric_limits<std::size_t>::max());
            }));
  auto bad = e;
  bad.inclusion.columns[0][0] = o;
  s.require("reject nonexact middle", rejects([&] { extension_class(bad); }));
  ShortExact not_monic{k, k, k, {r, 1, {{o}}}, k.identity()};
  s.require("reject noninjective inclusion", rejects([&] { extension_class(not_monic); }));
  ShortExact not_epic{k, k, k, k.identity(), {r, 1, {{o}}}};
  s.require("reject nonsurjective projection", rejects([&] { check_short_exact(not_epic); }));
  s.require("reject nonzero internal degree for graded extension", rejects([&] { make_extension(end, {one, o}); }));
  s.require("reject malformed class", rejects([&] { make_extension(end, {one}); }));
}

void classified_families(Suite& s) {
  Ring r{2};
  auto x = Polynomial::variable(r, 0), y = Polynomial::variable(r, 1), o = Polynomial(r), one = Polynomial(r, 1);
  auto k = graded_quotient(r, {x, y}), a = graded_quotient(r, {x, y}, 1);
  DerivedComplex classes(Derived::ext, k, a), end(Derived::ext, k, k);
  bool exact = true, recognized = true, splittings = true, connecting = true;
  for (int i = -2; i <= 2; ++i)
    for (int j = -2; j <= 2; ++j) {
      Polys eta{Polynomial(r, i), Polynomial(r, j)};
      auto e = make_extension(classes, eta);
      auto got = extension_class(e);
      recognized &= got.coordinates == eta;
      splittings &= got.splitting.has_value() == (!i && !j);
      exact &= GradedResolution(e.middle).minimal().generators() == (!i && !j ? 2 : 1);
      auto delta = connecting_map(Derived::ext, end.first(), e, 1);
      for (const auto& u : end.at(1).module().identity().columns)
        connecting &= delta.apply(u) == yoneda_product(classes, 1, eta, end, 1, u);
    }
  s.require("25 graded extension classes round-trip", recognized);
  s.require("only the origin splits", splittings);
  s.require("minimal middle presentation distinguishes direct sum", exact);
  s.require("positive-degree connecting map agrees with Yoneda splicing", connecting);

  auto redundant = GradedModule({r, 2, {{x, one}, {y, o}, {x, o}}}, {0, 1});
  DerivedComplex h(Derived::ext, redundant, k);
  ModuleMap p{r, 1, {{one}, {o}}};
  auto f = hom_morphism(h, hom_class(h, p));
  s.require("Hom round trip with nonminimal presentation", same_morphism(redundant, k, p, f));
  DerivedComplex q(Derived::ext, redundant, a);
  auto e = make_extension(q, {one, one});
  s.require("pushout onto redundant presentation", extension_class(e).coordinates == Polys{one, one});
  s.require("Hom excludes internal degree one", rejects([&] { hom_morphism(q, {one}); }));
  s.require("Hom requires Ext functor", rejects([&] { hom_class(DerivedComplex(Derived::tor, k, k), k.identity()); }));
}

void products(Suite& s) {
  Ring r{3};
  auto x = Polynomial::variable(r, 0), y = Polynomial::variable(r, 1), z = Polynomial::variable(r, 2),
       one = Polynomial(r, 1), o = Polynomial(r);
  auto k = graded_quotient(r, {x, y, z});
  DerivedComplex e(Derived::ext, k, k);
  Polys a{one, o, o}, b{o, one, o}, c{o, o, one};
  auto ab = yoneda_product(e, 1, a, e, 1, b), ba = yoneda_product(e, 1, b, e, 1, a);
  bool opposite = true;
  for (std::size_t i = 0; i < ab.size(); ++i)
    opposite &= (ab[i] + ba[i]).is_zero();
  s.require("nonzero anticommuting exterior generators", opposite && !zero_vector(ab));
  s.require("degree-one square vanishes", zero_vector(yoneda_product(e, 1, a, e, 1, a)));
  auto left = yoneda_product(e, 2, ab, e, 1, c), right = yoneda_product(e, 1, a, e, 2, yoneda_product(e, 1, b, e, 1, c));
  s.require("associative nonzero top product", left == right && !zero_vector(left));
  s.require("product above projective dimension", yoneda_product(e, 3, left, e, 1, c).empty());
  auto unit = hom_class(e, k.identity());
  s.require("Yoneda units on either side",
            yoneda_product(e, 0, unit, e, 1, b) == b && yoneda_product(e, 1, b, e, 0, unit) == b);
  s.require("Yoneda factors through quotient relations", yoneda_product(e, 1, {one + x, y, z}, e, 1, b) == ab);
  auto free = graded_free(r, {0, 0});
  DerivedComplex end(Derived::ext, free, free);
  ModuleMap f{r, 2, {{one, o}, {one, one}}}, g{r, 2, {{one, one}, {o, one}}};
  auto fg = yoneda_product(end, 0, hom_class(end, f), end, 0, hom_class(end, g));
  s.require("noncommuting Hom product keeps composition order",
            hom_morphism(end, fg) == module_compose(f, g) && hom_morphism(end, fg) != module_compose(g, f));
  s.require("Yoneda rejects mismatching middle", rejects([&] { yoneda_product(e, 0, unit, end, 0, fg); }));
  s.require("Yoneda degree overflow", rejects<std::overflow_error>([&] {
              yoneda_product(e, std::numeric_limits<std::size_t>::max(), {}, e, 1, a);
            }));
}
} // namespace

int main() {
  Suite s;
  sequences(s);
  classified_families(s);
  products(s);
  return s.done();
}
