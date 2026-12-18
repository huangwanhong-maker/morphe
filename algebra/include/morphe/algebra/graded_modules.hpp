// Finitely presented, Z-graded modules over Q[x_1,...,x_n]. Morphisms
// preserve internal degree. Free matrices act on columns. See derived.md.
#pragma once

#include <morphe/algebra/resolutions.hpp>

#include <algorithm>
#include <cstdint>
#include <limits>
#include <optional>
#include <utility>
#include <vector>

namespace morphe::algebra::ideals {

using Degree = std::int64_t;
using Degrees = std::vector<Degree>;

namespace graded_detail {
using module_detail::require;

inline Degree add(Degree a, Degree b) {
  constexpr auto hi = std::numeric_limits<Degree>::max(), lo = std::numeric_limits<Degree>::min();
  if ((b > 0 && a > hi - b) || (b < 0 && a < lo - b)) throw std::overflow_error("graded degree addition overflow");
  return a + b;
}
inline Degree subtract(Degree a, Degree b) {
  constexpr auto hi = std::numeric_limits<Degree>::max(), lo = std::numeric_limits<Degree>::min();
  if ((b > 0 && a < lo + b) || (b < 0 && a > hi + b)) throw std::overflow_error("graded degree subtraction overflow");
  return a - b;
}
inline Degree signed_degree(std::size_t x) {
  if (!std::in_range<Degree>(x)) throw std::overflow_error("degree exceeds signed range");
  return static_cast<Degree>(x);
}

inline std::optional<Degree> homogeneous(const Polys& x, const Degrees& degrees) {
  require(x.size() == degrees.size(), "graded module: wrong coordinate count");
  std::optional<Degree> degree;
  for (std::size_t i = 0; i < x.size(); ++i)
    for (const auto& [m, c] : x[i].terms()) {
      Degree d = add(degrees[i], signed_degree(total_degree(m)));
      require(!degree || *degree == d, "graded module: inhomogeneous column");
      degree = d;
    }
  return degree;
}

inline void map_shape(const ModuleMap& f, Ring ring, const Degrees& source, const Degrees& target) {
  module_detail::check(f);
  require(f.ring == ring && f.rows == target.size() && f.columns.size() == source.size(),
          "graded module: wrong morphism dimensions or ring");
  for (std::size_t j = 0; j < source.size(); ++j) {
    auto d = homogeneous(f.columns[j], target);
    require(!d || *d == source[j], "graded module: map changes degree");
  }
}

inline ModuleMap empty(Ring ring, std::size_t rows, std::size_t cols) {
  ModuleMap m{ring, rows, {}};
  if (cols) m.columns.assign(cols, Polys(rows, Polynomial(ring)));
  return m;
}
inline ModuleMap join(ModuleMap a, const ModuleMap& b) {
  require(a.rows == b.rows && a.ring == b.ring, "graded module: incompatible generators");
  a.columns.insert(a.columns.end(), b.columns.begin(), b.columns.end());
  return a;
}
inline ModuleMap difference(ModuleMap a, const ModuleMap& b) {
  module_detail::check(a);
  module_detail::check(b);
  require(a.ring == b.ring && a.rows == b.rows && a.columns.size() == b.columns.size(),
          "graded module: subtraction mismatch");
  for (std::size_t j = 0; j < a.columns.size(); ++j)
    a.columns[j] = module_detail::subtract(std::move(a.columns[j]), b.columns[j]);
  return a;
}

// Solve a*x=b modulo im relations, one column at a time. The lifts in
// the completed basis return coefficients in the original source.
inline ModuleMap lift(const ModuleMap& a, const ModuleMap& b, const ModuleMap& relations, ModuleOptions options) {
  module_detail::check(a);
  module_detail::check(b);
  require(a.ring == b.ring && a.rows == b.rows, "graded module: incompatible lift");
  auto basis = module_groebner(join(a, relations), options);
  ModuleMap x{a.ring, a.columns.size(), {}};
  for (const auto& v : b.columns) {
    auto d = basis.reduce(v);
    require(module_detail::zero(d.remainder), "graded module: no lift exists");
    d.coefficients.erase(d.coefficients.begin() + static_cast<std::ptrdiff_t>(x.rows), d.coefficients.end());
    x.columns.push_back(std::move(d.coefficients));
  }
  return x;
}
} // namespace graded_detail

class GradedModule {
  ModuleMap relations_;
  Degrees degrees_;

public:
  explicit GradedModule(ModuleMap relations, Degrees degrees = {})
      : relations_(std::move(relations)), degrees_(std::move(degrees)) {
    module_detail::check(relations_);
    if (degrees_.empty()) degrees_.resize(relations_.rows);
    module_detail::require(degrees_.size() == relations_.rows, "graded module: expected one degree per generator");
    for (const auto& v : relations_.columns)
      graded_detail::homogeneous(v, degrees_);
  }

  Ring ring() const { return relations_.ring; }
  std::size_t generators() const { return degrees_.size(); }
  const Degrees& degrees() const { return degrees_; }
  const ModuleMap& relations() const { return relations_; }
  ModuleMap identity() const { return resolution_detail::identity(ring(), generators()); }
  bool operator==(const GradedModule&) const = default; // equality of presentations
};

inline GradedModule graded_free(Ring r, Degrees degrees) {
  const auto rank = degrees.size();
  return GradedModule({r, rank, {}}, std::move(degrees));
}

inline GradedModule graded_quotient(Ring r, const Polys& ideal, Degree shift = 0) {
  return GradedModule(ideal_presentation(r, ideal), {shift});
}

inline void check_morphism(const GradedModule& a, const GradedModule& b, const ModuleMap& f, ModuleOptions options = {}) {
  module_detail::require(a.ring() == b.ring(), "graded morphism: different rings");
  graded_detail::map_shape(f, a.ring(), a.degrees(), b.degrees());
  auto images = module_compose(f, a.relations());
  module_detail::require(resolution_detail::belongs(images, module_groebner(b.relations(), options)),
                         "graded morphism: relations do not descend");
}

inline bool same_morphism(const GradedModule& a, const GradedModule& b, const ModuleMap& f, const ModuleMap& g,
                          ModuleOptions options = {}) {
  check_morphism(a, b, f, options);
  check_morphism(a, b, g, options);
  return resolution_detail::belongs(graded_detail::difference(f, g), module_groebner(b.relations(), options));
}

// im(a->b) = ker(b->c) in the presented middle module, including both
// relation lattices. Tests both inclusions even for nonminimal input.
inline bool exact_at(const GradedModule& a, const GradedModule& b, const GradedModule& c, const ModuleMap& f,
                     const ModuleMap& g, ModuleOptions options = {}) {
  check_morphism(a, b, f, options);
  check_morphism(b, c, g, options);
  if (!resolution_detail::belongs(module_compose(g, f), module_groebner(c.relations(), options))) return false;
  auto cycles = module_pullback(g, c.relations(), options).left;
  return resolution_detail::belongs(cycles, module_groebner(graded_detail::join(f, b.relations()), options));
}

// Translate all generators by a common offset before using the existing
// nonnegative-shift resolution algorithm. Restore it on every free term.
class GradedResolution {
  GradedModule input_;
  Degree offset_;
  FreeResolution resolution_;

public:
  explicit GradedResolution(GradedModule input, ModuleOptions options = {})
      : input_(std::move(input)),
        offset_(input_.generators() ? *std::min_element(input_.degrees().begin(), input_.degrees().end()) : 0) {
    Shifts shifts;
    for (Degree d : input_.degrees()) {
      auto shifted = graded_detail::subtract(d, offset_);
      if (!std::in_range<std::size_t>(shifted)) throw std::overflow_error("graded resolution: degree range too wide");
      shifts.push_back(static_cast<std::size_t>(shifted));
    }
    resolution_ = minimal_resolution(input_.relations(), std::move(shifts), options);
    for (const auto& term : resolution_.shifts)
      for (auto j : term)
        graded_detail::add(offset_, graded_detail::signed_degree(j));
  }
  const GradedModule& input() const { return input_; }
  const FreeResolution& normalized() const { return resolution_; }
  Degree offset() const { return offset_; }
  std::size_t length() const { return resolution_.differentials.size(); }
  std::size_t rank(std::size_t i) const { return i > length() ? 0 : resolution_.shifts[i].size(); }
  Degrees degrees(std::size_t i) const {
    Degrees answer;
    if (i <= length())
      for (auto j : resolution_.shifts[i])
        answer.push_back(graded_detail::add(offset_, graded_detail::signed_degree(j)));
    return answer;
  }
  ModuleMap differential(std::size_t i) const {
    if (i == 0) return graded_detail::empty(input_.ring(), 0, rank(0));
    if (i > length()) return {input_.ring(), rank(i - 1), {}};
    return resolution_.differentials[i - 1];
  }
  GradedModule minimal() const { return GradedModule(differential(1), degrees(0)); }
  Z dimension_at(Degree d, std::size_t max_degree = 100000) const {
    if (d < offset_) return 0;
    auto index = graded_detail::subtract(d, offset_);
    if (!std::in_range<std::size_t>(index)) throw std::overflow_error("graded resolution: index overflow");
    return graded_invariants(resolution_, max_degree).hilbert.at(static_cast<std::size_t>(index));
  }
};

// A subquotient Z/B in free coordinates of the ambient presentation.
// Keep the actual cycles and both changes of generators. Membership
// gives class coordinates even when the original generators cancel.
class GradedSubquotient {
  ModuleMap cycles_;
  ModuleBasis boundaries_;
  GradedResolution resolution_;
  ModuleBasis classes_;
  ModuleMap representatives_;
  ModuleOrder order_;

  static GradedModule present(const GradedModule& ambient, const ModuleMap& cycles, const ModuleMap& boundaries,
                              ModuleOptions options) {
    module_detail::require(cycles.ring == ambient.ring() && cycles.rows == ambient.generators(),
                           "subquotient: wrong ambient module");
    Degrees degrees;
    for (const auto& z : cycles.columns)
      degrees.push_back(graded_detail::homogeneous(z, ambient.degrees()).value());
    auto relations = module_syzygies(cycles, options);
    for (const auto& x : boundaries.columns) {
      graded_detail::homogeneous(x, ambient.degrees());
      auto d = module_divide(x, cycles, options.order);
      module_detail::require(module_detail::zero(d.remainder), "subquotient: boundary outside cycles");
      relations.columns.push_back(std::move(d.coefficients));
    }
    return GradedModule(std::move(relations), std::move(degrees));
  }

public:
  // Cycles include all ambient relations. Boundaries are listed before
  // ambient relations in filling certificates.
  GradedSubquotient(const GradedModule& ambient, const ModuleMap& cycles, const ModuleMap& boundaries,
                    ModuleOptions options = {})
      : cycles_(module_groebner(cycles, options).elements),
        boundaries_(module_groebner(graded_detail::join(boundaries, ambient.relations()), options)),
        resolution_(present(ambient, cycles_, graded_detail::join(boundaries, ambient.relations()), options), options),
        classes_(module_groebner(resolution_.differential(1), options)),
        representatives_(module_compose(cycles_, resolution_.normalized().section)), order_(options.order) {}

  const GradedResolution& resolution() const { return resolution_; }
  GradedModule module() const { return resolution_.minimal(); }
  const ModuleMap& representatives() const { return representatives_; }
  bool is_zero() const { return !resolution_.rank(0); }
  Z dimension_at(Degree d, std::size_t limit = 100000) const { return resolution_.dimension_at(d, limit); }

  Polys class_of(const Polys& cycle) const {
    auto d = module_divide(cycle, cycles_, order_);
    module_detail::require(module_detail::zero(d.remainder), "subquotient: expected a cycle");
    auto coeff = module_image(resolution_.normalized().projection, d.coefficients);
    return classes_.reduce(coeff).remainder;
  }

  ModuleMap classes_of(const ModuleMap& cycles) const {
    module_detail::check(cycles);
    module_detail::require(cycles.ring == cycles_.ring && cycles.rows == cycles_.rows,
                           "subquotient: incompatible coordinates");
    ModuleMap result{cycles_.ring, resolution_.rank(0), {}};
    for (const auto& x : cycles.columns)
      result.columns.push_back(class_of(x));
    return result;
  }

  std::optional<Polys> filling(const Polys& x) const {
    auto d = boundaries_.reduce(x);
    if (!module_detail::zero(d.remainder)) return std::nullopt;
    return std::move(d.coefficients);
  }
};

} // namespace morphe::algebra::ideals
