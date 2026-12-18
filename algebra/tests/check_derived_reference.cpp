#include "resolution_common.hpp"
#include <morphe/algebra/derived.hpp>
#include <array>
#include <map>
#include <set>
#include <string>

namespace {
// Independent Singular homolog.lib results from derived_reference.sing.
// Tor resolves the second argument there and the first argument here.
struct Stats {
  int length, generators, section;
};
using Expected = std::array<Stats, 5>;

// Direct enumeration of standard module terms checks each strand without
// the alternating-sum calculation. Stop at the supplied finite length.
using Strands = std::map<Degree, int>;
Strands count(const GradedModule& m, int expected) {
  auto basis = module_groebner(m.relations());
  auto r = m.ring();
  Strands sizes;
  int n = 0;
  for (std::size_t i = 0; i < m.generators(); ++i) {
    std::set<Monomial> seen;
    std::vector<Monomial> stack{Monomial(r.variables)};
    while (!stack.empty()) {
      auto x = stack.back();
      stack.pop_back();
      if (!seen.insert(x).second) continue;
      Polys v(m.generators(), Polynomial(r));
      v[i] = Polynomial::term(r, x);
      if (basis.reduce(v).remainder != v) continue;
      if (++n > expected) throw std::logic_error("more standard terms than expected");
      ++sizes[m.degrees()[i] + static_cast<Degree>(total_degree(x))];
      for (std::size_t j = 0; j < x.size(); ++j) {
        ++x[j];
        stack.push_back(x);
        --x[j];
      }
    }
  }
  return sizes;
}

int total(const Strands& sizes) {
  int n = 0;
  for (const auto& entry : sizes)
    n += entry.second;
  return n;
}

std::vector<Strands> compare(Suite& s, const std::string& name, const DerivedComplex& d, const Expected& ref,
                             const Polynomial& linear) {
  std::vector<Strands> strands;
  bool dimensions = true, ranks = true, quotients = true, certified = true;
  for (std::size_t i = 0; i < ref.size(); ++i) {
    const auto h = d.at(i);
    const auto m = h.module();
    const auto series = graded_invariants(h.resolution().normalized()).hilbert;
    dimensions &= (!series.dimension || !*series.dimension) && series.multiplicity() == ref[i].length;
    auto sizes = count(m, ref[i].length);
    certified &= total(sizes) == ref[i].length;
    for (const auto& [degree, n] : sizes)
      certified &= h.dimension_at(degree) == n;
    strands.push_back(std::move(sizes));
    ranks &= m.generators() == static_cast<std::size_t>(ref[i].generators);
    auto rel = m.relations();
    for (auto v : m.identity().columns) {
      for (auto& p : v)
        p = linear * p;
      rel.columns.push_back(std::move(v));
    }
    auto cut = count(GradedModule(std::move(rel), m.degrees()), ref[i].section);
    quotients &= total(cut) == ref[i].section;
  }
  s.require(name + " lengths against Singular", dimensions);
  s.require(name + " minimal generator counts against Singular", ranks);
  s.require(name + " quotient by x+y against Singular", quotients);
  s.require(name + " Hilbert strands against standard monomial enumeration", certified);
  return strands;
}
} // namespace

int main() {
  Suite s;
  Ring r{4};
  auto x = Polynomial::variable(r, 0), y = Polynomial::variable(r, 1), z = Polynomial::variable(r, 2),
       w = Polynomial::variable(r, 3), o = Polynomial(r);
  auto a = graded_quotient(r, {x * z - y * y, x * w - y * z, y * w - z * z});
  auto b = graded_quotient(r, {x * x, x * y, y * y, z * z, w * w});
  auto c = GradedModule({r, 2, {{x, o}, {y, x}, {z, y}, {w, z}, {o, w}}});
  auto l = x + y;
  compare(s, "Tor(A,B)", {Derived::tor, a, b}, {{{7, 1, 5}, {15, 8, 13}, {8, 4, 8}, {0, 0, 0}, {0, 0, 0}}}, l);
  compare(s, "Ext(A,B)", {Derived::ext, a, b}, {{{9, 3, 8}, {16, 8, 13}, {7, 2, 5}, {0, 0, 0}, {0, 0, 0}}}, l);
  Expected balanced{{{5, 2, 3}, {21, 10, 15}, {33, 20, 27}, {23, 18, 21}, {6, 6, 6}}};
  auto left = compare(s, "Tor(C,B)", {Derived::tor, c, b, {ModuleOrder::position_first}}, balanced, l);
  compare(s, "Ext(C,B)", {Derived::ext, c, b}, {{{6, 2, 6}, {23, 13, 21}, {33, 23, 27}, {21, 15, 15}, {5, 3, 3}}}, l);
  auto right = compare(s, "Tor(B,C)", {Derived::tor, b, c}, balanced, l);
  compare(s, "Ext(B,C)", {Derived::ext, b, c}, {{{5, 2, 3}, {21, 9, 15}, {33, 16, 27}, {23, 13, 21}, {6, 4, 6}}}, l);

  // Internal degrees of the same Tor by resolving either side.
  s.require("balanced Tor including internal degrees across module orders", left == right);
  return s.done();
}
