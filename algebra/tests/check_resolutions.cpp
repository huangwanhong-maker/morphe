#include "resolution_common.hpp"

#include <morphe/algebra/resolutions.hpp>
#include <array>
#include <limits>
#include <random>

namespace {
bool complex(const FreeResolution& r) {
  for (std::size_t i = 1; i < r.differentials.size(); ++i)
    if (!zero_map(module_compose(r.differentials[i - 1], r.differentials[i]))) return false;
  return true;
}

void determinantal(Suite& s) {
  Ring ring{4};
  const auto a = Polynomial::variable(ring, 0), b = Polynomial::variable(ring, 1), c = Polynomial::variable(ring, 2),
             d = Polynomial::variable(ring, 3);
  const Polys f{a * c - b * b, a * d - b * c, b * d - c * c};
  const auto p = ideal_presentation(ring, f);
  const auto r = quotient_resolution(ring, f);
  const auto v = graded_invariants(r);
  s.require("twisted cubic resolution", r.shifts == std::vector<Shifts>{{0}, {2, 2, 2}, {3, 3}});
  s.require("twisted cubic certificate", verify_resolution(r, p));
  s.require("Hilbert-Burch composition", complex(r));
  s.require("graded Betti entries", v.betti.at(0, 0) == 1 && v.betti.at(1, 2) == 3 && v.betti.at(2, 3) == 2 &&
                                        v.betti.at(3, 0) == 0 && v.betti.at(1, 1) == 0);
  s.require("Cohen-Macaulay curve cone",
            v.depth == 2 && v.projective_dimension == 2 && v.regularity == 1 && v.hilbert.dimension == v.depth);
  s.require("curve degree", v.hilbert.multiplicity() == 3 && v.hilbert.numerator == std::vector<Z>{1, 2});
  s.require("curve Hilbert function", v.hilbert.at(100) == 301);
  const auto g = module_groebner(r.differentials[1]);
  s.require("classical syzygies span", zero_vector(g.reduce({c, Polynomial(ring) - b, a}).remainder) &&
                                           zero_vector(g.reduce({d, Polynomial(ring) - c, b}).remainder));
  auto extra = f;
  extra.insert(extra.begin(), a * f[1]);
  extra.push_back(Q(3) * f[2]);
  extra.push_back(Polynomial(ring));
  const auto alternate = quotient_resolution(ring, extra, {ModuleOrder::position_first});
  s.require("redundant ideal generators", verify_resolution(alternate, ideal_presentation(ring, extra)) &&
                                              graded_invariants(alternate).betti == v.betti);

  const Ring big{8};
  Polys x;
  for (std::size_t i = 0; i < 8; ++i)
    x.push_back(Polynomial::variable(big, i));
  Polys minors;
  for (std::size_t i = 0; i < 4; ++i)
    for (std::size_t j = i + 1; j < 4; ++j)
      minors.push_back(x[i] * x[4 + j] - x[j] * x[4 + i]);
  const auto segre = quotient_resolution(big, minors);
  const auto inv = graded_invariants(segre);
  s.require("generic two by four minors", inv.betti.at(1, 2) == 6 && inv.betti.at(2, 3) == 8 && inv.betti.at(3, 4) == 3 &&
                                              inv.projective_dimension == 3);
  s.require("Segre cone", inv.hilbert.dimension == 5 && inv.hilbert.multiplicity() == 4 && inv.regularity == 1);
  s.require("Segre certificate", complex(segre) && verify_resolution(segre, ideal_presentation(big, minors)));
}

void modules(Suite& s) {
  Ring ring{3};
  const auto x = Polynomial::variable(ring, 0), y = Polynomial::variable(ring, 1), z = Polynomial::variable(ring, 2);
  const Polynomial zero(ring), one(ring, 1);
  const ModuleMap input{ring, 2, {{x, zero}, {y, x}, {z, y}, {zero, z}}};
  const auto r = minimal_resolution(input);
  const auto v = graded_invariants(r);
  s.require("length-three higher syzygies", r.shifts == std::vector<Shifts>{{0, 0}, {1, 1, 1, 1}, {3, 3, 3, 3}, {4, 4}});
  s.require("free module resolution certificate", verify_resolution(r, input) && complex(r));
  s.require("finite length module", v.hilbert.dimension == 0 && v.hilbert.numerator == std::vector<Z>{2, 2} &&
                                        v.hilbert.multiplicity() == 4 && v.depth == 0 && v.regularity == 1);

  // Independent SymPy module generators and their own relations. The chosen
  // bases may differ, so compare spans and verify the second syzygy equation.
  const ModuleMap syz{ring,
                      4,
                      {{x * z - y * y, x * y, zero - x * x, zero},
                       {y * z, zero - x * z, zero, x * x},
                       {z * z, zero, zero - x * z, x * y},
                       {zero, z * z, zero - y * z, y * y - x * z}}};
  const ModuleMap second{ring, 4, {{z, y, zero - x, zero}, {zero, z, zero - y, x}}};
  s.require("first kernel against SymPy", module_groebner(syz).elements == module_groebner(r.differentials[1]).elements);
  s.require("second kernel against SymPy",
            module_groebner(second).elements == module_groebner(module_syzygies(syz)).elements);
  s.require("SymPy witness compositions", zero_map(module_compose(input, syz)) && zero_map(module_compose(syz, second)));

  // Cokernel of (x,1),(0,y) in R + R(-1) is R/(xy), via e_2=-x e_1.
  const ModuleMap shift{ring, 2, {{x, one}, {zero, y}}};
  const auto eliminated = minimal_resolution(shift, {0, 1});
  s.require("constant pivot drops target generator", eliminated.shifts == std::vector<Shifts>{{0}, {2}});
  s.require("cokernel projection", eliminated.projection.columns == std::vector<Polys>{{one}, {zero - x}});
  s.require("cokernel section", eliminated.section.columns == std::vector<Polys>{{one, zero}});
  s.require("shifted certificate", verify_resolution(eliminated, shift, {0, 1}));
  s.require("shifted Hilbert polynomial", graded_invariants(eliminated).hilbert.at(8) == 17);
  const ModuleMap chain{ring, 3, {{x, one, zero}, {zero, y, one}, {zero, zero, z}}};
  const auto twice = minimal_resolution(chain, {0, 1, 2});
  s.require("successive substitutions", twice.projection.columns == std::vector<Polys>{{one}, {zero - x}, {x * y}});
  s.require("successive elimination certificate",
            verify_resolution(twice, chain, {0, 1, 2}) && twice.shifts == std::vector<Shifts>{{0}, {3}});

  const ModuleMap free{ring, 2, {}};
  const auto shifted = minimal_resolution(free, {2, 5});
  const auto series = graded_invariants(shifted);
  s.require("free graded module", series.regularity == 5 && series.depth == 3 && series.projective_dimension == 0 &&
                                      series.hilbert.at(5) == 11 && verify_resolution(shifted, free, {2, 5}));
  const auto unit = quotient_resolution(ring, {x, one, y, z});
  const auto trivial = graded_invariants(unit);
  s.require("zero quotient", unit.shifts == std::vector<Shifts>{{}} && !trivial.hilbert.dimension && !trivial.depth &&
                                 !trivial.regularity && !trivial.projective_dimension && trivial.betti.degrees.empty());
  s.require("zero quotient certificate", verify_resolution(unit, ideal_presentation(ring, {one})));
  const Ring field{0};
  const auto base = quotient_resolution(field, {});
  s.require("coefficient field", graded_invariants(base).hilbert.at(0) == 1 &&
                                     graded_invariants(base).hilbert.at(1) == 0 &&
                                     verify_resolution(base, ideal_presentation(field, {})));
}

void properties(Suite& s) {
  Ring r{3};
  auto x = Polynomial::variable(r, 0), y = Polynomial::variable(r, 1), z = Polynomial::variable(r, 2);
  const auto residue = quotient_resolution(r, {x, y, z});
  s.require("Koszul ranks", residue.shifts == std::vector<Shifts>{{0}, {1, 1, 1}, {2, 2, 2}, {3}});
  s.require("residue field Betti numbers", graded_invariants(residue).regularity == 0 &&
                                               graded_invariants(residue).hilbert.numerator == std::vector<Z>{1});
  const auto complete = quotient_resolution(r, {x * x, y * y * y, z * z * z * z});
  s.require("complete intersection", complete.shifts == std::vector<Shifts>{{0}, {2, 3, 4}, {5, 6, 7}, {9}});
  s.require("complete intersection invariants",
            graded_invariants(complete).regularity == 6 && graded_invariants(complete).hilbert.multiplicity() == 24);
  const auto partial = graded_invariants(quotient_resolution(r, {x * x, x * y}));
  s.require("depth can be below dimension", partial.depth == 1 && partial.hilbert.dimension == 2);

  std::mt19937 rng(35);
  bool exact = true, identical = true, dimensions = true;
  for (int trial = 0; trial < 12; ++trial) {
    const auto number = [&] { return static_cast<int>(rng() % 3) - 1; };
    const auto lin = [&] { return Q(number()) * x + Q(number()) * y + Q(number()) * z; };
    Polys f{lin() * lin(), lin() * lin(), lin() * lin()};
    const auto free = quotient_resolution(r, f);
    const auto inv = graded_invariants(free);
    exact &= complex(free) && verify_resolution(free, ideal_presentation(r, f));
    const auto direct = hilbert_series(groebner(r, f));
    dimensions &= direct.numerator == inv.hilbert.numerator && direct.dimension == inv.hilbert.dimension;
    f.push_back(f[1] + f[2]);
    std::reverse(f.begin(), f.end());
    identical &= graded_invariants(quotient_resolution(r, f, {ModuleOrder::position_first})).betti == inv.betti;
  }
  s.require("random homogeneous exactness", exact);
  s.require("presentation and order invariance", identical);
  s.require("agreement with independent initial-ideal Hilbert series", dimensions);
}

void invalid(Suite& s) {
  Ring r{3};
  const auto x = Polynomial::variable(r, 0), y = Polynomial::variable(r, 1), z = Polynomial::variable(r, 2);
  const Polynomial zero(r), one(r, 1);
  const auto input = ideal_presentation(r, {x, y, z});
  const auto valid = minimal_resolution(input);
  auto q = valid;
  q.shifts.pop_back();
  q.differentials.pop_back();
  s.require("composition alone cannot prove exactness", complex(q) && !verify_resolution(q, input));
  q = valid;
  q.shifts[2][0] += 1;
  s.require("wrong degree", !verify_resolution(q, input));
  q = valid;
  q.differentials.back().columns[0][0] = x;
  q.differentials.back().columns[0][1] = y;
  q.differentials.back().columns[0][2] = z;
  s.require("broken complex", !verify_resolution(q, input));
  q = valid;
  q.projection.columns.front()[0] = zero;
  s.require("broken augmentation", !verify_resolution(q, input));
  q = valid;
  q.shifts.back().push_back(3);
  q.differentials.back().columns.push_back(q.differentials.back().columns.front());
  s.require("duplicate top syzygy", complex(q) && !verify_resolution(q, input));
  q = valid;
  q.differentials.front().columns.front()[0] = one;
  s.require("nonminimal entry", !verify_resolution(q, input));
  s.require("other cokernel", !verify_resolution(valid, ideal_presentation(r, {x, y})));
  s.require("mixed degrees rejected", rejects([&] { quotient_resolution(r, {x * x + y}); }));
  s.require("shift mismatch", rejects([&] { minimal_resolution(input, {1, 2}); }));
  s.require("invalid graded column", rejects([&] { minimal_resolution({r, 2, {{x, one}}}); }));
  s.require("degree overflow",
            rejects<std::overflow_error>([&] { minimal_resolution(input, {std::numeric_limits<std::size_t>::max()}); }));
  s.require("numerator budget", rejects<std::length_error>([&] { graded_invariants(valid, 2); }));
  s.require("pair budget", rejects<std::length_error>(
                               [&] { minimal_resolution(input, {}, ModuleOptions{ModuleOrder::term_first, 10, 0}); }));
}
} // namespace
int main() {
  Suite s;
  determinantal(s);
  modules(s);
  properties(s);
  invalid(s);
  return s.done();
}
