#include "resolution_common.hpp"

#include <morphe/algebra/graded.hpp>
#include <random>

namespace {
void known(Suite& s) {
  Ring r{2};
  const auto x = Polynomial::variable(r, 0), y = Polynomial::variable(r, 1);
  const Polynomial zero(r), one(r, 1);
  const ModuleMap f{r, 2, {{x, one}, {y, zero}}};
  // The scalar product criterion is invalid here: y*(x,1)-x*(y,0)=(0,y).
  const auto b = module_groebner(f);
  s.require("coprime initials generate a new module term", b.elements.columns.size() == 3);
  s.require("module certificate", verify_module_basis(b, f));
  s.require("lift matrix", module_compose(f, b.lifts) == b.elements);
  const auto d = b.reduce({zero, y});
  s.require("critical pair witness", d.coefficients == Polys{y, zero - x} && zero_vector(d.remainder));
  s.require("nonmembership", !zero_vector(b.reduce({zero, one}).remainder));
  s.require("injective presentation", module_syzygies(f).columns.empty());

  const ModuleMap q{r, 2, {{x, zero}, {zero, y}, {y, x}}};
  const auto kernel = module_syzygies(q);
  const auto relations = module_groebner(kernel);
  const Polys reference{y * y, x * x, zero - x * y}; // independent SymPy calculation
  s.require("rank-one kernel", relations.elements.columns.size() == 1);
  s.require("kernel against SymPy", zero_vector(relations.reduce(reference).remainder));
  s.require("all candidates annihilated", zero_map(module_compose(q, kernel)));
  s.require("first syzygy free", module_syzygies(relations.elements).columns.empty());

  const ModuleMap redundant{r, 2, {{x, y}, {Q(2) * x, Q(2) * y}, {zero, zero}}};
  const auto k = module_groebner(module_syzygies(redundant));
  s.require("kernel retains redundant generators", zero_vector(k.reduce({Polynomial(r, -2), one, zero}).remainder));
  s.require("kernel retains zero generators", zero_vector(k.reduce({zero, zero, one}).remainder));
  const ModuleMap no_rows{r, 0, {{}, {}}};
  s.require("map to zero", module_syzygies(no_rows).columns == std::vector<Polys>{{one, zero}, {zero, one}});
  const ModuleMap no_columns{r, 2, {}};
  const auto e = module_groebner(no_columns);
  s.require("empty span", verify_module_basis(e, no_columns) && e.reduce({x, y}).remainder == Polys{x, y});
  const ModuleMap mixed{r, 2, {{one, x}}};
  const auto position = module_groebner(mixed, {ModuleOrder::position_first});
  const auto term = module_groebner(mixed);
  s.require("position-first reduction", position.reduce({one, zero}).remainder == Polys{zero, zero - x});
  s.require("term-first reduction", term.reduce({one, zero}).remainder == Polys{one, zero});
  s.require("both orders certify", verify_module_basis(position, mixed) && verify_module_basis(term, mixed));
  const auto input = Polys{x * y + one, y * y};
  const auto partial = module_divide(input, f);
  auto rebuilt = module_image(f, partial.coefficients);
  for (std::size_t i = 0; i < rebuilt.size(); ++i)
    rebuilt[i] = rebuilt[i] + partial.remainder[i];
  s.require("division without completion", rebuilt == input);

  auto corrupt = b;
  corrupt.lifts.columns[0][0] = corrupt.lifts.columns[0][0] + one;
  s.require("detect bad lift", !verify_module_basis(corrupt, f));
  corrupt = b;
  corrupt.elements.columns.pop_back();
  corrupt.lifts.columns.pop_back();
  s.require("incomplete basis rejected", !verify_module_basis(corrupt, f));
  corrupt = b;
  corrupt.elements.columns.push_back(corrupt.elements.columns.front());
  corrupt.lifts.columns.push_back(corrupt.lifts.columns.front());
  s.require("unreduced basis rejected", !verify_module_basis(corrupt, f));
  corrupt = b;
  corrupt.lifts.columns.front().pop_back();
  s.require("malformed lift rejected", !verify_module_basis(corrupt, f));
}

void crosschecks(Suite& s) {
  bool same = true, witness = true, syzygies_match = true;
  for (auto order : {Order::lex, Order::grevlex}) {
    Ring r{3, order};
    auto x = Polynomial::variable(r, 0), y = Polynomial::variable(r, 1), z = Polynomial::variable(r, 2);
    Polys polys{x * y - z, x * x - y, y * y - z * z, Q(3) * x * x - Q(3) * y, Polynomial(r)};
    ModuleMap m{r, 1, {}};
    for (const auto& f : polys)
      m.columns.push_back({f});
    const auto scalar = groebner(r, polys);
    const auto b = module_groebner(m);
    same &= scalar.elements.size() == b.elements.columns.size();
    for (std::size_t j = 0; j < scalar.elements.size(); ++j)
      same &= scalar.elements[j] == b.elements.columns.at(j)[0];
    witness &= verify_module_basis(b, m);
    const auto general = module_groebner(module_syzygies(m));
    const auto original = module_groebner({r, polys.size(), syzygies(scalar, polys)});
    syzygies_match &= general.elements == original.elements;
  }
  s.require("rank one agrees with scalar Gröbner bases", same);
  s.require("both ring orders verify", witness);
  s.require("rank one agrees with first relation algorithm", syzygies_match);

  Ring r{2};
  auto x = Polynomial::variable(r, 0), y = Polynomial::variable(r, 1);
  std::mt19937 rng(179);
  const auto linear = [&] {
    auto number = [&] { return static_cast<int>(rng() % 5) - 2; };
    return Q(number()) * x + Q(number()) * y + Polynomial(r, number());
  };
  bool exact = true, normal = true, kernel = true, deterministic = true;
  for (int trial = 0; trial < 24; ++trial) {
    const ModuleOptions o{trial % 2 ? ModuleOrder::position_first : ModuleOrder::term_first};
    ModuleMap f{r, 2, {{linear(), linear()}, {linear(), linear()}, {linear(), linear()}}};
    const auto b = module_groebner(f, o);
    exact &= verify_module_basis(b, f);
    const Polys p{linear(), linear(), linear()};
    const auto image = module_image(f, p);
    const auto d = b.reduce(image);
    exact &= zero_vector(d.remainder) && module_image(f, d.coefficients) == image;
    const Polys v{linear(), linear()};
    normal &= b.reduce(v).remainder == b.reduce({v[0] + image[0], v[1] + image[1]}).remainder;
    const auto g = module_syzygies(f, o);
    kernel &= zero_map(module_compose(f, g));
    auto relation = p;
    for (std::size_t i = 0; i < p.size(); ++i)
      relation[i] = relation[i] - d.coefficients[i];
    kernel &= zero_vector(module_groebner(g, o).reduce(relation).remainder);
    std::reverse(f.columns.begin(), f.columns.end());
    deterministic &= module_groebner(f, o).elements == b.elements;
  }
  s.require("24 random presentation witnesses", exact);
  s.require("normal form invariant under translated input", normal);
  s.require("kernel contains random lifted differences", kernel);
  s.require("reduced bases independent of input order", deterministic);
}

void intersections(Suite& s) {
  Ring r{3};
  const auto x = Polynomial::variable(r, 0), y = Polynomial::variable(r, 1), z = Polynomial::variable(r, 2);
  const Polynomial zero(r), one(r, 1);
  const ModuleMap a{r, 1, {{x}, {y}}}, b{r, 1, {{y}, {z}}};
  const auto intersection = module_intersection(a, b);
  s.require("intersection of (x,y) and (y,z)", intersection.elements == module_groebner({r, 1, {{y}, {x * z}}}).elements);
  s.require("intersection witnesses on both sides", module_compose(a, intersection.left) == intersection.elements &&
                                                        module_compose(b, intersection.right) == intersection.elements);
  const auto pairs = module_pullback(a, b);
  s.require("pullback commutes", module_compose(a, pairs.left) == module_compose(b, pairs.right));
  const auto preimage = module_groebner(pairs.left);
  // x A + y B lies in (y,z) exactly when A belongs to (y,z).
  s.require("inverse image generators",
            preimage.elements == module_groebner({r, 2, {{y, zero}, {z, zero}, {zero, one}}}).elements);
  s.require("inverse image excludes a unit", !zero_vector(preimage.reduce({one, zero}).remainder));
  const ModuleMap horizontal{r, 2, {{x, zero}, {y, zero}}}, vertical{r, 2, {{zero, z}}};
  s.require("trivial module intersection", module_intersection(horizontal, vertical).elements.columns.empty());
  s.require("intersection invariant under transposition", module_intersection(b, a).elements == intersection.elements);
  s.require("pullback shape", rejects([&] { module_pullback(horizontal, b); }));
}

void invalid(Suite& s) {
  Ring r{2};
  const auto x = Polynomial::variable(r, 0), y = Polynomial::variable(r, 1);
  const Polynomial zero(r), one(r, 1);
  const ModuleMap f{r, 2, {{x, one}, {y, zero}}};
  s.require("row shape", rejects([&] { module_groebner({r, 2, {{x}}}); }));
  s.require("mixed rings", rejects([&] { module_groebner({r, 1, {{Polynomial(Ring{1})}}}); }));
  s.require("zero divisor", rejects([&] { module_divide({one}, {r, 1, {{zero}}}); }));
  s.require("image vector length", rejects([&] { module_image(f, {x}); }));
  s.require("composition shape", rejects([&] { module_compose(f, {r, 1, {}}); }));
  s.require("bad order", rejects([&] { module_groebner(f, {static_cast<ModuleOrder>(7)}); }));
  s.require("basis bound", rejects<std::length_error>([&] { module_groebner(f, {ModuleOrder::term_first, 2}); }));
  s.require("pair bound", rejects<std::length_error>([&] { module_groebner(f, {ModuleOrder::term_first, 4, 0}); }));
  s.require("relation bound",
            rejects<std::length_error>([&] { module_syzygies({r, 1, {{x}, {x}}}, {ModuleOrder::term_first, 4, 8, 0}); }));
}
} // namespace
int main() {
  Suite s;
  known(s);
  crosschecks(s);
  intersections(s);
  invalid(s);
  return s.done();
}
