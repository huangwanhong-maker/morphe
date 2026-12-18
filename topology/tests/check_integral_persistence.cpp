#include <morphe/topology/integral_persistence.hpp>
#include <morphe/topology/constructions.hpp>
#include "filtered_helpers.hpp"

#include <limits>

using namespace integral_tests;
int main() {
  Suite s;
  auto x = real_projective_space(2);
  Filtration f{{10}, {20}, {40}, {}};
  FilteredChains c(x, f);
  Persistence h(c, 1);
  s.require("prefix grid compresses actual grades", c.events() == Stages{10, 20, 40});
  s.require("empty initial prefix", c.prefix(9) == 0 && group(h.level(0).group, 0));
  s.require("piecewise constant labels", group(h.at_label(19).group, 0) && group(h.at_label(39).group, 1));
  s.require("RP2 first homology", group(h.at_label(40).group, 0, {2}));
  const auto high = std::numeric_limits<Index>::max();
  s.require("largest label query", c.prefix(high) == 3);
  auto arrow = h.arrow(2, 3);
  s.require("inclusion transports generator", h.verify_arrow(2, 3, arrow.matrix, arrow.map.relation_witness()));
  s.require("bad inclusion refused", !h.verify_arrow(2, 3, Matrix(1, 1), arrow.map.relation_witness()));
  s.require("kernel is twice the loop",
            group(arrow.map.kernel().group, 1) && Submodule(arrow.map.kernel().inclusion).index() == Integer(2));
  s.require("entire torsion image", group(arrow.map.image(), 0, {2}) && group(arrow.map.cokernel(), 0));
  auto product = h.arrow(2, 3).matrix * h.arrow(1, 2).matrix;
  s.require("inclusions compose exactly", product == h.arrow(1, 3).matrix);
  auto d = h.piece(2, 3), survivor = h.piece(2, {});
  s.require("only even multiples die", group(d.group, 1) && Submodule(d.cycles).index() == Integer(2));
  s.require("order two survives", group(survivor.group, 0, {2}));

  auto z = column({1});
  auto free = h.order(2, z);
  s.require("infinite order dual", !free.value && h.verify_order(2, z, free));
  free.characters[0].row.a[0] = 0;
  s.require("zero dual refused", !h.verify_order(2, z, free));
  auto finite = h.order(3, z);
  s.require("order two with filling and modular dual", finite.value == Integer(2) && h.verify_order(3, z, finite));
  auto bad = finite;
  bad.filling->a[0] += 1;
  s.require("incorrect filling refused", !h.verify_order(3, z, bad));
  bad = finite;
  bad.characters[0].modulus = 4;
  s.require("dual failing to annihilate boundaries refused", !h.verify_order(3, z, bad));
  bad = finite;
  bad.value = 4;
  bad.filling->a[0] *= 2;
  s.require("nonminimal annihilator refused", !h.verify_order(3, z, bad));
  auto filled = h.order(3, column({2}));
  s.require("boundary order one", filled.value == 1 && h.verify_order(3, column({2}), filled));
  auto unrelated = h.order(3, column({0}));
  s.require("zero class", unrelated.value == 1 && h.verify_order(3, column({0}), unrelated));
  auto more = Persistence(extension(), 1);
  auto a = column({1, 0}), b = column({0, 1});
  auto oa = more.order(2, a);
  s.require("nonprimitive element in Z/4", oa.value == 2 && more.verify_order(2, a, oa));
  s.require("extension generator", more.order(2, b).value == 4);
  auto incl = more.arrow(1, 2);
  s.require("extension image and quotient", group(incl.map.image(), 0, {2}) && group(incl.map.cokernel(), 0, {2}));
  auto witness = incl.map.relation_witness();
  witness(1, 0) += 1;
  s.require("invalid relation transport refused", !more.verify_arrow(1, 2, incl.matrix, witness));
  s.require("malformed coordinate storage refused", !more.verify_arrow(1, 2, Matrix(1, 1), witness));
  s.require("absent chain refused", rejects([&] { more.order(1, b); }));

  // The class (-3,4) in Z/6 + Z/12 has order lcm(2,3). Neither
  // component alone attains the order of the pair.
  ChainComplex t;
  t.n = {1, 2, 2};
  t.boundary = {{}, {1, 2}, {2, 2}};
  t.boundary[2].columns = {{{0, 6}}, {{1, 12}}};
  auto mixed = Persistence(FilteredChains(t, {{0}, {0, 0}, {0, 0}}), 1);
  auto mixed_order = mixed.order(1, column({-3, 4}));
  s.require("order from all Smith factors", mixed_order.value == 6 && mixed.verify_order(1, column({-3, 4}), mixed_order));
  bool detects_loss = mixed_order.characters.size() == 2;
  for (const auto& row : mixed_order.characters) {
    auto partial = mixed_order;
    partial.characters = {row};
    detects_loss &= !mixed.verify_order(1, column({-3, 4}), partial);
  }
  s.require("either lost Smith row fails the lower bound", detects_loss);
  Integer large("130568506453556622492774815526375934096791");
  t.boundary[2].columns = {{{0, large}}, {{1, large * 5}}};
  Persistence huge(FilteredChains(t, {{0}, {0, 0}, {high, high}}), 1);
  auto v = column({5, 1});
  s.require("beyond machine integers", huge.order(2, v).value == large * 5 && huge.verify_order(2, v, huge.order(2, v)));
  s.require("largest stamp without sentinel", huge.filtered().prefix(high) == 2);

  // Every boundary of the selected sublevel is an active relation.
  for (Index i = 0; i <= more.length(); ++i)
    for (Index j = i; j <= more.length(); ++j) {
      auto m = more.arrow(i, j);
      s.require("extension transport " + std::to_string(i) + " to " + std::to_string(j),
                more.verify_arrow(i, j, m.matrix, m.map.relation_witness()));
    }
  auto empty = FilteredChains(CWComplex{}, Filtration{});
  s.require("empty complex has no positive prefix", empty.length() == 0 && group(Persistence(empty, 0).level(0).group, 0));
  s.require("explicit empty event kept", FilteredChains(x, f, {0, 10, 20, 40}).length() == 4);
  s.require("reversed indices refused", rejects([&] { h.arrow(3, 1); }));
  s.require("unknown level refused", rejects([&] { h.order(4, z); }));
  s.require("empty birth refused", rejects([&] { h.piece(0, 2); }));
  s.require("death at birth refused", rejects([&] { h.piece(2, 2); }));
  s.require("omitted label refused", rejects([&] { FilteredChains(x, f, {10, 40}); }));
  s.require("duplicate events refused", rejects([&] { FilteredChains(x, f, {10, 20, 20, 40}); }));
  s.require("late endpoint on loop refused", rejects([&] { FilteredChains(x, {{20}, {10}, {40}, {}}); }));
  auto cancel = x;
  cancel.faces[0].boundary = {{0, 1}, {0, -1}};
  s.require("late incidence with cancelling word refused", rejects([&] { FilteredChains(cancel, {{0}, {3}, {2}, {}}); }));
  cancel.faces[0].boundary.clear();
  s.require("empty word still needs a base", rejects([&] { FilteredChains(cancel, {{1}, {3}, {0}, {}}); }));
  s.require("bad higher grades refused", rejects([&] { FilteredChains(x, {{0}, {1}, {2}, {{3}}}); }));
  auto bad_t = t;
  bad_t.boundary[2].columns[0].push_back({0, -large});
  s.require("duplicate sparse index refused", rejects([&] { FilteredChains(bad_t, {{0}, {0, 0}, {1, 1}}); }));
  s.require("raising differential refused", rejects([&] { FilteredChains(t, {{0}, {2, 1}, {1, 1}}); }));
  bad_t = t;
  bad_t.boundary[1].columns[0] = {{0, 1}};
  s.require("nonzero squared differential refused", rejects([&] { FilteredChains(bad_t, {{0}, {0, 0}, {1, 1}}); }));
  s.require("noncycle refused", rejects([&] {
              auto circ = circle(3);
              Persistence(FilteredChains(circ, {{0, 0, 0}, {0, 0, 0}, {}, {}}), 1).order(1, column({1, 0, 0}));
            }));
  s.require("wide chain refused",
            rejects<std::length_error>([] { FilteredChains(ChainComplex{{385}, {{}}}, Grades{{}}); }));
  s.require("malformed grading refused", rejects([&] { FilteredChains(t, {{0}, {0, 0}, {}}); }));
  Stages grid;
  for (Index i = 0; i < 257; ++i)
    grid.push_back(i);
  s.require("excessive event grid refused",
            rejects<std::length_error>([&] { FilteredChains(CWComplex{}, Filtration{}, grid); }));
  grid.pop_back();
  s.require("storage limit checked before level construction", rejects<std::length_error>([&] {
              Persistence(FilteredChains(ChainComplex{{200}, {{}}}, Grades{Stages(200, 0)}, grid), 0);
            }));
  return s.done();
}
