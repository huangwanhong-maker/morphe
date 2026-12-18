#include "matroid_cases.hpp"

static void consistency(Suite& s) {
  for (auto& m : models()) {
    auto b = Matroid::from_bases(m.labels(), m.bases());
    s.require("basis reconstruction", m.bases() == b.bases() && m.flats() == b.flats() && m.circuits() == b.circuits());
    bool valid = true;
    for (Mask t = 0; t <= m.all(); ++t) {
      Mask forced = t;
      for (auto c : m.circuits())
        if (std::has_single_bit(c & ~t)) forced |= c;
      valid = valid && m.rank(t) == b.rank(t) && m.closure(t) == forced && m.flat(forced);
    }
    s.require("closures from circuits", valid);
    auto reduced = m.reduced_numbers();
    s.require("reduced characteristic", reduced.size() == m.rank() && reduced[0] == Z(1));
  }
  auto f = fano();
  s.require("Fano incidences", f.closure(3) == 7 && f.bases().size() == 28 && f.flats().size() == 16);
  s.require("Fano characteristic", f.characteristic() == std::vector<Z>({-8, 14, -7, 1}));
  auto v = vamos();
  s.require("Vamos rank four", v.rank() == 4 && v.flats().size() == 79 && v.bases().size() == 65);
  s.require("Vamos circuit hyperplanes", v.rank(51) == 3 && v.rank(204) == 4 && v.closure(7) == 15);
  s.require("Vamos reduced coefficients", v.reduced_numbers() == std::vector<Z>({1, 7, 21, 30}));
  auto m = Matroid::graphic(4, {{0, 1}, {1, 2}, {0, 2}, {0, 1}, {2, 3}});
  s.require("parallel and coloop", m.closure(1) == 9 && m.rank(15) == 2 && m.rank() == 3);
  s.require("parallel characteristic", m.characteristic() == std::vector<Z>({-2, 5, -4, 1}));
  auto reduced = m.minor(1, 22);
  s.require("contract parallel class", reduced.labels() == 3 && reduced.rank() == 2 && reduced.circuits() == Flag{3});
  auto triangle = m.minor(0, 7);
  s.require("delete parallel edge", triangle.bases() == Flag({3, 5, 6}));
  auto all = m.minor(0, m.all());
  s.require("unchanged minor", all.bases() == m.bases());
  auto huge = Matroid::graphic(std::numeric_limits<Index>::max(), {{0, 1000000}});
  s.require("isolates do not allocate", huge.rank() == 1);
}

static void graphical(Suite& s) {
  for (Index n = 2; n <= 5; ++n) {
    auto normal = braid(n), graph = Matroid::graphic(n, complete(n));
    s.require("braid arrangement versus graphic", graph.bases() == normal.bases() &&
                                                      graph.circuits() == normal.circuits() &&
                                                      graph.flats() == normal.flats() && graph.rank() == n - 1);
    s.require("Cayley spanning tree count", Z(static_cast<long long>(graph.bases().size())) ==
                                                morphe::arithmetic::pow(Z(static_cast<long long>(n)), n - 2));
  }
  Matrix rows(3, 4);
  rows(0, 0) = 1;
  rows(1, 0) = -2;
  rows(2, 3) = 1;
  morphe::algebra::arrangements::Arrangement a(rows);
  Matroid m(a);
  auto chi = a.characteristic();
  chi.erase(chi.begin(), chi.begin() + 2);
  s.require("ambient lineality removed", chi == m.characteristic() && m.rank() == 2 && m.closure(1) == 3);
}

static void guards(Suite& s) {
  rejects(s, "empty ground", [] { Matroid::uniform(0, 0); });
  rejects(s, "loop", [] { Matroid wrong(1, {0, 0}); });
  rejects(s, "table size", [] { Matroid wrong(3, {0, 1}); });
  rejects(s, "rank empty", [] { Matroid wrong(1, {1, 1}); });
  rejects(s, "nonmonotone", [] { Matroid wrong(2, {0, 1, 1, 0}); });
  rejects(s, "bad increment", [] { Matroid wrong(2, {0, 1, 1, 3}); });
  rejects(s, "submodularity", [] { Matroid wrong(3, {0, 1, 1, 1, 1, 1, 2, 2}); });
  rejects(s, "bases mismatch", [] { Matroid::from_bases(3, {1, 6}); });
  rejects(s, "invalid exchange", [] { Matroid::from_bases(4, {3, 12}); });
  rejects(s, "hidden loop", [] { Matroid::from_bases(4, {3, 6}); });
  rejects(s, "loop in contraction", [] { Matroid::uniform(3, 1).minor(1, 2); });
  rejects(s, "graph loop", [] { Matroid::graphic(2, {{0, 0}}); });
  rejects(s, "bad endpoint", [] { Matroid::graphic(2, {{0, 2}}); });
  rejects<std::length_error>(s, "budget", [] { Matroid::uniform(4, 2, 15); });
  rejects<std::length_error>(s, "shift overflow", [] { Matroid::uniform(64, 2); });
  rejects<std::out_of_range>(s, "out of bounds", [] { Matroid::uniform(4, 2).closure(16); });
}
int main() {
  Suite s;
  consistency(s);
  graphical(s);
  guards(s);
  return s.done();
}
