#include <morphe/topology/spectral_sequence.hpp>
#include "filtered_helpers.hpp"
#include <random>

using namespace integral_tests;
namespace {
// A direct sum of elementary filtered two-term chain complexes has a
// known page in every bidegree. Conjugate all adjacent differentials
// by grade-compatible changes of basis before invoking the solver.
bool elementary(std::mt19937& random) {
  struct Pair {
    Index lag;
    int order;
  };
  Pair pairs[3][2]{};
  Grades grades(4, Stages(5));
  for (auto& row : grades)
    for (auto& p : row)
      p = 1 + random() % 4;
  std::vector<Matrix> d(4, Matrix(5, 5));
  for (Index k = 0; k < 3; ++k)
    for (Index i = 0; i < 2; ++i) {
      Index early = grades[k][i], lag = random() % (5 - early);
      int multiplier = 1 << (random() % 4);
      grades[k + 1][2 + i] = early + lag;
      pairs[k][i] = {lag, multiplier};
      d[k + 1](i, 2 + i) = multiplier;
    }
  for (Index k = 0; k < 4; ++k)
    for (Index q = 0; q < 20; ++q) {
      auto i = random() % 5, j = random() % 5;
      if (i == j || grades[k][i] > grades[k][j]) continue;
      int t = int(random() % 5) - 2;
      for (Index row = 0; row < 5; ++row) {
        d[k](row, j) += t * d[k](row, i);
        if (k < 3) d[k + 1](i, row) -= t * d[k + 1](j, row);
      }
    }
  ChainComplex chains;
  chains.n = {5, 5, 5, 5};
  chains.boundary = {{}, {5, 5}, {5, 5}, {5, 5}};
  for (Index k = 1; k < 4; ++k)
    for (Index j = 0; j < 5; ++j)
      for (Index i = 0; i < 5; ++i)
        if (!d[k](i, j).is_zero()) chains.boundary[k].columns[j].push_back({i, d[k](i, j)});
  FilteredChains c(chains, grades, {1, 2, 3, 4});
  for (Index r = 0; r <= 4; ++r)
    for (Index p = 1; p <= 4; ++p)
      for (Index k = 0; k < 4; ++k) {
        Index rank = 0, outgoing = 0;
        std::vector<Integer> torsion;
        for (Index i = 0; i < 5; ++i)
          if (grades[k][i] == p) {
            if (i < 2 && k < 3) {
              auto [lag, m] = pairs[k][i];
              if (r <= lag)
                ++rank;
              else if (m > 1)
                torsion.push_back(m);
            } else if (i >= 2 && i < 4 && k > 0) {
              auto lag = pairs[k - 1][i - 2].lag;
              rank += r <= lag;
              outgoing += r == lag;
            } else
              ++rank;
          }
        std::sort(torsion.begin(), torsion.end());
        auto window = page(c, r, p, k);
        if (!group(window.center.group, rank, torsion) || !group(window.outgoing.map.image(), outgoing)) return false;
        if (r < 4 && !verify(turn(c, r, p, k))) return false;
      }
  return true;
}

FilteredChains torsion_map() {
  // At grade 1 the loop has order four. At grade 3 a face with
  // boundary twice the loop gives an order-two class modulo grade 1.
  CWComplex x;
  x.vertices = 1;
  x.edges = {{0, 0}};
  x.faces = {{0, {{0, 1}, {0, 1}, {0, 1}, {0, 1}}}, {0, {{0, 1}, {0, 1}}}};
  x.higher = {{{{0, -1}, {1, 2}}}};
  return FilteredChains(x, Filtration{{10}, {10}, {10, 30}, {{30}}}, {10, 20, 30});
}

void compare(Suite& s, const FilteredChains& c, const std::string& label) {
  for (Index k = 0; k <= c.dimension(); ++k) {
    Persistence module(c, k);
    bool pages = true, limit = true, composition = true;
    for (Index p = 1; p <= c.length(); ++p) {
      for (Index r = 0; r < c.length(); ++r) {
        auto step = turn(c, r, p, k);
        pages &= verify(step) && step.target.group.invariants() == step.source.group.invariants();
        auto w = page(c, r, p, k);
        composition &= (w.outgoing.matrix * w.incoming.matrix).is_zero();
      }
      auto comparison = stable(module, p);
      limit &= verify(comparison) && comparison.source.group.invariants() == comparison.target.group.invariants();
    }
    auto tag = label + " degree " + std::to_string(k);
    s.require(tag + " page homology and representative lifts", pages);
    s.require(tag + " square zero in every window", composition);
    s.require(tag + " limit agrees with persistent graded piece", limit);
  }
}
} // namespace

int main() {
  Suite s;
  auto c = correction();
  s.require("E0 second column has both cells", group(term(c, 0, 2, 1).group, 1) && group(term(c, 0, 2, 2).group, 1));
  auto same_grade = page(c, 0, 2, 2);
  s.require("same-grade boundary is an isomorphism",
            group(same_grade.outgoing.map.kernel().group, 0) && group(same_grade.outgoing.map.cokernel(), 0));
  s.require("empty intermediate column on E1", group(term(c, 1, 2, 1).group, 0) && group(term(c, 1, 2, 2).group, 0));
  s.require("first page higher source survives d1", group(term(c, 2, 3, 2).group, 1));
  auto old = column({0, 1});
  auto step = turn(c, 1, 3, 2);
  auto improved = step.source.cycles * step.backward * step.target.coordinates(old);
  s.require("backward lift subtracts earlier face", improved == column({-1, 1}));
  s.require("boundary now drops two filtration levels", c.boundary(2) * improved == column({3, 0}));
  auto d2 = page(c, 2, 3, 2);
  auto mapped = d2.outgoing.map.apply(d2.center.coordinates(improved));
  s.require("d2 has image three times the early generator", d2.target.cycles * mapped == column({3, 0}));
  s.require("d2 cokernel order three", group(d2.outgoing.map.cokernel(), 0, {3}));
  s.require("E3 surviving torsion", group(term(c, 3, 1, 1).group, 0, {3}) && group(term(c, 3, 3, 2).group, 0));
  auto tamper = step;
  tamper.backward = Matrix(step.backward.rows, step.backward.cols);
  s.require("false inverse refused", !verify(tamper));
  tamper = step;
  tamper.forward.a.clear();
  s.require("malformed forward map refused", !verify(tamper));
  tamper = step;
  tamper.source.cycles(0, 0) += 1;
  s.require("false chain identity refused", !verify(tamper));

  auto padded = correction({10, 12, 20, 25, 30});
  s.require("explicit empty events shift the page",
            group(term(padded, 4, 5, 2).group, 1) && group(page(padded, 4, 5, 2).outgoing.map.cokernel(), 0, {3}));
  s.require("same stable group on a refined grid",
            term(c, 3, 1, 1).group.invariants() == term(padded, 5, 1, 1).group.invariants());
  auto t = torsion_map();
  auto diff = page(t, 2, 3, 2).outgoing.map;
  s.require("torsion in both source and target",
            group(term(t, 2, 3, 2).group, 0, {2}) && group(term(t, 2, 1, 1).group, 0, {4}));
  s.require("d2 injects order two into order four",
            group(diff.kernel().group, 0) && group(diff.image(), 0, {2}) && group(diff.cokernel(), 0, {2}));
  s.require("surviving order two", group(term(t, 3, 1, 1).group, 0, {2}));
  auto nonsplit = extension();
  s.require("two stable Z/2 quotients",
            group(term(nonsplit, 2, 1, 1).group, 0, {2}) && group(term(nonsplit, 2, 2, 1).group, 0, {2}));
  s.require("total group is Z/4", group(nonsplit.homology(1, 2).group, 0, {4}));

  compare(s, c, "corrected face");
  compare(s, t, "torsion differential");
  compare(s, nonsplit, "nonsplit extension");
  compare(s, band(true), "Möbius band");
  compare(s, band(false), "cylinder");
  compare(s, padded, "empty event grid");

  s.require("out-of-range page refused", rejects([&] { term(c, 4, 1, 1); }));
  s.require("out-of-range column refused", rejects([&] { term(c, 2, 4, 1); }));
  s.require("out-of-range total degree refused", rejects([&] { term(c, 2, 2, 3); }));
  s.require("empty window refused", rejects([&] { page(c, 1, 0, 1); }));
  s.require("unnecessary further turn refused", rejects([&] { turn(c, 3, 1, 1); }));
  s.require("zero prefix term", group(term(c, 2, 0, 1).group, 0));
  auto after = page(c, 3, 1, 1);
  s.require("no outgoing or incoming at stable page", group(after.source.group, 0) && group(after.target.group, 0));
  std::mt19937 random(652);
  for (Index j = 0; j < 8; ++j)
    s.require("all 80 terms and differential images after basis change " + std::to_string(j + 1), elementary(random));
  return s.done();
}
