#include "sheaf_cases.hpp"
#include <random>

static void compare(Suite& suite, const Tower& t) {
  for (Index q = 0; q < t.stages.front().metric.size(); ++q) {
    auto b = s::barcode(t, q);
    suite.require("interval decomposition", s::verify(t, b));
    bool commute = true;
    for (Index id = 0; id < b.intervals.size(); ++id) {
      auto& bar = b.intervals[id];
      for (Index j = bar.begin; j < bar.end; ++j) {
        auto x = b.representative(id, j);
        commute = commute && (t.stages[j].outgoing(q) * x).is_zero();
        if (!j) continue;
        auto y = t.restrictions[j - 1][q] * x - t.stages[j - 1].incoming(q) * b.correction(id, j);
        commute = commute && (j == bar.begin ? y.is_zero() : y == b.representative(id, j - 1));
      }
    }
    suite.require("original cocycles commute modulo primitive", commute);
    for (Index i = 0; i < t.stages.size(); ++i)
      for (Index j = i; j < t.stages.size(); ++j) {
        auto& a = t.stages[j];
        auto& z = t.stages[i];
        auto f = s::restrict_to(t, i, j);
        auto l = s::laplacian(t, i, j, q);
        suite.require("pair certificate", s::verify(a, z, f, q, l));
        suite.require("harmonics, rank invariant and induced map agree",
                      b.ranks[i][j] == l.betti() && s::induced(a, z, f, q).matrix.rank() == l.betti());
      }
  }
}

static void stress(Suite& suite) {
  std::mt19937 rng(142857);
  for (Index k = 0; k < 30; ++k) {
    Tower t;
    for (Index i = 0; i < 8; ++i) {
      Index n = rng() % 5;
      if (k % 2) n = 4;
      if (i) {
        Matrix f(t.stages.back().dimension(0), n);
        for (auto& q : f.a)
          q = static_cast<int>(rng() % 3) - 1;
        if (i % 2 == 0 && n)
          for (Index j = 0; j < f.rows; ++j)
            f(j, n - 1) = f(j, 0);
        t.restrictions.push_back({f});
      }
      t.stages.push_back({{Matrix::identity(n)}, {}});
    }
    auto b = s::barcode(t, 0);
    bool ranks = true;
    for (Index i = 0; i < 8; ++i)
      for (Index j = i; j < 8; ++j) {
        auto r = s::restrict_to(t, i, j)[0].rank();
        ranks = ranks && r == b.ranks[i][j];
      }
    suite.require("random ranks and interval basis", ranks && s::verify(t, b));
  }
  // The young vector has the same image as the old one at stage 0.
  // It must be corrected at both intermediate stages.
  Complex a{{diagonal({2})}, {}}, b{{diagonal({2, 3})}, {}};
  Tower fork{{a, b, b, a}, {{row({1, 1})}, {Matrix::identity(2)}, {row({1, 0}).transpose()}}};
  auto bars = s::barcode(fork, 0);
  suite.require("fork with cancellation", bars.intervals.size() == 2 && s::verify(fork, bars));
  auto& bar = bars.intervals[1];
  suite.require("younger support", bar.begin == 1 && bar.end == 3);
  suite.require("older contribution removed throughout history",
                bar.at(1) == bar.at(2) && bar.at(1) == row({-1, 1}).transpose());
  auto single = s::barcode(Tower{{b}, {}}, 0);
  suite.require("single stage multiplicity", single.intervals.size() == 2 && single.ranks[0][0] == 2);
}

static void audit(Suite& suite) {
  auto t = compression();
  auto b = s::barcode(t, 1);
  suite.require("nontrivial correction", !b.correction(0, 1).is_zero());
  auto fake = b;
  fake.primitives[0](0, 0) += 1;
  suite.require("altered primitive", !s::verify(t, fake));
  fake = b;
  fake.ranks[0][1] = 0;
  suite.require("altered ranks", !s::verify(t, fake));
  fake = b;
  fake.arrows[0](0, 0) += 1;
  suite.require("altered induced map", !s::verify(t, fake));
  fake = b;
  fake.intervals[0].coordinates[0](0, 0) += 1;
  suite.require("altered history", !s::verify(t, fake));
  fake = b;
  fake.intervals[0].coordinates.back().a.clear();
  suite.require("malformed history", !s::verify(t, fake));
  fake = b;
  fake.spaces[0].harmonic(0, 0) += 1;
  suite.require("altered harmonic", !s::verify(t, fake));
  fake = b;
  fake.intervals.push_back(fake.intervals[0]);
  suite.require("duplicate bar", !s::verify(t, fake));
  fake = b;
  fake.intervals[0].begin = 1;
  suite.require("missing support", !s::verify(t, fake));
  rejects<std::out_of_range>(suite, "outside interval", [&] { b.intervals[0].at(2); });
  rejects(suite, "no earlier stage", [&] { b.correction(0, 0); });
  rejects(suite, "wrong pair order", [&] { s::restrict_to(t, 1, 0); });
  rejects(suite, "wrong stage", [&] { s::restrict_to(t, 0, 2); });
  rejects(suite, "no stages", [&] { s::validate(Tower{}); });
  t.restrictions.clear();
  rejects(suite, "missing map", [&] { s::validate(t); });
  auto one = row({1});
  CellularSheaf c{{1, 1}, {{0, 1, 1, one, one}}, {{1, {{0, row({0})}}}}};
  rejects(suite, "edge before vertex", [&] { s::filtration(c, {{1, 0}, {0}, {1}}, 2); });
  rejects(suite, "face before declared zero incidence", [&] { s::filtration(c, {{0, 0}, {1}, {0}}, 2); });
  rejects(suite, "late face", [&] { s::filtration(c, {{0, 0}, {1}, {2}}, 2); });
  rejects(suite, "births incomplete", [&] { s::filtration(c, {{0, 0}, {1}, {}}, 2); });
  auto m = diagonal({1, 2});
  m(0, 1) = m(1, 0) = 1;
  auto filtered = s::filtration(c, {{1, 0}, {1}, {1}}, 2, {m, one, one});
  suite.require("non-prefix order", filtered.restrictions[0][0] == row({0, 1}));
  suite.require("principal metric with coupling",
                filtered.stages[0].metric[0] == row({2}) && !s::laplacian(filtered, 0, 1, 0).partial_isometry);
}

int main() {
  Suite suite;
  compare(suite, sensors());
  compare(suite, square());
  compare(suite, compression());
  compare(suite, mixed());
  stress(suite);
  audit(suite);
  return suite.done();
}
