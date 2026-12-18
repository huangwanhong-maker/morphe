#include "sheaf_cases.hpp"

static void legacy(Suite& suite) {
  auto one = row({1});
  CellularSheaf f{{1, 1, 1}, {{0, 1, 1, one, one}, {1, 2, 1, one, one}, {2, 0, 1, one, one}}, {}};
  for (int faces = 0; faces <= 2; ++faces) {
    auto c = s::complex(f);
    auto h = sheaf_cohomology(f);
    suite.require("H0 matches ordinary sheaf", s::cohomology(c, 0).dimension() == h.dim_h0);
    suite.require("H1 matches ordinary sheaf", s::cohomology(c, 1).dimension() == h.dim_h1);
    suite.require("H2 matches ordinary sheaf", s::cohomology(c, 2).dimension() == h.dim_h2);
    suite.require("same-stage zero Laplacian", s::laplacian(c, c, identity(c), 0).form() == sheaf_laplacian0(f));
    suite.require("same-stage one Laplacian", s::laplacian(c, c, identity(c), 1).form() == sheaf_laplacian1(f));
    f.faces.push_back({1, {{0, one}, {1, one}, {2, one}}});
  }
  auto scalar = s::complex(CellularSheaf{{0, 1}, {{0, 1, 1, Matrix(1, 0), one}}, {}});
  suite.require("zero-dimensional stalk", s::cohomology(scalar, 0).dimension() == 0);
  auto full = s::cohomology(scalar, 1);
  suite.require("quotient by all exact cochains", full.harmonic == Matrix(1, 0) && full.coordinates == Matrix(0, 1));
}

static void cohomology_maps(Suite& suite) {
  auto t = compression();
  auto& a = t.stages[1];
  auto& b = t.stages[0];
  auto& f = t.restrictions[0];
  auto v = s::induced(a, b, f, 1);
  suite.require("one harmonic class maps isomorphically", v.matrix.rows == 1 && v.matrix.rank() == 1);
  suite.require("weighted representative needs correction", !v.primitive.is_zero());
  suite.require("explicit primitive",
                f[1] * v.source.harmonic == v.target.harmonic * v.matrix + b.incoming(1) * v.primitive);
  suite.require("orthogonal coordinates", v.target.coordinates * v.target.harmonic == Matrix::identity(1));
  auto ret = s::induced(b, b, identity(b), 1);
  suite.require("harmonic identity", ret.matrix == Matrix::identity(1) && ret.primitive.is_zero());
  auto target = row({3, 2, -1, 0}).transpose();
  auto lift = s::lift_class(a, b, f, 1, target);
  suite.require("class lift exists", lift.possible());
  suite.require("lift closed", (a.outgoing(1) * lift.cocycle).is_zero());
  suite.require("lift certified", f[1] * lift.cocycle + b.incoming(1) * lift.primitive == target);
  auto rigid = s::extend(a, b, f, 1, target);
  suite.require("literal lift obstructed", !rigid.closed() && rigid.energy == Q(5));
  suite.require("dual literal witness", a.outgoing(1).transpose() * rigid.flux == f[1].transpose() * rigid.separator &&
                                            (rigid.separator.transpose() * target)(0, 0) > Q(0));
  auto outside = row({0, 0, 0, 1}).transpose();
  auto failed = s::extend(a, b, f, 1, outside);
  suite.require("no literal preimage", !failed.lift && !failed.energy && !failed.closed());
  suite.require("image obstruction",
                (f[1].transpose() * failed.separator).is_zero() && (failed.separator.transpose() * outside)(0, 0) > Q(0));
  rejects(suite, "nonclosed class request", [&] { s::lift_class(a, b, f, 1, outside); });

  // A cycle on the boundary circle of a filled square cannot extend.
  auto polygon = square();
  auto map = s::restrict_to(polygon, 2, 3);
  auto& disk = polygon.stages[3];
  auto& rim = polygon.stages[2];
  auto cycle = row({1, 1, 1, 1}).transpose();
  auto no = s::lift_class(disk, rim, map, 1, cycle);
  suite.require("nonextendible class", !no.possible());
  suite.require("separator annihilates coboundaries", (no.separator.transpose() * rim.incoming(1)).is_zero());
  suite.require("separator annihilates all mapped cycles",
                (no.separator.transpose() * map[1] * disk.incoming(1)).is_zero());
  suite.require("strict separation", (no.separator.transpose() * cycle)(0, 0) > Q(0));
  auto exact = s::lift_class(disk, rim, map, 1, row({1, 0, -1, 0}).transpose());
  suite.require("target coboundary survives trivially", exact.possible() && exact.cocycle.is_zero());
}

static void guards(Suite& suite) {
  auto t = compression();
  auto& a = t.stages[1];
  auto& b = t.stages[0];
  auto f = t.restrictions[0];
  f[1](0, 0) = 2;
  rejects(suite, "noncommuting map", [&] { s::validate(a, b, f); });
  f.pop_back();
  rejects(suite, "missing degree", [&] { s::validate(a, b, f); });
  rejects(suite, "empty complex", [&] { s::validate(Complex{}); });
  auto invalid = a;
  invalid.differential[1](0, 0) = 1;
  rejects(suite, "nonzero differential square", [&] { s::validate(invalid); });
  invalid = a;
  invalid.metric.front().a.pop_back();
  rejects(suite, "malformed metric storage", [&] { s::validate(invalid); });
  invalid = a;
  invalid.metric[0](0, 1) = 1;
  rejects(suite, "asymmetric metric", [&] { s::validate(invalid); });
  invalid = a;
  invalid.metric[0](1, 1) = 0;
  rejects(suite, "singular metric", [&] { s::validate(invalid); });
  invalid.metric[0](1, 1) = -1;
  rejects(suite, "negative metric", [&] { s::validate(invalid); });
  CellularSheaf broken{{1}, {{0, 0, 1, row({1}), row({1})}}, {}};
  broken.edges[0].res_tail.a.clear();
  rejects(suite, "malformed stalk map", [&] { s::complex(broken); });
  rejects(suite, "stalk overflow", [&] { s::complex(CellularSheaf{{std::size_t(-1)}, {}, {}}); });
  rejects<std::out_of_range>(suite, "unknown grade", [&] { s::cohomology(a, 3); });
}

int main() {
  Suite s;
  legacy(s);
  cohomology_maps(s);
  guards(s);
  return s.done();
}
