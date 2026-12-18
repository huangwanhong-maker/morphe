#include <morphe/algebra/chain_maps.hpp>
#include <morphe/check.hpp>

using namespace morphe::algebra;
namespace cm = morphe::algebra::chain_maps;
using modules::AbelianInvariants;

namespace {
Matrix scalar(int x) {
  Matrix a(1, 1);
  a(0, 0) = x;
  return a;
}
ChainComplex two_term(int n) { return {{1, 1}, {SparseMatrix(), SparseMatrix::from(scalar(n))}}; }
template <class F> bool rejects(F f) {
  try {
    f();
    return false;
  } catch (const std::exception&) {
    return true;
  }
}
} // namespace

int main() {
  morphe::Suite s;
  auto circle = two_term(0);
  cm::Maps degree{scalar(1), scalar(-3)};
  auto map = cm::induced(circle, circle, degree, 1);
  s.require("degree on a loop", map.apply(scalar(2)) == scalar(-6));
  s.require("degree kernel", map.kernel().group.invariants().trivial());
  s.require("degree cokernel", map.cokernel().order() == Integer(3));
  auto attached = cm::cone(circle, circle, degree);
  s.require("cone of degree minus three", cm::presented(attached, 0).group.invariants().trivial() &&
                                              cm::presented(attached, 1).group.invariants() == AbelianInvariants{0, {3}} &&
                                              cm::presented(attached, 2).group.invariants().trivial());
  const auto h = cm::presented(attached, 1);
  auto triple = scalar(3);
  const auto cycle = h.cycles * triple;
  auto filling = h.filling(cycle);
  s.require("integral filling certificate", filling && attached.boundary[2].dense() * (*filling) == cycle);
  s.require("single generator does not bound", !h.filling(h.cycles));
  s.require("canonical homologous cycles",
            h.representative(h.cycles * scalar(-1)) == h.representative(h.cycles * scalar(2)));
  s.require("reject noncycle", rejects([&] { h.filling(Matrix::identity(2)); }));

  ChainComplex point{{1}, {SparseMatrix()}};
  ChainComplex interval{{2, 1}, {SparseMatrix(), SparseMatrix(2, 1)}};
  interval.boundary[1].add(0, 0, -1);
  interval.boundary[1].add(1, 0, 1);
  cm::Maps start{Matrix(2, 1), Matrix(1, 0)}, end = start;
  start[0](0, 0) = 1;
  end[0](1, 0) = 1;
  auto path = cm::homotopy(point, interval, end, start);
  s.require("endpoints of an interval",
            path && path->at(0) == scalar(1) && cm::verify_homotopy(point, interval, end, start, *path));
  path->at(0)(0, 0) = -1;
  s.require("wrong homotopy sign", !cm::verify_homotopy(point, interval, end, start, *path));
  s.require("equal map on components", cm::induced(point, interval, end, 0).apply(scalar(1)) ==
                                           cm::induced(point, interval, start, 0).apply(scalar(1)));
  auto identity = cm::Maps{Matrix::identity(2), Matrix::identity(1)};
  auto constant = cm::Maps{Matrix(2, 2), Matrix(1, 1)};
  constant[0](0, 0) = constant[0](0, 1) = 1;
  auto collapse = cm::homotopy(interval, interval, identity, constant);
  s.require("contraction of interval", collapse && cm::verify_homotopy(interval, interval, identity, constant, *collapse));
  auto contractible = homology(cm::cone(interval, interval, identity));
  s.require("identity cone acyclic", std::all_of(contractible.begin(), contractible.end(),
                                                 [](const auto& g) { return g.rank == 0 && g.torsion.empty(); }));

  auto six = two_term(6), four = two_term(4);
  cm::Maps lift{scalar(2), scalar(3)};
  auto f = cm::induced(six, four, lift, 0);
  s.require("map Z/6 to Z/4", f.kernel().group.order() == Integer(3) && f.image().order() == Integer(2));
  auto cone = cm::cone(six, four, lift);
  s.require("long exact sequence at both ends", cm::presented(cone, 0).group.order() == f.cokernel().order() &&
                                                    cm::presented(cone, 1).group.order() == f.kernel().group.order());
  s.require("reject noncommuting square", rejects([&] { cm::cone(six, four, {scalar(2), scalar(4)}); }));
  s.require("reject short map", rejects([&] { cm::validate(six, four, {scalar(2)}); }));
  s.require("homotopy budget", rejects([&] { cm::homotopy(interval, interval, identity, constant, 1); }));
  s.require("different circle degrees", !cm::homotopy(circle, circle, degree, {scalar(1), scalar(3)}));
  // Maps with zero induced maps on homology can differ over Z. A generator
  // of Ext^1(Z/n,Z/n) gives a nonsplit extension in its mapping cone.
  for (int n : {2, 3, 4, 11}) {
    const auto a = two_term(n);
    ChainComplex shifted{{0, 1, 1}, {SparseMatrix(), SparseMatrix(0, 1), SparseMatrix::from(scalar(n))}};
    cm::Maps nontrivial{Matrix(0, 1), scalar(1), Matrix(1, 0)};
    auto zero = nontrivial;
    zero[1] = scalar(0);
    auto multiple = nontrivial;
    multiple[1] = scalar(n);
    bool vanishes = true;
    for (int k = 0; k <= 2; ++k)
      vanishes = vanishes && cm::induced(a, shifted, nontrivial, k).image().invariants().trivial();
    s.require("zero induced maps in every degree", vanishes);
    s.require("integral homotopy obstruction", !cm::homotopy(a, shifted, nontrivial, zero));
    auto solved = cm::homotopy(a, shifted, multiple, zero);
    s.require("multiple nullhomotopic", solved && cm::verify_homotopy(a, shifted, multiple, zero, *solved));
    auto nonsplit = cm::cone(a, shifted, nontrivial);
    auto split = cm::cone(a, shifted, zero);
    s.require("cone extension detects map",
              cm::presented(nonsplit, 1).group.invariants() == AbelianInvariants{0, {n * n}} &&
                  cm::presented(split, 1).group.invariants() == AbelianInvariants{0, {n, n}});
    s.require("independent chain reduction", homology(nonsplit)[1].torsion == std::vector<Integer>{n * n});
  }
  auto malformed = circle;
  malformed.boundary[1].columns[0] = {{0, 1}, {0, -1}};
  s.require("duplicate sparse index", rejects([&] { cm::presented(malformed, 1); }));
  s.require("empty cone", cm::cone({}, {}, {}).n.empty());
  s.require("missing degree is trivial", cm::presented(circle, 8).group.invariants().trivial());
  return s.done();
}
