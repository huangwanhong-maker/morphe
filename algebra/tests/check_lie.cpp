#include <morphe/algebra/lie.hpp>
#include <morphe/check.hpp>

#include <cstddef>
#include <exception>
#include <limits>
#include <string>
#include <vector>

using namespace morphe::algebra::lie;

namespace {

template<class F>
bool rejects(F f) {
  try { f(); } catch (const std::exception&) { return true; }
  return false;
}

Tuple dimensions(const std::vector<Matrix>& series) {
  Tuple result;
  for (const auto& a : series) result.push_back(a.cols);
  return result;
}

void compare(morphe::Suite& s, const std::string& label, const ChevalleyEilenberg& ce, const Tuple& want) {
  s.equal(label+" Betti numbers",ce.betti_numbers(),want);
  bool square = true, quotient = true;
  for (std::size_t k = 0; k < want.size(); ++k) {
    const auto& d = ce.differential(k);
    if (k) square = square && (d*ce.differential(k-1)).is_zero();
    const auto h = ce.cohomology(k);
    quotient = quotient && h.dimension() == want[k] && h.cocycles.cols == h.coboundaries.cols+h.dimension()
        && (d*h.representatives).is_zero() && (d*h.cocycles).is_zero();
    for (std::size_t j = 0; j < h.dimension(); ++j) {
      Vector expected(h.dimension()), input(d.cols);
      expected[j] = 1;
      for (std::size_t i = 0; i < input.size(); ++i) {
        input[i] = h.representatives(i,j);
        if (h.coboundaries.cols) input[i] += Q(5,3)*h.coboundaries(i,0);
      }
      quotient = quotient && h.coordinates(input) == expected;
    }
  }
  s.require(label+" consecutive differentials compose to zero",square);
  s.require(label+" closed representatives give independent classes modulo boundaries",quotient);
}

void heisenberg(morphe::Suite& s) {
  const auto g = Algebra(2).central_extension({1});
  s.equal("central extension of a plane",g.dimension(),std::size_t{3});
  s.equal("alternating Heisenberg bracket",g.bracket({1,2,3},{4,1,0}),Vector{0,0,-7});
  s.require("central generator",g.center().cols == 1 && g.center().a == Vector{0,0,1});
  s.require("nilpotent Killing form",g.killing().is_zero());
  s.require("nilpotent structural tests",g.nilpotent() && g.solvable() && !g.semisimple() && g.radical().rank() == 3);
  s.equal("class two",dimensions(g.lower_central_series()),Tuple{3,1,0});
  s.equal("derived length two",dimensions(g.derived_series()),Tuple{3,1,0});
  const ChevalleyEilenberg ce(g);
  compare(s,"Heisenberg",ce,{1,2,2,1});
  compare(s,"Heisenberg adjoint",ChevalleyEilenberg(g,g.adjoint_module()),{1,4,5,2});
  const Vector x{1,0,0}, y{0,1,0}, z{0,0,1};
  s.require("lexicographic dual basis",ce.tuples(2) == std::vector<Tuple>{{0,1},{0,2},{1,2}});
  s.equal("d z* = -x* wedge y*",ce.apply(1,z),Vector{-1,0,0});
  s.equal("graded commutativity",ce.wedge(1,y,1,x),ce.apply(1,z));
  s.equal("z wedge z vanishes",ce.wedge(1,z,1,z),Vector(3));
  s.equal("product of degree one classes is exact",ce.cohomology(2).coordinates(ce.wedge(1,x,1,y)),Vector{0,0});
  s.equal("nonzero pairing into top degree",ce.wedge(1,x,2,ce.wedge(1,y,1,z)),Vector{1});
  s.equal("degree zero scalars",ce.wedge(0,{Q(2,3)},1,x),Vector{Q(2,3),0,0});
  s.require("above top degree is zero",ce.wedge(1,x,3,{1}).empty());
  s.require("reject noncocycle class",rejects([&]{ (void)ce.cohomology(1).coordinates(z); }));
  const auto filiform = g.central_extension(ce.wedge(1,x,1,z));
  s.equal("nontrivial extension raises nilpotency class",dimensions(filiform.lower_central_series()),Tuple{4,2,1,0});
  s.equal("exact extension splits off a central line",g.central_extension(ce.apply(1,z)).center().cols,std::size_t{2});
  const ChevalleyEilenberg f(filiform);
  compare(s,"four-dimensional filiform",f,{1,2,2,2,1});
  s.equal("alternating differential on z wedge w",f.apply(2,{0,0,0,0,0,1}),Vector{0,-1,0,0});
  // Rank-two Heisenberg. In low degrees the primitive forms have
  // dimensions binom(4,k) - binom(4,k-2). Duality gives the rest.
  const Algebra h5(5,{{0,2,4,1},{1,3,4,1}});
  compare(s,"five-dimensional Heisenberg",ChevalleyEilenberg(h5),{1,4,5,5,4,1});
  // Fialowski & Mandal (2025), sec. 3, adjoint dimensions at rank two.
  compare(s,"five-dimensional adjoint",ChevalleyEilenberg(h5,h5.adjoint_module()),{1,11,20,21,15,4});
  const auto h7 = Algebra(6).central_extension({0,0,1,0,0, 0,0,1,0, 0,0,1, 0,0, 0});
  compare(s,"seven-dimensional canonical commutators",ChevalleyEilenberg(h7),{1,6,14,14,14,14,6,1});
}

void simple_and_mixed(morphe::Suite& s) {
  const Algebra g(3,{{0,1,2,1},{0,2,0,-2},{1,2,1,2}});  // E,F,H
  Matrix e(2,2), f(2,2), h(2,2);
  e(0,1) = f(1,0) = h(0,0) = 1;
  h(1,1) = -1;
  const auto matrix_algebra = Algebra::from_matrices({e,f,h});
  s.require("matrix commutators recover sl2 constants",matrix_algebra.adjoint_module().action == g.adjoint_module().action);
  s.equal("sl2 Killing form from 4 trace(XY)",g.killing().a,Vector{0,4,0,4,0,0,0,0,8});
  s.equal("sl2 Killing determinant",g.killing().determinant(),Q(-128));
  s.require("sl2 structure",g.semisimple() && !g.solvable() && !g.nilpotent() && !g.center().cols && !g.radical().cols);
  s.equal("perfect algebras stabilize immediately",dimensions(g.derived_series()),Tuple{3});
  compare(s,"sl2 scalar",ChevalleyEilenberg(g),{1,0,0,1});
  compare(s,"sl2 adjoint",ChevalleyEilenberg(g,g.adjoint_module()),{0,0,0,0});
  const ChevalleyEilenberg defining(g,Module{2,{e,f,h}});
  compare(s,"sl2 defining module",defining,{0,0,0,0});
  s.equal("left action in d0",defining.apply(0,{2,3}),Vector{3,0,0,2,2,-3});
  s.require("wedge rejects nonscalar coefficients",rejects([&]{ (void)defining.wedge(0,{1},0,{1}); }));
  s.require("nonclosed matrix span",rejects([&]{ (void)Algebra::from_matrices({e,f}); }));
  s.require("dependent matrix family",rejects([&]{ (void)Algebra::from_matrices({e,e}); }));
  s.require("invalid representation",rejects([&]{ (void)ChevalleyEilenberg(g,Module{2,{f,e,h}}); }));

  // The affine action of sl2 on the plane, with a mixed basis H+P.
  Matrix a(3,3), b(3,3), c(3,3), p(3,3), q(3,3);
  a(0,1) = b(1,0) = c(0,0) = p(0,2) = q(1,2) = 1;
  c(1,1) = -1;
  const auto mixed = Algebra::from_matrices({a,b,c+p,p,q});
  s.equal("perfect semidirect product",dimensions(mixed.derived_series()),Tuple{5});
  s.require("perfect with nonzero radical",mixed.radical().cols == 2 && !mixed.semisimple() && !mixed.center().cols);
  s.require("translations annihilate the Killing form",(mixed.killing()*mixed.radical()).is_zero());
  compare(s,"sl2 acting on translations",ChevalleyEilenberg(mixed),{1,0,1,1,0,1});
}

void solvable(morphe::Suite& s) {
  const Algebra affine(2,{{0,1,1,1}});
  s.require("solvable non-nilpotent affine line",affine.solvable() && !affine.nilpotent());
  s.equal("affine derived series",dimensions(affine.derived_series()),Tuple{2,1,0});
  s.equal("affine lower central series",dimensions(affine.lower_central_series()),Tuple{2,1});
  s.equal("affine Killing form",affine.killing().a,Vector{1,0,0,0});
  s.require("solvable radical can exceed Killing kernel",affine.radical().cols == 2);
  compare(s,"affine trivial",ChevalleyEilenberg(affine),{1,1,0});
  auto character = affine.trivial_module();
  character.action[0](0,0) = 1;
  compare(s,"affine resonant character",ChevalleyEilenberg(affine,character),{0,1,1});
  character.action[0](0,0) += morphe::arithmetic::pow(Q(2),-160);
  compare(s,"affine nonresonant by 2^-160",ChevalleyEilenberg(affine,character),{0,0,0});
  const Q tiny = Q(1,7)*morphe::arithmetic::pow(Q(2),-160);
  const Algebra scaled(2,{{0,1,1,tiny}});
  s.equal("exact small Killing entry",scaled.killing()(0,0),tiny*tiny);
  s.equal("exact small pivot in differential",ChevalleyEilenberg(scaled).betti_numbers(),Tuple{1,1,0});
  const Algebra direct(3,{{0,1,1,1}});
  s.require("reject extension by a nonclosed two-form",rejects([&]{ (void)direct.central_extension({0,0,1}); }));
}

void edges(morphe::Suite& s) {
  compare(s,"zero algebra",ChevalleyEilenberg(Algebra(0)),{1});
  compare(s,"zero module",ChevalleyEilenberg(Algebra(0),Module{0,{}}),{0});
  compare(s,"abelian exterior algebra",ChevalleyEilenberg(Algebra(4)),{1,4,6,4,1});
  const Algebra g(3);
  s.require("abelian center",g.center() == Matrix::identity(3));
  s.require("Jacobi fails",rejects([]{ Algebra bad(3,{{0,1,0,1},{1,2,1,1},{0,2,2,-1}}); }));
  s.require("orientation",rejects([]{ Algebra bad(2,{{1,0,0,1}}); }));
  s.require("duplicates",rejects([]{ Algebra bad(2,{{0,1,0,1},{0,1,0,2}}); }));
  s.require("out-of-range term",rejects([]{ Algebra bad(1,{{0,1,1,1}}); }));
  s.require("out-of-range query",rejects([&]{ (void)g.constant(3,0,0); }));
  s.require("short vector",rejects([&]{ (void)g.bracket({},{1,2,3}); }));
  s.require("size overflow",rejects([]{ Algebra bad(std::numeric_limits<std::size_t>::max()); }));
  s.require("dense budget",rejects([&]{ ChevalleyEilenberg bad(g,g.trivial_module(),10); }));
  s.require("malformed module",rejects([&]{ ChevalleyEilenberg bad(g,{1,{Matrix(1,1)}}); }));
  s.require("broken matrix storage",rejects([&]{
    auto m = g.trivial_module();
    m.action[0].a.clear();
    g.check_module(m);
  }));
  s.require("wrong cochain length",rejects([&]{ (void)ChevalleyEilenberg(g).apply(1,{1}); }));
}
}  // namespace

int main() {
  morphe::Suite s;
  heisenberg(s);
  simple_and_mixed(s);
  solvable(s);
  edges(s);
  return s.done();
}
