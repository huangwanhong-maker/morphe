#include "grid_cases.hpp"
#include <set>
using namespace grid_tests;

static void networks(Suite& s) {
  auto h = stations(false), q = stations(true);
  const auto& a = h.module;
  const auto& b = q.module;
  s.require("equal pointwise dimensions",a.dimensions == b.dimensions &&
            a.dimensions == Column{0,0,1,0,1,2,1,2,2});
  s.require("same ordinary rank function",z::signed_rectangles(z::GridRanks(a)) ==
                                          z::signed_rectangles(z::GridRanks(b)));
  s.require("same generator, relation and syzygy counts",z::bigraded_betti(a) == z::bigraded_betti(b));
  s.equal("independent terminal lines",g::generalized_rank(a,outer),0u);
  s.equal("coincident terminal lines",g::generalized_rank(b,outer),1u);
  s.require("different decomposition type",g::indecomposable(a) && !g::indecomposable(b));
  const std::array walk{Grade{0,2},Grade{2,2},Grade{2,0}};
  for (const auto* m : {&a,&b}) {
    auto zigzag = z::restrict_path(*m,walk);
    s.equal("boundary walk agrees with generalized rank",z::rank_invariant(zigzag)[0][2],
            g::generalized_rank(*m,outer));
  }
  auto w = g::obstruction(a,rim);
  s.require("three-line obstruction",w && g::verify(a,rim,*w));
  s.require("no obstruction after filling the quadrilateral",!g::obstruction(b,rim));
  s.require("top lines all distinct",std::set<Column>{w->a,w->b,w->c}.size() == 3);
  auto realized = h.cycle({2,2},w->a);
  s.equal("obstruction lifts to triangle",realized.size(),3u);
  auto broken = *w;
  broken.functional.clear();
  s.require("broken functional",!g::verify(a,rim,broken));
  broken = *w;
  broken.b = broken.c;
  s.require("broken dependence",!g::verify(a,rim,broken));
  broken.a = {99};
  s.require("invalid sparse coordinates",!g::verify(a,rim,broken));

  // Endpoint lifts in the split module agree in homology. A lift need
  // not choose the same chain when both routes bound the attached patch.
  auto bar = g::split_copies(b,outer);
  s.equal("outer summand multiplicity",bar.multiplicity(),1u);
  auto& f = bar.inclusions.at(0);
  auto first = q.cycle({0,2},f.at[6].columns[0]), second = q.cycle({2,0},f.at[2].columns[0]);
  s.require("two distinct named routes",first != second);
  auto zigzag = z::restrict_path(b,walk);
  s.require("one class after inclusion",z::map_vector(zigzag.arrows[0].map,{0}) ==
            z::map_vector(zigzag.arrows[1].map,{0}));
}

static void spaces(Suite& s) {
  const g::Fan outgoing{{0,0},{Grade{2,0},Grade{1,1},Grade{0,2}},g::Spaces::outgoing_kernels};
  auto input = stations(false).module;
  auto m = dual(input);
  auto witness = g::obstruction(m,outgoing);
  s.require("kernel obstruction",witness && g::verify(m,outgoing,*witness));
  s.require("kernel test after splitting",!g::obstruction(dual(stations(true).module),outgoing));
  auto all = g::interval(3,3,support(0,8));
  auto extended = g::direct_sum(input,all);
  auto w = g::obstruction(extended,rim);
  s.require("shared intersection",w && g::verify(extended,rim,*w));
  auto bad = *w;
  z::detail::add(bad.functional,{2});
  s.require("dual must kill intersection",!g::verify(extended,rim,bad));
  std::mt19937 rng(427);
  bool valid = true;
  for (int i = 0; i < 30; ++i) {
    auto mixed = scramble(extended,rng);
    auto obs = g::obstruction(mixed,rim);
    valid &= obs && g::verify(mixed,rim,*obs);
  }
  s.require("coordinate-independent failure",valid);
  auto [a,b] = same_ranks();
  s.require("identical rank diagrams distinguished by witness",g::obstruction(a,rim) && !g::obstruction(b,rim));
  auto missing = rim;
  missing.leaves[1] = missing.leaves[0];
  s.require("one failed search proves nothing",!g::obstruction(input,missing) && g::indecomposable(input));
  rejects(s,"reversed grade order",[&] { g::obstruction(input,{{0,0},rim.leaves}); });
  rejects(s,"invalid fan type",[&] { g::obstruction(input,{rim.center,rim.leaves,g::Spaces(31)}); });
}

int main() {
  Suite s;
  networks(s);
  spaces(s);
  return s.done();
}
