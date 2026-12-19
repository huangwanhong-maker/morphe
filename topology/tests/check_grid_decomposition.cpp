#include "grid_cases.hpp"
#include <set>
using namespace grid_tests;

static void endomorphism_types(Suite& s) {
  auto field = four_planes({2,{{1},{0,1}}});
  auto dual_numbers = four_planes({2,{{0},{0,1}}});
  auto repeated = four_planes({2,{{0},{1}}});
  for (const auto* m : {&field,&dual_numbers,&repeated}) {
    auto ks = g::decompose(*m);
    s.require("Fitting decomposition verified",g::verify(*m,ks));
    s.require("noninterval geometry",!ks.interval_decomposable());
    s.require("nonscalar endomorphism tests used",ks.probes > 0);
  }
  s.equal("quadratic field dimension",g::hom(field,field).size(),2u);
  s.equal("dual number dimension",g::hom(dual_numbers,dual_numbers).size(),2u);
  s.equal("matrix algebra dimension",g::hom(repeated,repeated).size(),4u);
  s.require("field extension still indecomposable over F2",g::indecomposable(field));
  s.require("radical does not force a splitting",g::indecomposable(dual_numbers));
  s.require("two equivalent factors",g::decompose(repeated).class_of == Column{0,0});
  s.require("same dimensions",field.dimensions == dual_numbers.dimensions);
  auto both = g::direct_sum(field,dual_numbers);
  auto classes = g::decompose(both);
  s.require("equal dimensions need not mean isomorphic",classes.class_of == Column{0,1});
  s.require("mixed decomposition verified",g::verify(both,classes));
  rejects<std::length_error>(s,"budget failure is inconclusive",[&] {
    g::Limits limits;
    limits.probes = 2;
    g::decompose(dual_numbers,limits);
  });
}

static void changes(Suite& s) {
  auto a = stations(false).module;
  auto b = stations(true).module;
  auto original = g::direct_sum(g::direct_sum(a,b),a);
  std::mt19937 rng(9033);
  bool ok = true, iso = true, multiplicities = true;
  for (int i = 0; i < 30; ++i) {
    auto m = scramble(original,rng);
    auto ks = g::decompose(m);
    ok &= g::verify(m,ks) && ks.factors.size() == 4;
    iso &= std::set<std::size_t>(ks.class_of.begin(),ks.class_of.end()).size() == 3;
    std::size_t intervals = 0;
    for (auto& factor : ks.factors) intervals += g::is_interval(factor.module);
    multiplicities &= intervals == 2;
  }
  s.require("thirty changes of local bases",ok);
  s.require("isomorphism classes survive mixing",iso);
  s.require("mixed interval and noninterval parts",multiplicities);
  auto many = g::decompose({1,1,{8},{},{}});
  s.require("large endomorphism ring, small factorization",many.class_of == Column(8,0));
}

static void diamonds(Suite& s) {
  auto samples = grid_examples::diamonds();
  s.equal("all commuting square controls",samples.size(),136u);
  std::size_t valid = 0, agreeing = 0;
  for (const auto& [code,m] : samples) {
    (void)code;
    auto ks = g::decompose(m);
    valid += g::verify(m,ks) && ks.interval_decomposable();
    bool same = true;
    for (const auto& region : g::intervals(2,2)) {
      Column dims(4);
      for (auto i : region) dims[i] = 1;
      std::size_t count = 0;
      for (const auto& factor : ks.factors) count += factor.module.dimensions == dims;
      same &= g::split_copies(m,region).multiplicity() == count;
    }
    agreeing += same;
  }
  s.equal("verified interval decompositions",valid,samples.size());
  s.equal("local pairing and Fitting agree on every interval",agreeing,samples.size());
}

static void corruption(Suite& s) {
  auto a = stations(true).module;
  auto ks = g::decompose(a);
  auto bad = ks;
  bad.class_of[0] = 8;
  s.require("bad class grouping",!g::verify(a,bad));
  bad = ks;
  bad.factors[1].inclusion.at[8].columns[0].clear();
  s.require("broken inclusion",!g::verify_split(a,bad.factors));
  bad = ks;
  bad.factors[0].retraction.at[8].columns[0] = {88};
  s.require("bad retraction index",!g::verify_split(a,bad.factors));
  bad = ks;
  bad.factors.push_back(ks.factors.back());
  s.require("redundant factor",!g::verify_split(a,bad.factors));
  bad = ks;
  bad.factors.pop_back();
  s.require("missing factor",!g::verify_split(a,bad.factors));
  auto id = g::impl::identity(a);
  g::Decomposition trivial{{{a,id,id}},{0}};
  s.require("identity is a valid splitting",g::verify_split(a,trivial.factors));
  s.require("identity misses indecomposable factors",!g::verify(a,trivial));
  GridModule zero{2,1,{0,0},{{0,{}}},{}};
  s.require("zero module",!g::indecomposable(zero) && g::verify(zero,g::decompose(zero)) &&
            g::decompose(zero).factors.empty());
}

int main() {
  Suite s;
  endomorphism_types(s);
  changes(s);
  ::diamonds(s);
  corruption(s);
  return s.done();
}
