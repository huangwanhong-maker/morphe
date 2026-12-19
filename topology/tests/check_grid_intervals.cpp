#include "grid_cases.hpp"
#include <map>
#include <set>
using namespace grid_tests;

static void staircases(Suite& s) {
  const std::size_t expected[]{0,1,11,83,678};
  for (std::size_t n = 1; n <= 4; ++n) {
    auto all = g::intervals(n,n);
    s.equal("known staircase count",all.size(),expected[n]);
    s.equal("no duplicate supports",std::set<Column>(all.begin(),all.end()).size(),all.size());
    bool valid = true;
    for (const auto& interval : all) valid &= g::is_interval(g::interval(n,n,interval));
    s.require("every generated interval is a commutative module",valid);
  }
  s.equal("one-dimensional chain",g::intervals(1,10).size(),55u);
  s.require("empty support",!g::valid_support(3,2,{}));
  s.require("row with gap",!g::valid_support(3,2,{0,2}));
  s.require("missing row",!g::valid_support(2,3,{0,4}));
  s.require("touching corners disconnected",!g::valid_support(2,2,{1,2}));
  s.require("nonconvex corner",!g::valid_support(2,2,{0,1,3}));
  s.require("inverted staircase",!g::valid_support(3,2,{0,1,4,5}));
  s.require("valid staircase",g::valid_support(3,2,{1,2,3,4}));
  s.require("indices must be sorted",!g::valid_support(2,2,{1,0}));
  auto broken = g::interval(2,1,{0,1});
  broken.horizontal[0].columns[0].clear();
  s.require("active arrow cannot vanish",!g::is_interval(broken));
  rejects(s,"outside grid",[] { g::interval(1,1,{1}); });
  rejects<std::length_error>(s,"enumeration budget",[] { g::intervals(3,3,{100,10000,1,82}); });
}

static bool rectangle_ranks(const GridModule& m) {
  auto ranks = z::GridRanks(m);
  for (std::size_t x = 0; x < m.width; ++x)
    for (std::size_t y = 0; y < m.height; ++y)
      for (auto u = x; u < m.width; ++u)
        for (auto v = y; v < m.height; ++v) {
          Column rectangle;
          for (auto b = y; b <= v; ++b)
            for (auto a = x; a <= u; ++a) rectangle.push_back(b*m.width+a);
          if (g::generalized_rank(m,rectangle) != ranks.at({x,y},{u,v})) return false;
        }
  return true;
}

static void copies(Suite& s) {
  auto k = g::interval(3,3,outer);
  auto m = stations(false).module;
  for (int i = 0; i < 3; ++i) m = g::direct_sum(m,k);
  std::mt19937 rng(77811);
  auto mixed = scramble(m,rng);
  auto split = g::split_copies(mixed,outer);
  s.equal("three copies found",split.multiplicity(),3u);
  for (std::size_t i = 0; i < split.multiplicity(); ++i) {
    s.require("inclusion is natural",g::natural(k,mixed,split.inclusions[i]));
    s.require("retraction is natural",g::natural(mixed,k,split.retractions[i]));
    for (std::size_t j = 0; j < split.multiplicity(); ++j) {
      bool pairing = true;
      for (auto p : outer) {
        const auto& v = split.inclusions[i].at[p].columns.at(0);
        pairing &= z::map_vector(split.retractions[j].at[p],v) == (i == j ? Column{0} : Column{});
      }
      s.require("simultaneously split witness",pairing);
    }
  }
  s.require("all rectangular queries reduce to ordinary transport",rectangle_ranks(mixed));
}

static void signed_diagram(Suite& s) {
  auto m = stations(false).module;
  auto terms = g::diagram(m);
  std::map<Column,std::int64_t> weights;
  bool no_summands = true;
  for (const auto& t : terms) {
    no_summands &= !t.multiplicity;
    if (t.weight) weights[t.support] = t.weight;
  }
  s.require("no actual interval summand",no_summands);
  s.equal("four signed terms",weights.size(),4u);
  s.equal("negative weight",weights[{5,7,8}],-1);
  bool reconstructed = true;
  for (auto& region : g::intervals(3,3)) {
    std::int64_t sum = 0;
    for (auto& [support,w] : weights)
      if (std::includes(support.begin(),support.end(),region.begin(),region.end())) sum += w;
    reconstructed &= sum == std::int64_t(g::generalized_rank(m,region));
  }
  s.require("reconstruct all 83 generalized ranks",reconstructed);
  auto [a,b] = same_ranks();
  auto da = g::diagram(a), db = g::diagram(b);
  bool same = da.size() == db.size();
  std::size_t na = 0, nb = 0;
  for (std::size_t i = 0; i < std::min(da.size(),db.size()); ++i) {
    same &= da[i].support == db[i].support && da[i].weight == db[i].weight &&
            da[i].weight >= 0 && da[i].rank == db[i].rank;
    na += da[i].multiplicity;
    nb += db[i].multiplicity;
  }
  s.require("identical nonnegative generalized diagrams",same);
  s.require("different actual interval multiplicities",na == 1 && nb == 3);
  s.require("generalized ranks do not decide decomposability",
            !g::decompose(a).interval_decomposable() && g::decompose(b).interval_decomposable());
  auto q = stations(true).module;
  s.equal("local rank after dropping boundary",g::generalized_rank(q,{8}),2u);
  s.equal("no global singleton",g::split_copies(q,{8}).multiplicity(),0u);
}

int main() {
  Suite s;
  staircases(s);
  copies(s);
  signed_diagram(s);
  return s.done();
}
