#include "grid_cases.hpp"
using namespace grid_tests;

static void chains(Suite& s) {
  bool exact = true, natural = true;
  std::size_t count = 0;
  for (std::size_t a = 0; a < 5; ++a)
    for (auto b = a; b < 5; ++b)
      for (std::size_t c = 0; c < 5; ++c)
        for (auto d = c; d < 5; ++d) {
          auto source = g::interval(5,1,support(a,b));
          auto target = g::interval(5,1,support(c,d));
          auto h = g::hom(source,target);
          exact &= h.size() == std::size_t(c <= a && a <= d && d <= b);
          for (const auto& f : h)
            natural &= g::natural(source,target,f);
          ++count;
        }
  s.equal("ordered pairs of chain intervals",count,225u);
  s.require("oriented endpoints control Hom",exact);
  s.require("every returned basis map commutes",natural);
}

static void systems(Suite& s) {
  auto a = stations(false).module, b = stations(true).module;
  auto c = g::direct_sum(a,b);
  s.equal("scalar endomorphism ring",g::hom(a,a).size(),1u);
  s.equal("split ring dimension",g::hom(b,b).size(),2u);
  s.equal("covariant additivity",g::hom(b,c).size(),g::hom(b,a).size()+g::hom(b,b).size());
  s.equal("contravariant additivity",g::hom(c,a).size(),g::hom(a,a).size()+g::hom(b,a).size());
  s.equal("duality reverses arrows",g::hom(a,b).size(),g::hom(dual(b),dual(a)).size());

  std::mt19937 rng(65138);
  auto mixed = scramble(c,rng);
  auto end = g::hom(mixed,mixed);
  s.equal("basis invariance",end.size(),g::hom(c,c).size());
  bool valid = true;
  z::Columns encoded;
  std::size_t length = 0;
  for (auto d : mixed.dimensions) length += d*d;
  for (const auto& f : end) {
    valid &= g::natural(mixed,mixed,f);
    Column support;
    std::size_t i = 0;
    for (const auto& m : f.at)
      for (const auto& v : m.columns) {
        for (auto j : v) support.push_back(i+j);
        i += m.rows;
      }
    encoded.push_back(support);
  }
  s.require("scrambled endomorphisms natural",valid);
  s.equal("independent basis",z::rank(Map{length,encoded}),end.size());
  auto f = g::hom(a,a).at(0);
  f.at.back().columns[0].clear();
  s.require("reject noncommuting transformation",!g::natural(a,a,f));
  f.at.back().columns[0] = {0,0};
  s.require("reject invalid sparse vector",!g::natural(a,a,f));
  f.at.clear();
  s.require("reject missing components",!g::natural(a,a,f));
}

int main() {
  Suite s;
  chains(s);
  systems(s);
  GridModule zero{1,1,{0},{},{}}, line{1,1,{1},{},{}};
  s.require("zero Hom spaces",g::hom(zero,line).empty() && g::hom(line,zero).empty());
  auto a = g::interval(2,2,{0,1,2,3});
  auto bad = a;
  bad.vertical[0].columns[0].clear();
  rejects(s,"source square fails to commute",[&] { g::hom(bad,a); });
  bad = a;
  bad.horizontal[0].columns[0] = {1};
  rejects(s,"invalid target map",[&] { g::hom(a,bad); });
  rejects(s,"grid mismatch",[&] { g::direct_sum(line,a); });
  rejects<std::length_error>(s,"sum size",[&] { g::direct_sum(a,a,{4}); });
  GridModule plane{1,1,{2},{},{}};
  rejects<std::length_error>(s,"variable budget",[&] { g::hom(plane,plane,{3}); });
  rejects<std::length_error>(s,"basis budget",[&] { g::hom(plane,plane,{10,4}); });
  rejects<std::length_error>(s,"unrepresentable dimension",[] {
    GridModule bad{1,1,{SIZE_MAX},{},{}};
    g::hom(bad,bad);
  });
  return s.done();
}
