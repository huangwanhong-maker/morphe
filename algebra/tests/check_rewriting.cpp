#include <morphe/algebra/rewriting.hpp>
#include <morphe/algebra/cosets.hpp>
#include <morphe/check.hpp>
using namespace morphe::algebra;
namespace rw = rewriting;
namespace {
template <class F> bool rejects(F f) {
  try {
    f();
  } catch (const std::exception&) {
    return true;
  }
  return false;
}
void finite(morphe::Suite& s, Presentation p, int n) {
  const auto in = rw::group(p);
  rw::System sys(in);
  s.require("certificate and all critical pairs", rw::verify(in, sys.certificate()));
  auto size = sys.cardinality();
  s.require("finite accepted language", size && *size == Integer(n));
  const auto spheres = sys.growth(n);
  Integer sum;
  for (const auto& x : spheres)
    sum += x;
  s.require("rank distribution", sum == Integer(n) && spheres.back().is_zero());
  // Independent Todd-Coxeter regular action, with the same generator order.
  cosets::Action g(p);
  auto words = g.representatives();
  bool ok = words.size() == static_cast<size_t>(n);
  for (size_t i = 0; i < words.size(); ++i) {
    const auto& w = words[i];
    ok &= sys.irreducible(w) && sys.normal(w) == w;
    for (auto a : in.alphabet) {
      Word step = w;
      step.push_back(a);
      auto result = sys.reduce_with_trace(step);
      ok &= sys.replay(step, result) && result.normal == words[g.walk({a}, i)];
    }
  }
  s.require("normal forms agree with independent shortest coset names", ok);
}
} // namespace
int main() {
  morphe::Suite s;
  finite(s, {}, 1);
  finite(s, {1, {{1}}, {}}, 1);
  finite(s, {1, {Word(11, 1)}, {}}, 11);
  finite(s, {2, {{1, 1}, {2, 2, 2}, {1, 2, 1, 2}}, {}}, 6);
  finite(s, {2, {{1, 1, 1, 1}, {2, 2, -1, -1}, {2, 1, -2, 1}}, {}}, 8); // quaternion group
  finite(s, {2, {{1, 1}, {2, 2, 2}, {1, 2, 1, 2, 1, 2}}, {}}, 12);
  const rw::Input commutative = rw::group({2, {{1, 2, -1, -2}}, {}});
  rw::System z2(commutative);
  s.require("infinite abelian group", !z2.cardinality() && rw::verify(commutative, z2.certificate()));
  auto growth = z2.growth(60);
  bool ok = true;
  for (int i = 1; i <= 60; ++i)
    ok &= growth[i] == Integer(4 * i);
  s.require("diamond spheres in the integer lattice", ok);
  s.require("normal form in Z²", z2.normal({-2, 1, 2, 2, -1, -1, 2}) == Word{-1, 2, 2});
  auto proof = z2.certificate();
  proof.pop_back();
  s.require("incomplete system lacks confluence", !rw::verify(commutative, proof));
  proof = z2.certificate();
  proof.back().reason = {rw::Origin::overlap, proof.size(), 0, 0};
  s.require("reject circular justification", !rw::verify(commutative, proof));
  proof = z2.certificate();
  proof.front().oriented.right = {1};
  s.require("reject an extra relation", !rw::verify(commutative, proof));
  s.require("missing equations", !rw::verify(commutative, {}));
  const Word w{-1, 2, 1, 1, -2, 2, 1, -2};
  auto trace = z2.reduce_with_trace(w);
  s.require("replay and normality", z2.replay(w, trace) && trace.normal == Word{1, 1});
  trace.moves[0].position = std::numeric_limits<size_t>::max();
  s.require("reject position outside word", !z2.replay(w, trace));
  s.require("unfinished trace", !z2.replay(w, {w, {}}));

  const auto free = rw::group({2, {}, {}});
  rw::System f2(free);
  auto spheres = f2.growth(85);
  Integer count = 4;
  ok = spheres.front() == Integer(1) && !f2.cardinality();
  for (int i = 1; i <= 85; ++i) {
    ok &= spheres[i] == count;
    count *= 3;
  }
  s.require("arbitrary precision free group growth", ok);
  // A one-sided inverse defines the bicyclic monoid. The reverse
  // product is irreducible and distinct from the empty word.
  const rw::Input bicyclic{{1, 2}, {{{1, 2}, {}}}};
  rw::System bc(bicyclic);
  s.require("one-sided inverse", bc.normal({1, 2}).empty() && bc.normal({2, 1}) == Word{2, 1});
  s.require("bicyclic monoid growth", bc.growth(47).back() == Integer(48) && !bc.cardinality());
  // ab=1, aba=b forces a=b via a nested redex and then bb=1.
  rw::Input included{{1, 2}, {{{1, 2, 1}, {2}}, {{1, 2}, {}}}};
  rw::System nested(included);
  s.require("strict inclusion critical pair", rw::verify(included, nested.certificate()) &&
                                                  nested.cardinality() == Integer(2) && nested.normal({2, 1}).empty());
  rw::Input idempotent{{3, 7}, {{{7, 3}, {3, 7}}, {{3, 3}, {3}}, {{7, 7}, {7}}}};
  rw::System sets(idempotent);
  s.require("commutative idempotent monoid",
            sets.cardinality() == Integer(4) && sets.normal({7, 7, 3, 7, 3, 3}) == Word{3, 7});
  s.require("word validator", rejects([&] { sets.irreducible({1}); }) && rejects([&] { sets.normal({-7}); }));
  s.require("invalid alphabet",
            rejects([] { rw::System bad({{1, 1}, {}}); }) && rejects([] { rw::System bad({{0}, {}}); }));
  s.require("invalid equation", rejects([] { rw::System bad({{1}, {{{2}, {}}}}); }));
  s.require("bound on rules", rejects([&] { rw::System bad(commutative, {3}); }));
  s.require("bound on overlap work", rejects([&] { rw::System bad(commutative, {512, 25}); }));
  s.require("bound on intermediate lengths", rejects([&] { rw::System bad(commutative, {512, 500000, 3}); }));
  return s.done();
}
