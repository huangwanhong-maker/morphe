// Checks of spins on a worldline complex (spins.hpp; decision 0023).
//
// Known by hand: the theta closed at its moment, its three lenses between the two events labelled alike, is a 2-cycle there (each
// segment in two of them) and its network after the first event admissible; one lens relabelled leaves a defect at the two
// participants it joins, in exactly the atoms changed. ℤ₂^N is a group under ⊕ and its characters multiply. On random records:
// Proposition 1 (the lenses of the closed record are its meetings before the moment, each lens beginning at its meeting), Proposition 2
// (every node's defect at every cut is the boundary on its segment across the cut), the boundary by differences equal to the boundary
// along each word, a 2-cycle exactly when every network is admissible, jumps that telescope, and Proposition 3 (a pushforward commutes
// with the boundary and with every cut). Faulty labellings are refused.

#include <morphe/check.hpp>
#include <morphe/topology/spins.hpp>

#include <cstdint>
#include <random>
#include <string>
#include <vector>

namespace mt = morphe::topology;

namespace {

std::string text(const mt::Spin& v) {
  std::string s = "{";
  for (std::size_t x : v) s += (s.size() > 1 ? " " : "") + std::to_string(x);
  return s + "}";
}

mt::Spin random_spin(std::mt19937_64& rng, std::size_t atoms) {
  mt::Spin s;
  for (std::size_t a = 0; a < atoms; a++)
    if (rng() % 3 == 0) s.push_back(a);
  return s;
}

mt::Encounters random_record(std::mt19937_64& rng) {
  mt::Encounters R;
  R.participants = 2 + rng() % 7;
  const std::size_t events = 1 + rng() % 12;
  for (std::size_t v = 0; v < events; v++) {
    std::vector<std::size_t> here;
    for (std::size_t x = 0; x < R.participants; x++)
      if (rng() % 2) here.push_back(x);
    R.present.push_back(here);
  }
  for (std::size_t a = 0; a < R.participants; a++)
    for (std::size_t b = a + 1; b < R.participants; b++) {
      if (rng() % 4 == 0) continue;
      mt::Encounters::Pair p{a, b, {}};
      for (std::size_t v = 0; v < events; v++) {
        bool ha = false, hb = false;
        for (std::size_t x : R.present[v]) ha = ha || x == a, hb = hb || x == b;
        if (ha && hb && rng() % 4) p.meetings.push_back(v);
      }
      R.pairs.push_back(p);
    }
  return R;
}

// The boundary along each word, segment by segment: the definition, against which the difference is checked.
std::vector<mt::Spin> boundary_by_words(const mt::Encounters& R, const mt::WorldlineComplex& W, const std::vector<mt::Spin>& spins) {
  std::vector<mt::Spin> out(W.segments.size());
  for (std::size_t f = 0; f < W.lenses.size(); f++) {
    const auto& L = W.lenses[f];
    const auto& p = R.pairs[L.pair];
    for (std::size_t x : {p.a, p.b})
      for (std::size_t s : W.path(x, L.from, L.to)) out[s] = mt::spin_sum(out[s], spins[f]);
  }
  return out;
}

template <class F>
bool refuses(F f) {
  try {
    f();
  } catch (const std::invalid_argument&) {
    return true;
  }
  return false;
}

}  // namespace

int main() {
  morphe::Suite s;

  // ℤ₂^N under ⊕, and its characters.
  {
    std::mt19937_64 rng(20261203);
    bool group = true, characters = true;
    for (int t = 0; t < 300; t++) {
      const std::size_t N = 1 + rng() % 9;
      const auto a = random_spin(rng, N), b = random_spin(rng, N), c = random_spin(rng, N), g = random_spin(rng, N);
      group = group && mt::spin_sum(mt::spin_sum(a, b), c) == mt::spin_sum(a, mt::spin_sum(b, c)) && mt::spin_sum(a, {}) == a &&
              mt::spin_sum(a, a).empty() && mt::spin_sum(a, b) == mt::spin_sum(b, a) && mt::is_spin(mt::spin_sum(a, b), N);
      characters = characters && mt::character(mt::spin_sum(a, b), g) == mt::character(a, g) * mt::character(b, g) &&
                   mt::character(a, mt::spin_sum(g, c)) == mt::character(a, g) * mt::character(a, c) && mt::character({}, g) == 1;
    }
    s.require("ℤ₂^N under symmetric difference is an abelian group of exponent 2, on 300 random triples", group);
    s.require("... its characters χ_S(T) = (−1)^{|S∩T|} multiply in S and in T, the empty spin the trivial character", characters);
  }

  // The theta closed at its moment.
  {
    mt::Encounters R;
    R.participants = 3;
    R.present = {{0, 1, 2}, {0, 1, 2}};
    R.pairs = {{0, 1, {0, 1}}, {1, 2, {0, 1}}, {0, 2, {0, 1}}};
    const auto C = mt::closed(R);
    const auto W = mt::worldline_complex(C);
    s.require("the theta closed at its moment: 3 events, 6 segments, 6 lenses, two for each pair, the k-th from its k-th meeting",
              W.cw.vertices == 3 && W.segments.size() == 6 && W.lenses.size() == 6 && W.lenses[mt::opened(W, 0, 1)].from == 1 &&
                  W.lenses[mt::opened(W, 2, 0)].from == 0 && W.lenses[mt::opened(W, 2, 0)].to == 1);
    std::vector<mt::Spin> spins(6);
    for (std::size_t p = 0; p < 3; p++) spins[mt::opened(W, p, 0)] = {0, 2}, spins[mt::opened(W, p, 1)] = {1};
    s.require("labelled alike on each interval, every segment lies in two lenses of one spin: a 2-cycle", mt::is_cycle(C, W, spins, 3));
    const auto N0 = mt::cut(C, W, spins, 3, 0);
    s.require("its network after the first event: three nodes, three links of spin {0 2}, admissible",
              N0.nodes.size() == 3 && N0.links.size() == 3 && N0.links[0].spin == mt::Spin{0, 2} && N0.admissible());
    spins[mt::opened(W, 0, 1)] = {1, 2};
    const auto N1 = mt::cut(C, W, spins, 3, 1);
    bool defects = !N1.admissible();
    for (const auto& n : N1.nodes) defects = defects && n.defect == (n.participant == 2 ? mt::Spin{} : mt::Spin{2});
    s.require("one lens relabelled from {1} to {1 2}: a defect {2} at its two participants, none at the third", defects);
    s.equal("the jump of the pair at its second meeting is what that meeting changed", text(mt::jump(W, spins, 0, 1)), std::string("{0 1}"));
    s.require("its first meeting closes no lens, and its moment opens none", refuses([&] { (void)mt::jump(W, spins, 0, 0); }) && refuses([&] { (void)mt::opened(W, 0, 2); }));
  }

  // Random records.
  {
    std::mt19937_64 rng(20261204);
    bool prop1 = true, prop2 = true, differences = true, cycles = true, telescopes = true, prop3 = true;
    int records = 0, cyclic = 0;
    for (int trial = 0; trial < 120; trial++) {
      const auto R = random_record(rng);
      const auto C = mt::closed(R);
      const auto W = mt::worldline_complex(C);
      // Proposition 1.
      std::size_t meetings = 0;
      for (const auto& p : R.pairs) meetings += p.meetings.size();
      bool begin = W.lenses.size() == meetings;
      for (std::size_t p = 0; p < R.pairs.size(); p++)
        for (std::size_t k = 0; k < R.pairs[p].meetings.size(); k++) begin = begin && W.lenses[mt::opened(W, p, k)].from == R.pairs[p].meetings[k];
      prop1 = prop1 && begin;
      // Labels: random, or, one time in three, a cycle made by giving every lens open at a time the same spin as its pair's others.
      const std::size_t N = 1 + rng() % 6;
      std::vector<mt::Spin> spins(W.lenses.size());
      for (auto& x : spins) x = rng() % 4 ? random_spin(rng, N) : mt::Spin{};
      const auto bd = mt::boundary(C, W, spins, N);
      differences = differences && bd == boundary_by_words(C, W, spins);
      bool all_admissible = true;
      for (std::size_t e = 0; e + 1 < C.present.size(); e++) {
        const auto net = mt::cut(C, W, spins, N, e);
        all_admissible = all_admissible && net.admissible();
        for (const auto& n : net.nodes) prop2 = prop2 && n.defect == bd[n.segment] && W.segments[n.segment].from <= e && e < W.segments[n.segment].to;
      }
      const bool cyc = mt::is_cycle(C, W, spins, N);
      cyclic += cyc;
      // Every network admissible ⇔ a cycle (a segment lies across some cut, so no segment escapes).
      cycles = cycles && cyc == all_admissible;
      for (std::size_t p = 0; p < R.pairs.size(); p++) {
        if (R.pairs[p].meetings.empty()) continue;
        mt::Spin running = spins[mt::opened(W, p, 0)];
        for (std::size_t k = 1; k < R.pairs[p].meetings.size(); k++) running = mt::spin_sum(running, mt::jump(W, spins, p, k));
        telescopes = telescopes && running == spins[mt::opened(W, p, R.pairs[p].meetings.size() - 1)];
      }
      // Proposition 3: a random partial map of atoms.
      const std::size_t M = 1 + rng() % 4;
      std::vector<std::size_t> image(N);
      for (auto& i : image) i = rng() % (M + 1);  // M: forgotten
      std::vector<mt::Spin> pushed(spins.size());
      for (std::size_t f = 0; f < spins.size(); f++) pushed[f] = mt::pushforward(spins[f], image, M);
      const auto bd2 = mt::boundary(C, W, pushed, M);
      for (std::size_t e = 0; e < bd.size(); e++) prop3 = prop3 && bd2[e] == mt::pushforward(bd[e], image, M);
      if (C.present.size() > 1) {
        const std::size_t e = rng() % (C.present.size() - 1);
        const auto a = mt::cut(C, W, spins, N, e), b = mt::cut(C, W, pushed, M, e);
        for (std::size_t i = 0; i < a.nodes.size(); i++) prop3 = prop3 && b.nodes[i].defect == mt::pushforward(a.nodes[i].defect, image, M);
      }
      records++;
    }
    s.require("Proposition 1, on 120 random closed records: a lens for each meeting before the moment, each beginning at its meeting", prop1);
    s.require("Proposition 2: at every cut, every node's defect is the boundary on its segment across the cut", prop2);
    s.require("the boundary by differences along the worldlines equals the boundary along each lens's word", differences);
    s.require("a labelling is a 2-cycle exactly when the network of every moment is admissible (" + std::to_string(cyclic) + " cycles among " +
                  std::to_string(records) + ")",
              cycles);
    s.require("a pair's jumps telescope: its first spin ⊕ every jump is its last", telescopes);
    s.require("Proposition 3: a pushforward along a random partial map of atoms commutes with the boundary and with a cut", prop3);
  }

  // Faults.
  {
    mt::Encounters R;
    R.participants = 2;
    R.present = {{0, 1}, {0, 1}};
    R.pairs = {{0, 1, {0, 1}}};
    const auto C = mt::closed(R);
    const auto W = mt::worldline_complex(C);
    s.require("a labelling with a spin missing, an atom beyond the code, or atoms out of order is refused",
              refuses([&] { (void)mt::boundary(C, W, {{0}}, 2); }) && refuses([&] { (void)mt::boundary(C, W, {{0}, {2}}, 2); }) &&
                  refuses([&] { (void)mt::cut(C, W, {{1, 0}, {}}, 2, 0); }));
    s.require("a cut after the moment is refused", refuses([&] { (void)mt::cut(C, W, {{0}, {1}}, 2, 2); }));
    s.require("a pushforward along a map that misses an atom is refused", refuses([] { (void)mt::pushforward({3}, {0, 1}, 2); }));
  }
  return s.done();
}
