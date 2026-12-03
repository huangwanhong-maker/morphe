// Spins on a worldline complex: a record closed at the moment it is read, its lenses labelled by subsets of a finite set of atoms
// (elements of ℤ₂^N, which also index its characters), the boundary of such a labelling, and the spin network of a moment
// (decision 0023).
//
// Closure. A record of encounters read at a moment is closed by one last event, the moment, at which every participant is present and
// every pair that has met meets (syntaxis's ∂₁). In the worldline complex of the closed record a pair with m meetings before the moment
// has m lenses, the k-th running from its k-th meeting to its next. Proposition 1: the lenses of the closed record are in bijection
// with the meetings of the record before its moment, each lens beginning at its meeting. A labelling of the lenses is therefore a
// labelling of the meetings: what a meeting made of its pair is carried by the lens it opens until the pair meets again.
//
// Spins. For a finite set A of N atoms, ℤ₂^N is the group of subsets of A under symmetric difference ⊕. Its characters are
// χ_S(T) = (−1)^{|S ∩ T|}, indexed by subsets again, so a subset S of A is a spin in the sense of the history domain's ℤ₂ spin foams, one
// bit for each atom: the history's j_f ∈ {0, 1} is the case N = 1, and the empty set, the trivial character, is a cell outside the foam
// (Oeckl 2005, Discrete Gauge Theory, ch. 5, for finite abelian groups; Baez 1998, Class. Quantum Grav. 15, §3). A labelling of the
// lenses by spins is a 2-chain S with coefficients in ℤ₂^N; for each atom a the lenses whose spin contains a form a 2-chain over ℤ/2.
//
// Boundary. The boundary of S is the 1-chain whose value on a segment s is the ⊕ of the spins of the lenses whose attaching word passes
// through s (the signs of a word vanish mod 2). S is a 2-cycle, a spin foam whose Gauss law holds at every edge, exactly when every
// segment's value is empty; the boundary says on which segments, and in which atoms, it is not.
//
// The spin network of a moment. Cutting the complex just after the event e (between e and e + 1 in the order of time) meets each
// participant alive across the cut in one of its segments, and each lens open across the cut in one point. The nodes are those
// participants and the links those lenses, each between its pair's two participants, with its spin. At a node, the ⊕ of the spins of its
// links is the node's defect. The tensor product of the links' characters has a nonzero invariant exactly when the defect is empty: the
// network is admissible at that node. Proposition 2: a node's defect is the boundary of S on the node's segment across the cut. So the
// spin networks of all moments are admissible exactly when S is a 2-cycle.
//
// Proof of Proposition 2. A lens of the pair {x, y} between meetings p < q is attached along x[p, q] · y[p, q]⁻¹, so it passes through x's
// segment s = (u, w) exactly when p ≤ u and w ≤ q: when it is open at every cut within s. At a cut within s (u ≤ e < w) these are exactly
// the lenses at x open across it. ∎
//
// Proposition 1 is immediate from the construction (worldlines.hpp): the lenses of a pair are its consecutive meetings, and the moment is
// every pair's last.
//
// Morphisms. A partial map of atoms φ: A ⇀ B induces the homomorphism φ_*: ℤ₂^A → ℤ₂^B, S ↦ ⊕_{a ∈ S, φ(a) defined} {φ(a)}: the
// pushforward of chains mod 2, which forgets the atoms φ leaves undefined (a projection onto a sub-codebook) and identifies those it
// sends together, each pair cancelling. It is ℤ/2-linear, so it commutes with the boundary and with every cut: φ_*(∂S) = ∂(φ_*S), and the
// defects of the network of φ_*S are the images of those of S (Proposition 3). Labellings of one complex with their atom maps form a
// category; an injective φ is an isomorphism onto its image, a renaming of the code.
//
// Complexity: closure O(events + pairs); the boundary O(Σ_f |S_f| + E) by a difference along each worldline, not O(Σ_f |∂f|); a cut
// O(F + participants · log events), a node's defect by sorted merges.

#pragma once

#include <morphe/topology/worldlines.hpp>

#include <algorithm>
#include <cstddef>
#include <iterator>
#include <stdexcept>
#include <string>
#include <vector>

namespace morphe::topology {

// A subset of the atoms {0, …, N − 1}, in increasing order, with no repeats: an element of ℤ₂^N, and a character of it.
using Spin = std::vector<std::size_t>;

// The group law of ℤ₂^N: symmetric difference.
inline Spin spin_sum(const Spin& a, const Spin& b) {
  Spin out;
  out.reserve(a.size() + b.size());
  std::set_symmetric_difference(a.begin(), a.end(), b.begin(), b.end(), std::back_inserter(out));
  return out;
}

// Whether a spin is well formed over N atoms: increasing, below N.
inline bool is_spin(const Spin& s, std::size_t atoms) {
  for (std::size_t k = 0; k < s.size(); k++)
    if (s[k] >= atoms || (k > 0 && s[k] <= s[k - 1])) return false;
  return true;
}

// The value of a character at an element: χ_S(T) = (−1)^{|S ∩ T|}, as +1 or −1.
inline int character(const Spin& S, const Spin& T) {
  std::size_t common = 0;
  for (std::size_t i = 0, j = 0; i < S.size() && j < T.size();)
    if (S[i] < T[j]) i++;
    else if (T[j] < S[i]) j++;
    else common++, i++, j++;
  return common % 2 ? -1 : 1;
}

// The pushforward along a partial map of atoms: image[a] is a's image below `to`, or `to` itself where a is forgotten.
inline Spin pushforward(const Spin& s, const std::vector<std::size_t>& image, std::size_t to) {
  std::vector<std::size_t> hit;
  for (std::size_t a : s) {
    if (a >= image.size()) throw std::invalid_argument("morphe::topology spins: an atom the map does not cover");
    if (image[a] > to) throw std::invalid_argument("morphe::topology spins: an image beyond the atoms of the target");
    if (image[a] < to) hit.push_back(image[a]);
  }
  std::sort(hit.begin(), hit.end());
  Spin out;
  for (std::size_t i = 0; i < hit.size();) {  // each atom hit an odd number of times survives
    std::size_t j = i;
    while (j < hit.size() && hit[j] == hit[i]) j++;
    if ((j - i) % 2) out.push_back(hit[i]);
    i = j;
  }
  return out;
}

// The record closed at its moment: one event appended, at which every participant is present and every pair with a meeting meets.
inline Encounters closed(const Encounters& R) {
  Encounters out = R;
  const std::size_t moment = R.present.size();
  std::vector<std::size_t> all(R.participants);
  for (std::size_t x = 0; x < R.participants; x++) all[x] = x;
  out.present.push_back(std::move(all));
  for (auto& p : out.pairs)
    if (!p.meetings.empty()) p.meetings.push_back(moment);
  return out;
}

namespace detail_spins {
inline void require(bool ok, const std::string& what) {
  if (!ok) throw std::invalid_argument("morphe::topology spins: " + what);
}
inline void check_labels(const WorldlineComplex& W, const std::vector<Spin>& spins, std::size_t atoms) {
  require(spins.size() == W.lenses.size(), "a spin for every lens");
  for (const auto& s : spins) require(is_spin(s, atoms), "a spin is a set of atoms below their number, in increasing order");
}
// The place of an event on a participant's worldline (the worldline is increasing).
inline std::size_t place(const WorldlineComplex& W, std::size_t x, std::size_t event) {
  const auto& w = W.worldline[x];
  const auto it = std::lower_bound(w.begin(), w.end(), event);
  require(it != w.end() && *it == event, "an event not on the participant's worldline");
  return static_cast<std::size_t>(it - w.begin());
}
inline void xor_into(Spin& into, const Spin& s) { into = spin_sum(into, s); }
}  // namespace detail_spins

// The lens a meeting opens: the k-th meeting of a pair opens its k-th lens (Proposition 1). The last meeting of a pair opens none.
inline std::size_t opened(const WorldlineComplex& W, std::size_t pair, std::size_t k) {
  detail_spins::require(pair < W.lenses_of.size() && k < W.lenses_of[pair].size(), "a meeting that opens no lens (the pair's last, or none)");
  return W.lenses_of[pair][k];
}

// The jump at a pair's k-th meeting (0 < k): the spin of the lens it opens ⊕ the spin of the lens it closes, what the meeting changed.
inline Spin jump(const WorldlineComplex& W, const std::vector<Spin>& spins, std::size_t pair, std::size_t k) {
  detail_spins::require(k > 0, "the first meeting of a pair closes no lens");
  return spin_sum(spins.at(opened(W, pair, k)), spins.at(opened(W, pair, k - 1)));
}

// The boundary of a labelling: for each segment (W.segments), the ⊕ of the spins of the lenses whose word passes through it. Computed by
// a difference along each worldline: a lens from p to q adds its spin at x's place of p and removes it at x's place of q.
inline std::vector<Spin> boundary(const Encounters& R, const WorldlineComplex& W, const std::vector<Spin>& spins, std::size_t atoms) {
  detail_spins::check_labels(W, spins, atoms);
  std::vector<std::vector<Spin>> diff(R.participants);
  for (std::size_t x = 0; x < R.participants; x++) diff[x].assign(W.worldline[x].size() + 1, Spin{});
  for (std::size_t f = 0; f < W.lenses.size(); f++) {
    if (spins[f].empty()) continue;
    const auto& L = W.lenses[f];
    const auto& pr = R.pairs[L.pair];
    for (std::size_t x : {pr.a, pr.b}) {
      detail_spins::xor_into(diff[x][detail_spins::place(W, x, L.from)], spins[f]);
      detail_spins::xor_into(diff[x][detail_spins::place(W, x, L.to)], spins[f]);
    }
  }
  std::vector<Spin> out(W.segments.size());
  for (std::size_t x = 0; x < R.participants; x++) {
    Spin running;
    for (std::size_t i = 0; i < W.segments_of[x].size(); i++) {
      detail_spins::xor_into(running, diff[x][i]);
      out[W.segments_of[x][i]] = running;
    }
  }
  return out;
}

// Whether a labelling is a 2-cycle over ℤ₂^N: every segment's boundary empty.
inline bool is_cycle(const Encounters& R, const WorldlineComplex& W, const std::vector<Spin>& spins, std::size_t atoms) {
  for (const auto& b : boundary(R, W, spins, atoms))
    if (!b.empty()) return false;
  return true;
}

struct SpinNetwork {
  struct Node {
    std::size_t participant = 0, segment = 0;  // the participant, and its segment across the cut
    Spin defect;                               // the ⊕ of its links' spins
  };
  struct Link {
    std::size_t lens = 0, a = 0, b = 0;  // the lens open across the cut, and its pair's participants
    Spin spin;
  };
  std::size_t after = 0;  // the cut lies between this event and the next
  std::vector<Node> nodes;
  std::vector<Link> links;
  bool admissible() const {
    for (const auto& n : nodes)
      if (!n.defect.empty()) return false;
    return true;
  }
};

// The spin network just after event e: the participants alive across the cut (an event at or before e and one after it), the lenses
// open across it with their spins, and each node's defect.
inline SpinNetwork cut(const Encounters& R, const WorldlineComplex& W, const std::vector<Spin>& spins, std::size_t atoms, std::size_t after) {
  detail_spins::check_labels(W, spins, atoms);
  detail_spins::require(after + 1 < R.present.size(), "a cut lies between two events of the record");
  SpinNetwork N;
  N.after = after;
  std::vector<std::size_t> node_of(R.participants, static_cast<std::size_t>(-1));
  for (std::size_t x = 0; x < R.participants; x++) {
    const auto& w = W.worldline[x];
    const auto it = std::upper_bound(w.begin(), w.end(), after);  // the first event of x after the cut
    if (it == w.begin() || it == w.end()) continue;
    const std::size_t i = static_cast<std::size_t>(it - w.begin()) - 1;
    node_of[x] = N.nodes.size();
    N.nodes.push_back({x, W.segments_of[x][i], {}});
  }
  for (std::size_t f = 0; f < W.lenses.size(); f++) {
    const auto& L = W.lenses[f];
    if (!(L.from <= after && after < L.to)) continue;
    const auto& pr = R.pairs[L.pair];
    N.links.push_back({f, pr.a, pr.b, spins[f]});
    for (std::size_t x : {pr.a, pr.b}) detail_spins::xor_into(N.nodes[node_of[x]].defect, spins[f]);
  }
  return N;
}

}  // namespace morphe::topology
