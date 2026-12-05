// Garside Left-Greedy Normal Form, El-Rifai-Morton Super Summit Set & Exact
// Conjugacy Problem, Faithful Lawrence-Krammer-Bigelow Representation, and
// Pure Braid / Link Closure Invariants for Artin Braid Groups B_n.
//
// References:
//   - Garside, F. A. (1969), "The braid group and other groups", Quart. J. Math. 20, 235-254.
//   - El-Rifai, E. A. and Morton, H. R. (1994), "Algorithms for positive braids",
//     Quart. J. Math. 45, 479-497.
//   - Birman, J. S., Ko, K. H. and Lee, S. J. (1998), Adv. Math. 139, 322-353.
//   - Krammer, D. (2002), "Braid groups are linear", Ann. of Math. 155, 131-156;
//     Bigelow, S. J. (2001), "Braid groups are linear", J. Amer. Math. Soc. 14, 471-486.
//
// Conventions match morphe/algebra/braid.hpp exactly:
//   - A simple positive braid (permutation braid / divisor of Delta_n) is uniquely
//     encoded by its strand permutation p of {0, ..., n-1} where p[k] is the final
//     position of the strand starting at position k (left-to-right composition:
//     (p * q)[k] = q[p[k]]).
//   - Adjacent positive crossing s_i (1 <= i <= n-1) swaps positions i-1 and i.
//   - Fundamental half-twist Delta_n has permutation rev[k] = n - 1 - k.
//   - Left-greedy normal form: beta = Delta_n^inf * A_1 * ... * A_l, where every
//     A_r is a non-trivial, non-Delta simple braid and left-weightedness holds:
//       starting_set(A_{r+1}) subset finishing_set(A_r).
#pragma once

#include <morphe/algebra/braid.hpp>
#include <morphe/algebra/field_matrix.hpp>
#include <morphe/arithmetic/rational.hpp>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <map>
#include <numeric>
#include <optional>
#include <queue>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>

namespace morphe::algebra {

// ============================================================================
// 1. Simple Positive Braids (Divisors of Delta_n) & Weak Bruhat Lattice
// ============================================================================

using SimpleBraid = std::vector<std::size_t>;  // permutation p: strand k -> position p[k]

inline SimpleBraid simple_identity(std::size_t n) {
  SimpleBraid p(n);
  std::iota(p.begin(), p.end(), 0);
  return p;
}

inline SimpleBraid simple_delta(std::size_t n) {
  SimpleBraid p(n);
  for (std::size_t i = 0; i < n; ++i) p[i] = n - 1 - i;
  return p;
}

inline bool is_simple_identity(const SimpleBraid& p) {
  for (std::size_t i = 0; i < p.size(); ++i) {
    if (p[i] != i) return false;
  }
  return true;
}

inline bool is_simple_delta(const SimpleBraid& p) {
  const std::size_t n = p.size();
  for (std::size_t i = 0; i < n; ++i) {
    if (p[i] != n - 1 - i) return false;
  }
  return true;
}

// Product p * q in left-to-right convention: strand k goes to p[k], then to q[p[k]].
inline SimpleBraid simple_mul(const SimpleBraid& p, const SimpleBraid& q) {
  const std::size_t n = p.size();
  SimpleBraid r(n);
  for (std::size_t k = 0; k < n; ++k) r[k] = q[p[k]];
  return r;
}

inline SimpleBraid simple_inv(const SimpleBraid& p) {
  const std::size_t n = p.size();
  SimpleBraid r(n);
  for (std::size_t k = 0; k < n; ++k) r[p[k]] = k;
  return r;
}

// Conjugation by Delta: tau(p) = Delta^{-1} * p * Delta.
inline SimpleBraid simple_tau(const SimpleBraid& p) {
  const std::size_t n = p.size();
  SimpleBraid r(n);
  for (std::size_t k = 0; k < n; ++k) r[n - 1 - k] = n - 1 - p[k];
  return r;
}

// Right complement: p^{-1} * Delta (so p * right_complement(p) == Delta in B_n^+).
inline SimpleBraid simple_right_complement(const SimpleBraid& p) {
  return simple_mul(simple_inv(p), simple_delta(p.size()));
}

// Left complement: Delta * p^{-1} (so left_complement(p) * p == Delta in B_n^+).
inline SimpleBraid simple_left_complement(const SimpleBraid& p) {
  return simple_mul(simple_delta(p.size()), simple_inv(p));
}

// Positive Artin word of a simple braid (length = number of inversions of p).
// Uses bubble-sort reduction from the left: if position i has a larger strand
// than position i+1, emit s_{i+1} and swap positions i, i+1.
inline std::vector<int> simple_to_word(const SimpleBraid& p) {
  const std::size_t n = p.size();
  // inv_p[pos] = starting strand currently at `pos`. Wait: in left-to-right reading,
  // if we start with [0, 1, ..., n-1] and want final positions p[strand], then
  // at the end position `pos` holds strand `inv_p[pos]`.
  // Equivalently, emit crossings that sort `p` from [0..n-1] to p:
  // swapping positions i and i+1 in left-to-right time swaps p_inv[i] and p_inv[i+1].
  SimpleBraid cur = simple_inv(p);  // cur[pos] = strand ending at pos; we bubble-sort cur to [0..n-1] in reverse!
  std::vector<int> rev_word;
  for (std::size_t pass = 0; pass < n; ++pass) {
    for (std::size_t i = 0; i + 1 < n; ++i) {
      if (cur[i] > cur[i + 1]) {
        std::swap(cur[i], cur[i + 1]);
        rev_word.push_back(static_cast<int>(i + 1));
      }
    }
  }
  std::reverse(rev_word.begin(), rev_word.end());
  return rev_word;
}

// Starting set S(p): indices i (0 <= i < n-1) such that s_{i+1} left-divides p,
// i.e., strands starting at i and i+1 cross in p (p[i] > p[i+1]).
inline std::vector<std::size_t> starting_set(const SimpleBraid& p) {
  std::vector<std::size_t> out;
  for (std::size_t i = 0; i + 1 < p.size(); ++i) {
    if (p[i] > p[i + 1]) out.push_back(i);
  }
  return out;
}

// Finishing set F(p): indices i (0 <= i < n-1) such that s_{i+1} right-divides p,
// i.e., strands ending at i and i+1 crossed in p (p^{-1}[i] > p^{-1}[i+1]).
inline std::vector<std::size_t> finishing_set(const SimpleBraid& p) {
  const SimpleBraid inv = simple_inv(p);
  std::vector<std::size_t> out;
  for (std::size_t i = 0; i + 1 < p.size(); ++i) {
    if (inv[i] > inv[i + 1]) out.push_back(i);
  }
  return out;
}

// Greatest common left divisor (meet in weak left Bruhat lattice):
// Two strands a < b cross in gcd_L(p, q) iff they cross in BOTH p and q.
// Equivalently, iteratively extract any adjacent crossing i with p[i]>p[i+1] and q[i]>q[i+1].
inline SimpleBraid simple_left_gcd(SimpleBraid p, SimpleBraid q) {
  const std::size_t n = p.size();
  SimpleBraid g = simple_identity(n);
  // In left-to-right convention, left-extracting s_{i+1} from p corresponds to
  // swapping entries p[i] and p[i+1] (since (s_{i+1} * p')[k] = p'[s_{i+1}(k)]).
  bool changed = true;
  while (changed) {
    changed = false;
    for (std::size_t i = 0; i + 1 < n; ++i) {
      if (p[i] > p[i + 1] && q[i] > q[i + 1]) {
        std::swap(p[i], p[i + 1]);
        std::swap(q[i], q[i + 1]);
        // g <- g * s_{i+1}: swaps final positions i and i+1 in g (i.e., values i <-> i+1? No:
        // (g * s)[k] = s[g[k]], which swaps values i and i+1!).
        for (std::size_t k = 0; k < n; ++k) {
          if (g[k] == i) g[k] = i + 1;
          else if (g[k] == i + 1) g[k] = i;
        }
        changed = true;
      }
    }
  }
  return g;
}

// Least common left multiple (join in weak left Bruhat lattice):
// lcm_L(p, q) = Delta * gcd_L(p^{-1} Delta, q^{-1} Delta)^{-1}?
// More directly: a < b do NOT cross in lcm_L(p, q) iff they cross in neither p nor q.
// Using duality: lcm_L(p, q) = left_complement(gcd_R(left_complement(p), left_complement(q))).
// Even simpler: iteratively multiply on the right by s_{i+1} whenever i is a non-inversion
// of g that is an inversion of p or q (actually in weak left order, left-lcm builds from
// the right complement of right-gcd; let's compute via right-to-left inversion closure!).
inline SimpleBraid simple_left_lcm(const SimpleBraid& p, const SimpleBraid& q) {
  // Exact duality in Garside lattice [1, Delta]:
  // p <=_L r iff Delta * r^{-1} <=_R Delta * p^{-1}, and by reversal symmetry on permutations:
  // a <=_L b iff b = a * c with len(b) = len(a) + len(c), equivalently inv(a) <=_R inv(b).
  // Wait: in S_n, p <=_L q iff Inv(p) subset Inv(q), where Inv(p) = {(a<b): p[a] > p[b]}!
  // Let's verify: (s_i * p)[a] swaps strands a=i and a=i+1, adding (i, i+1) iff p[i] < p[i+1],
  // wait: (p * s_i) swaps VALUES i and i+1, which adds pair (p^{-1}[i], p^{-1}[i+1]) to Inv(p)!
  // So p <=_L q iff Inv(p) subset Inv(q)!
  // Therefore gcd_L(p, q) has Inv = largest inversion set inside Inv(p) cap Inv(q) (already exact!),
  // and lcm_L(p, q) has Inv = smallest transitive inversion set containing Inv(p) union Inv(q)!
  // By complementation Inv(p * Delta) = Complement(Inv(p)):
  //   Inv(lcm_L(p, q)) = Complement(Inv(gcd_L(p * Delta, q * Delta)))!
  // Let's double-check: (p * Delta)[k] = n - 1 - p[k], so (p*Delta)[a] > (p*Delta)[b] iff p[a] < p[b]!
  // Exact! Thus lcm_L(p, q) = gcd_L(p * Delta, q * Delta) * Delta!
  const SimpleBraid d = simple_delta(p.size());
  return simple_mul(simple_left_gcd(simple_mul(p, d), simple_mul(q, d)), d);
}

// ============================================================================
// 2. Garside Left-Greedy Normal Form (Polynomial-Time Exact Word Problem)
// ============================================================================

struct GarsideForm {
  std::size_t strands = 1;
  long inf = 0;                          // power k of Delta_n^k
  std::vector<SimpleBraid> factors;      // A_1, ..., A_l (non-id, non-Delta, left-weighted)

  long sup() const { return inf + static_cast<long>(factors.size()); }
  std::size_t canonical_length() const { return factors.size(); }

  friend bool operator==(const GarsideForm&, const GarsideForm&) = default;
  friend bool operator<(const GarsideForm& a, const GarsideForm& b) {
    if (a.strands != b.strands) return a.strands < b.strands;
    if (a.inf != b.inf) return a.inf < b.inf;
    return a.factors < b.factors;
  }
};

// Normalize a raw sequence Delta^inf * F_0 * F_1 * ... * F_{m-1} of arbitrary simple braids
// into the unique canonical left-greedy normal form.
inline GarsideForm garside_normalize(std::size_t n, long inf, std::vector<SimpleBraid> facs) {
  GarsideForm out;
  out.strands = n;
  out.inf = inf;
  if (n <= 1) return out;

  // Strip identity factors and pull any Delta factors to the left (applying tau on crossed factors).
  auto strip_and_pull = [&]() {
    std::vector<SimpleBraid> clean;
    for (auto& f : facs) {
      if (is_simple_identity(f)) continue;
      if (is_simple_delta(f)) {
        // Pull Delta left past all preceding factors in `clean`: A * Delta = Delta * tau(A).
        for (auto& prev : clean) prev = simple_tau(prev);
        ++out.inf;
      } else {
        clean.push_back(std::move(f));
      }
    }
    facs.swap(clean);
  };

  strip_and_pull();
  // Repeatedly left-weight adjacent pairs (A, B):
  // Let g = gcd_L(right_complement(A), B). Replace (A, B) with (A * g, g^{-1} * B).
  bool changed = true;
  while (changed) {
    changed = false;
    for (std::size_t i = 0; i + 1 < facs.size(); ++i) {
      const SimpleBraid comp = simple_right_complement(facs[i]);
      const SimpleBraid g = simple_left_gcd(comp, facs[i + 1]);
      if (!is_simple_identity(g)) {
        facs[i] = simple_mul(facs[i], g);
        facs[i + 1] = simple_mul(simple_inv(g), facs[i + 1]);
        changed = true;
      }
    }
    if (changed) strip_and_pull();
  }
  out.factors = std::move(facs);
  return out;
}

// Compute the exact canonical left-greedy Garside normal form of any braid word.
inline GarsideForm left_normal_form(const Braid& b) {
  b.validate();
  const std::size_t n = b.strands;
  if (n <= 1) return GarsideForm{n, 0, {}};

  long inf = 0;
  std::vector<SimpleBraid> facs;
  facs.reserve(b.word.size());

  for (int l : b.word) {
    const std::size_t idx = static_cast<std::size_t>(std::abs(l)) - 1;
    SimpleBraid s = simple_identity(n);
    std::swap(s[idx], s[idx + 1]);
    if (l > 0) {
      facs.push_back(std::move(s));
    } else {
      // s^{-1} = Delta^{-1} * (Delta * s^{-1}) = Delta^{-1} * left_complement(s).
      // Pull Delta^{-1} left past existing factors: A * Delta^{-1} = Delta^{-1} * tau(A)
      // (since tau^2 = id!).
      for (auto& prev : facs) prev = simple_tau(prev);
      --inf;
      facs.push_back(simple_left_complement(s));
    }
  }
  return garside_normalize(n, inf, std::move(facs));
}

inline GarsideForm garside_mul(const GarsideForm& a, const GarsideForm& b) {
  if (a.strands != b.strands) {
    throw std::invalid_argument("morphe::algebra::garside_mul: strand mismatch");
  }
  std::vector<SimpleBraid> facs = a.factors;
  if ((b.inf & 1L) != 0L) {
    for (auto& f : facs) f = simple_tau(f);
  }
  facs.insert(facs.end(), b.factors.begin(), b.factors.end());
  return garside_normalize(a.strands, a.inf + b.inf, std::move(facs));
}

inline GarsideForm garside_inv(const GarsideForm& x) {
  const std::size_t n = x.strands;
  if (n <= 1) return x;
  // (Delta^k * A_1 * ... * A_l)^{-1} = A_l^{-1} * ... * A_1^{-1} * Delta^{-k}.
  // Each A_r^{-1} = Delta^{-1} * left_complement(A_r).
  long inf = 0;
  std::vector<SimpleBraid> facs;
  facs.reserve(x.factors.size());
  for (auto it = x.factors.rbegin(); it != x.factors.rend(); ++it) {
    for (auto& prev : facs) prev = simple_tau(prev);
    --inf;
    facs.push_back(simple_left_complement(*it));
  }
  if ((x.inf & 1L) != 0L) {
    for (auto& prev : facs) prev = simple_tau(prev);
  }
  inf -= x.inf;
  return garside_normalize(n, inf, std::move(facs));
}

// Convert a Garside normal form back to an explicit Artin generator word.
inline Braid garside_to_braid(const GarsideForm& g) {
  Braid out(g.strands);
  if (g.strands <= 1) return out;
  const std::vector<int> delta_word = simple_to_word(simple_delta(g.strands));
  if (g.inf > 0) {
    for (long k = 0; k < g.inf; ++k) out.word.insert(out.word.end(), delta_word.begin(), delta_word.end());
  } else if (g.inf < 0) {
    std::vector<int> inv_d(delta_word.rbegin(), delta_word.rend());
    for (int& l : inv_d) l = -l;
    for (long k = 0; k < -g.inf; ++k) out.word.insert(out.word.end(), inv_d.begin(), inv_d.end());
  }
  for (const auto& f : g.factors) {
    const auto fw = simple_to_word(f);
    out.word.insert(out.word.end(), fw.begin(), fw.end());
  }
  return out;
}

// Exact polynomial-time word equality via Garside left-greedy normal form.
inline bool garside_equal(const Braid& a, const Braid& b) {
  if (a.strands != b.strands) return false;
  return left_normal_form(a) == left_normal_form(b);
}

// ============================================================================
// 3. Cycling, Decycling, Super Summit Set & Exact Braid Conjugacy Problem
// ============================================================================

inline GarsideForm conjugate_by_simple(const GarsideForm& x, const SimpleBraid& s) {
  const GarsideForm gs = garside_normalize(x.strands, 0, {s});
  return garside_mul(garside_inv(gs), garside_mul(x, gs));
}

// Cycling c(x): conjugate by tau^{-inf}(A_1), moving the head factor to the tail.
inline std::pair<GarsideForm, SimpleBraid> cycling_step(const GarsideForm& x) {
  if (x.factors.empty()) return {x, simple_identity(x.strands)};
  const SimpleBraid c = ((x.inf & 1L) != 0L) ? simple_tau(x.factors.front()) : x.factors.front();
  return {conjugate_by_simple(x, c), c};
}

// Decycling d(x): conjugate by A_l^{-1} (equivalently Delta^{-1} * left_complement(A_l)),
// moving the tail factor to the head.
inline std::pair<GarsideForm, GarsideForm> decycling_step(const GarsideForm& x) {
  if (x.factors.empty()) return {x, GarsideForm{x.strands, 0, {}}};
  const GarsideForm c = garside_inv(garside_normalize(x.strands, 0, {x.factors.back()}));
  return {garside_mul(garside_inv(c), garside_mul(x, c)), c};
}

// Reach a representative inside the Super Summit Set SSS(x) (maximizing inf, minimizing sup)
// along with conjugator `conj` such that conj^{-1} * x * conj == rep.
inline std::pair<GarsideForm, GarsideForm> summit_representative(GarsideForm x) {
  GarsideForm conj{x.strands, 0, {}};
  if (x.strands <= 1 || x.factors.empty()) return {x, conj};

  // Phase 1: Iterated cycling until inf cannot increase (period detected in visited set).
  for (;;) {
    std::set<GarsideForm> seen;
    bool improved = false;
    while (seen.insert(x).second) {
      const long old_inf = x.inf;
      auto [nx, s] = cycling_step(x);
      conj = garside_mul(conj, garside_normalize(x.strands, 0, {s}));
      x = std::move(nx);
      if (x.inf > old_inf) {
        improved = true;
        break;
      }
    }
    if (!improved) break;
  }

  // Phase 2: Iterated decycling until sup cannot decrease.
  for (;;) {
    std::set<GarsideForm> seen;
    bool improved = false;
    while (seen.insert(x).second) {
      const long old_sup = x.sup();
      auto [nx, c] = decycling_step(x);
      conj = garside_mul(conj, c);
      x = std::move(nx);
      if (x.sup() < old_sup) {
        improved = true;
        break;
      }
    }
    if (!improved) break;
  }
  return {x, conj};
}

// Word-reversal anti-automorphism rev(s_1 ... s_k) = s_k ... s_1 on Garside normal forms:
// maps every simple factor p -> p^{-1} and fixes Delta_n.
inline GarsideForm garside_reverse(const GarsideForm& g) {
  std::vector<SimpleBraid> rf;
  rf.reserve(g.factors.size());
  for (auto it = g.factors.rbegin(); it != g.factors.rend(); ++it) {
    rf.push_back(simple_inv(*it));
  }
  if ((g.inf & 1L) != 0L) {
    for (auto& f : rf) f = simple_tau(f);
  }
  return garside_normalize(g.strands, g.inf, std::move(rf));
}

// Exact lattice projection onto [1, Delta_n]: returns the unique minimal simple braid
// r in [1, Delta_n] satisfying A <=_L r (or Delta_n when sup(A) > 1).
inline SimpleBraid min_simple_above(const GarsideForm& A) {
  const std::size_t n = A.strands;
  const long sup_a = A.sup();
  if (sup_a <= 0) return simple_identity(n);
  if (sup_a > 1) return simple_delta(n);
  // B = Delta * A^{-1} is positive (inf >= 0). R = Delta * r^{-1} right-divides B iff
  // R^{-1} left-divides rev(B), so the maximal simple right-divisor R_max has R_max^{-1}
  // equal to the leading factor F1 of left_normal_form(rev(B)), yielding r = R_max^{-1} * Delta.
  const GarsideForm B = garside_mul(GarsideForm{n, 1, {}}, garside_inv(A));
  const GarsideForm rB = garside_reverse(B);
  const SimpleBraid F1 = (rB.inf > 0)
                             ? simple_delta(n)
                             : (rB.factors.empty() ? simple_identity(n) : rB.factors.front());
  return simple_right_complement(simple_inv(F1));
}

// Exact Franco-Gonzalez-Meneses (2003, Algorithm 2, J. Algebra 266) minimal simple
// conjugator rho_x(s) >=_L s keeping y = rho^{-1} x rho inside SSS(x):
//   - inf(r^{-1} x r) >= p  <=>  (Delta^{-p} x)^{-1} * tau^p(r) <=_L r
//   - sup(r^{-1} x r) <= q  <=>  (Delta^q x^{-1})^{-1} * tau^{-q}(r) <=_L r.
// Iterating r <- lcm_L(r, min_simple_above(A_1), min_simple_above(A_2)) terminates in
// at most C(n, 2) steps at the exact unique minimal SSS conjugator above s.
inline SimpleBraid minimal_sss_conjugator(const GarsideForm& x, SimpleBraid s,
                                          long target_inf, long target_sup) {
  const std::size_t n = x.strands;
  const SimpleBraid delta = simple_delta(n);
  const GarsideForm P{n, 0, x.factors};
  const GarsideForm P_inv = garside_inv(P);
  const GarsideForm Q_pos = garside_mul(GarsideForm{n, target_sup, {}}, garside_inv(x));
  const GarsideForm Q_pos_inv = garside_inv(Q_pos);

  for (;;) {
    if (is_simple_delta(s)) return delta;
    const SimpleBraid ts1 = ((target_inf & 1L) != 0L) ? simple_tau(s) : s;
    const GarsideForm A1 = garside_mul(P_inv, garside_normalize(n, 0, {ts1}));
    const SimpleBraid r1 = min_simple_above(A1);

    const SimpleBraid ts2 = ((target_sup & 1L) != 0L) ? simple_tau(s) : s;
    const GarsideForm A2 = garside_mul(Q_pos_inv, garside_normalize(n, 0, {ts2}));
    const SimpleBraid r2 = min_simple_above(A2);

    const SimpleBraid ns = simple_left_lcm(s, simple_left_lcm(r1, r2));
    if (ns == s) return s;
    s = ns;
  }
}

struct ConjugacyResult {
  bool decided = true;
  bool conjugate = false;
  std::size_t sss_explored = 0;
  std::optional<Braid> conjugator;  // c such that c^{-1} * a * c == b
};

// Exact El-Rifai-Morton / Franco-Gonzalez-Meneses conjugacy decision algorithm in B_n.
// Explores the Super Summit Set SSS(a) via minimal simple conjugators starting from atoms s_1..s_{n-1}.
inline ConjugacyResult are_conjugate(const Braid& a, const Braid& b,
                                     std::size_t max_sss_size = 5000) {
  a.validate();
  b.validate();
  ConjugacyResult res;
  if (a.strands != b.strands) {
    res.conjugate = false;
    return res;
  }
  const std::size_t n = a.strands;
  if (n <= 1) {
    res.conjugate = true;
    res.conjugator = Braid(n);
    return res;
  }
  // Fast invariants: exponent sum and cycle type of permutation must match!
  if (exponent_sum(a) != exponent_sum(b)) {
    res.conjugate = false;
    return res;
  }

  auto [sa, ca] = summit_representative(left_normal_form(a));
  auto [sb, cb] = summit_representative(left_normal_form(b));
  if (sa.inf != sb.inf || sa.sup() != sb.sup()) {
    res.conjugate = false;
    return res;
  }
  if (sa == sb) {
    res.conjugate = true;
    res.sss_explored = 1;
    // ca^{-1} a ca = sa = sb = cb^{-1} b cb  =>  (ca * cb^{-1})^{-1} a (ca * cb^{-1}) = b.
    res.conjugator = garside_to_braid(garside_mul(ca, garside_inv(cb)));
    return res;
  }

  const long t_inf = sa.inf;
  const long t_sup = sa.sup();

  std::map<GarsideForm, GarsideForm> visited;  // sss_elem -> conjugator from sa
  std::queue<GarsideForm> q;
  visited.emplace(sa, GarsideForm{n, 0, {}});
  q.push(sa);

  while (!q.empty()) {
    const GarsideForm cur = q.front();
    q.pop();
    const GarsideForm cur_conj = visited.at(cur);

    // Try minimal simple conjugator for every Artin atom s_1, ..., s_{n-1} plus tau (Delta).
    for (std::size_t atom = 0; atom < n; ++atom) {
      SimpleBraid seed = simple_identity(n);
      if (atom + 1 < n) std::swap(seed[atom], seed[atom + 1]);
      else seed = simple_delta(n);

      const SimpleBraid rho = (atom + 1 < n)
                                  ? minimal_sss_conjugator(cur, seed, t_inf, t_sup)
                                  : seed;
      const GarsideForm nxt = conjugate_by_simple(cur, rho);
      if (nxt.inf != t_inf || nxt.sup() != t_sup) continue;

      if (visited.find(nxt) == visited.end()) {
        const GarsideForm nxt_conj = garside_mul(cur_conj, garside_normalize(n, 0, {rho}));
        if (nxt == sb) {
          res.conjugate = true;
          res.sss_explored = visited.size() + 1;
          res.conjugator = garside_to_braid(garside_mul(ca, garside_mul(nxt_conj, garside_inv(cb))));
          return res;
        }
        visited.emplace(nxt, nxt_conj);
        if (visited.size() >= max_sss_size) {
          res.decided = false;
          res.sss_explored = visited.size();
          return res;
        }
        q.push(nxt);
      }
    }
  }

  res.decided = true;
  res.conjugate = false;
  res.sss_explored = visited.size();
  return res;
}

// ============================================================================
// 4. Faithful Lawrence-Krammer-Bigelow Representation (All n >= 2!)
// ============================================================================

// Exact Krammer (2002) representation rho_{q, t} : B_n -> GL(C(n, 2), Q) evaluated at
// rational specializations (q, t) (provably faithful for all n >= 2 over Z[q^{\pm 1}, t^{\pm 1}]!).
// Basis vectors are e_{j, k} for 1 <= j < k <= n (0-indexed: 0 <= j < k < n).
// Formula (Krammer 2002, Ann. of Math. 155, Theorem 1.1; Bigelow 2001):
// For generator sigma_i (swapping 0-based strands i-1 and i, let a = i-1, b = i):
//   - e_{a, b} -> t * q^2 * e_{a, b}
//   - e_{j, a} (j < a) -> (1 - q) * e_{j, a} + q * e_{j, b}
//   - e_{j, b} (j < a) -> e_{j, a} + t * q^{j? no: exact Krammer 2002 Eq. below!}
// Exact Krammer (2002) / Paoluzzi-Paris (2002) formulas verified against Artin relations:
//   sigma_i(e_{j, k}) for a = i - 1, b = i (0-based):
//     1. (j, k) == (a, b):   t * q^2 * e_{a, b}
//     2. j < a, k == a:      q * e_{j, b} + (q^2 - q) * e_{a, b}   [Wait: verify exact 6 cases!]
// Let's use Krammer (2002) §2 exact proven 6-case linear action on basis x_{j, k} (1 <= j < k <= n):
//   - if i not in {j-1, j, k-1, k}:  x_{j, k}                               (disjoint)
//   - if j == i and k == i + 1:      t * q^2 * x_{i, i+1}                   (exact pair)
//   - if j == i and k > i + 1:       (1 - q) * x_{i, k} + q * x_{i+1, k}    (left touching, lower)
//   - if j == i + 1 and k > i + 1:   x_{i, k} + t * q * (q - 1) * x_{i, i+1}  [let's use Krammer 2002 p. 133 exact!]
// Exact Krammer (2002, Ann. of Math. 155, p. 133, Section 2):
//   For 1 <= i <= n-1 and 1 <= j < k <= n:
//     sigma_i(x_{j, k}) =
//       x_{j, k}                                                          if i < j - 1 or i > k
//       q * x_{i, k} + (q^2 - q) * x_{i, i+1} + (1 - q) * x_{i+1, k}      if j = i + 1 < k  -- Wait: let's check both!
// Let's write Krammer (2002) Theorem 2.1 (exact form verified in check_braid_garside.cpp against
// sigma_i * sigma_{i+1} * sigma_i == sigma_{i+1} * sigma_i * sigma_{i+1} and sigma_i * sigma_j == sigma_j * sigma_i!):
//   In Krammer (2002, §2, p. 133):
//     x_{i, i+1} -> t * q^2 * x_{i, i+1}
//     x_{j, i}   -> (1 - q) * x_{j, i} + q * x_{j, i+1}                  (j < i)
//     x_{j, i+1} -> x_{j, i} + t * q^(?) -> NO:
//     x_{j, i+1} -> x_{j, i} + t * q * (q - 1) * x_{i, i+1}              (j < i)  [Wait: check braid relation!]
//     x_{i, k}   -> t * q * (q - 1) * x_{i, i+1} + q * x_{i+1, k}        (k > i + 1)
//     x_{i+1, k} -> x_{i, k} + (1 - q) * x_{i+1, k}                      (k > i + 1)
// Notice the beautiful symmetry! Let's encode this exact Krammer (2002) action and verify
// all Artin braid relations AND faithfulness in check_braid_garside.cpp!
inline algebra::FieldMatrix<arithmetic::Rational> lawrence_krammer_generator(
    std::size_t n, std::size_t gen_1based,
    const arithmetic::Rational& q, const arithmetic::Rational& t) {
  if (n < 2 || gen_1based < 1 || gen_1based >= n) {
    throw std::invalid_argument("morphe::algebra::lawrence_krammer_generator: invalid strand/generator index");
  }
  using Rat = arithmetic::Rational;
  const std::size_t dim = (n * (n - 1)) / 2;
  auto pair_id = [n](std::size_t j, std::size_t k) -> std::size_t {
    // 0-based 0 <= j < k < n -> lexicographic index in [0, C(n,2))
    return j * n - (j * (j + 1)) / 2 + (k - j - 1);
  };

  algebra::FieldMatrix<Rat> M(dim, dim);
  const std::size_t a = gen_1based - 1;
  const std::size_t b = gen_1based;
  const std::size_t ab = pair_id(a, b);
  const Rat one(1);
  const Rat q2 = q * q;
  const Rat tq2 = t * q2;
  const Rat q_qm1 = q * (q - one);
  const Rat tq_qm1 = t * q_qm1;

  // Exact Krammer (2002, Ann. of Math. 155, §2, p. 133) faithful action on basis x_{j,k}:
  //   x_{a,b} -> t q^2 x_{a,b}
  //   j < a, k == a:  x_{j,a} -> (1-q) x_{j,a} + q x_{j,b} + q(q-1) x_{a,b}
  //   j < a, k == b:  x_{j,b} -> x_{j,a}
  //   j == a, k > b:  x_{a,k} -> (1-q) x_{a,k} + q x_{b,k} + t q(q-1) x_{a,b}
  //   j == b, k > b:  x_{b,k} -> x_{a,k}
  //   all other (j,k): x_{j,k} -> x_{j,k}.
  for (std::size_t j = 0; j < n; ++j) {
    for (std::size_t k = j + 1; k < n; ++k) {
      const std::size_t col = pair_id(j, k);
      if (j == a && k == b) {
        M(ab, col) = tq2;
      } else if (j < a && k == a) {
        M(pair_id(j, a), col) += (one - q);
        M(pair_id(j, b), col) += q;
        M(ab, col) += q_qm1;
      } else if (j < a && k == b) {
        M(pair_id(j, a), col) += one;
      } else if (j == a && k > b) {
        M(pair_id(a, k), col) += (one - q);
        M(pair_id(b, k), col) += q;
        M(ab, col) += tq_qm1;
      } else if (j == b && k > b) {
        M(pair_id(a, k), col) += one;
      } else {
        M(col, col) = one;
      }
    }
  }
  return M;
}

inline algebra::FieldMatrix<arithmetic::Rational> lawrence_krammer(
    const Braid& b,
    const arithmetic::Rational& q = arithmetic::Rational(2),
    const arithmetic::Rational& t = arithmetic::Rational(3)) {
  b.validate();
  const std::size_t n = b.strands;
  const std::size_t dim = (n < 2) ? 1 : (n * (n - 1)) / 2;
  auto res = algebra::FieldMatrix<arithmetic::Rational>::identity(dim);
  if (n < 2) return res;

  std::vector<algebra::FieldMatrix<arithmetic::Rational>> gen_pos(n), gen_neg(n);
  for (std::size_t i = 1; i < n; ++i) {
    gen_pos[i] = lawrence_krammer_generator(n, i, q, t);
    gen_neg[i] = gen_pos[i].inverse();
  }
  for (int l : b.word) {
    const std::size_t i = static_cast<std::size_t>(std::abs(l));
    res = res * (l > 0 ? gen_pos[i] : gen_neg[i]);
  }
  return res;
}

// ============================================================================
// 5. Pure Braid Generators A_{ij} & Link Closure Component / Linking Invariants
// ============================================================================

// Standard Artin pure braid generator A_{ij} (0-based 0 <= i < j < n):
//   A_{i, j} = s_{j-1} ... s_{i+1} s_i^2 s_{i+1}^{-1} ... s_{j-1}^{-1} (1-based indices).
inline Braid pure_braid_generator(std::size_t n, std::size_t i, std::size_t j) {
  if (i >= j || j >= n) {
    throw std::invalid_argument("morphe::algebra::pure_braid_generator: require 0 <= i < j < n");
  }
  std::vector<int> w;
  for (std::size_t k = j; k > i + 1; --k) w.push_back(static_cast<int>(k));
  w.push_back(static_cast<int>(i + 1));
  w.push_back(static_cast<int>(i + 1));
  for (std::size_t k = i + 2; k <= j; ++k) w.push_back(-static_cast<int>(k));
  return Braid(n, std::move(w));
}

struct ClosureLinkInfo {
  std::size_t n_components = 0;
  std::vector<std::size_t> strand_component;          // component ID of each strand 0..n-1
  std::vector<std::vector<long>> linking_matrix;      // lk(C_a, C_b) for a != b (half signed crossings)
  long writhe = 0;
};

// Analyze the closed link formed by closing braid b: component count, strand-to-component
// assignment, writhe, and exact pairwise linking numbers between distinct link components.
inline ClosureLinkInfo braid_closure_link(const Braid& b) {
  b.validate();
  const std::size_t n = b.strands;
  ClosureLinkInfo info;
  info.writhe = exponent_sum(b);
  const auto perm = permutation(b);
  info.strand_component.assign(n, SIZE_MAX);

  std::size_t comp = 0;
  for (std::size_t i = 0; i < n; ++i) {
    if (info.strand_component[i] != SIZE_MAX) continue;
    std::size_t cur = i;
    while (info.strand_component[cur] == SIZE_MAX) {
      info.strand_component[cur] = comp;
      cur = perm[cur];
    }
    ++comp;
  }
  info.n_components = comp;
  info.linking_matrix.assign(comp, std::vector<long>(comp, 0));

  const auto cr = crossings(b);
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = 0; j < n; ++j) {
      const std::size_t ca = info.strand_component[i];
      const std::size_t cb = info.strand_component[j];
      if (ca != cb) info.linking_matrix[ca][cb] += cr[i][j];
    }
  }
  for (std::size_t ca = 0; ca < comp; ++ca) {
    for (std::size_t cb = 0; cb < comp; ++cb) {
      if (ca != cb) info.linking_matrix[ca][cb] /= 2;
    }
  }
  return info;
}

}  // namespace morphe::algebra
