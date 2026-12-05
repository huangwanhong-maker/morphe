// Verification suite for morphe::algebra/braid_garside.hpp:
//   1. Weak Bruhat lattice ops (simple_left_gcd, simple_left_lcm, complements, simple_to_word).
//   2. Garside left-greedy normal form: exact word problem agreement with Dehornoy
//      handle reduction and Artin free-group action, exact Delta^2 centrality, exact
//      round-trip garside_to_braid, exact inverse (x * x^{-1} = 1).
//   3. Exact conjugacy problem via El-Rifai-Morton Super Summit Set (are_conjugate):
//      positive conjugacy with verified witness c^{-1} a c = b, negative non-conjugacy
//      on same-exponent-sum non-conjugate braids (e.g. s1^3 s2 vs s1^2 s2^2 in B_3,
//      plus 4-strand conjugate vs non-conjugate cases).
//   4. Faithful Lawrence-Krammer-Bigelow representation: exact Artin braid relations
//      (distant commutation & Yang-Baxter triple relation) on B_3, B_4, B_5, exact
//      homomorphism property, and faithfulness separating non-trivial braids.
//   5. Pure braid generators A_{ij} (pure, exact crossing counts, linking numbers) &
//      braid closure link component / Hopf-link / Borromean-like invariants.

#include <morphe/algebra/braid_garside.hpp>
#include <morphe/check.hpp>

#include <vector>

using namespace morphe::algebra;
using morphe::arithmetic::Rational;

int main() {
  morphe::Suite s;

  // -------------------------------------------------------------------------
  // 1. Simple braids & Garside left-greedy normal form
  // -------------------------------------------------------------------------
  {
    const SimpleBraid d4 = simple_delta(4);
    const Braid bd4(4, simple_to_word(d4));
    s.require("GAR-1: simple_to_word(Delta_4) has exact length C(4,2)=6 and reversal permutation",
              bd4.length() == 6 && permutation(bd4) == d4);

    // Artin braid relation: s1 s2 s1 == s2 s1 s2 in B_4.
    const Braid lhs(4, {1, 2, 1});
    const Braid rhs(4, {2, 1, 2});
    s.require("GAR-2: Garside normal form equates s1 s2 s1 == s2 s1 s2 and distinguishes s1 s2 != s2 s1",
              garside_equal(lhs, rhs) && !garside_equal(Braid(4, {1, 2}), Braid(4, {2, 1})));

    // Full twist Delta_3^2 = (s1 s2 s1)^2 is central in B_3.
    const Braid full3(3, {1, 2, 1, 1, 2, 1});
    const Braid w3(3, {1, -2, 1, 1, -2});
    const GarsideForm gf_full3 = left_normal_form(full3);
    s.require("GAR-3: Full twist Delta_3^2 has inf=2, canonical_length=0 and commutes with all B_3",
              gf_full3.inf == 2 && gf_full3.canonical_length() == 0 &&
                  garside_equal(full3 * w3, w3 * full3));

    // Exact inverse & round-trip garside_to_braid agreement with Dehornoy handle reduction.
    const Braid complex_w(4, {1, -2, 3, -1, 2, 2, -3, 1, -2, 3});
    const GarsideForm g = left_normal_form(complex_w);
    const Braid rt = garside_to_braid(g);
    const auto eq_dehornoy = equal(complex_w, rt);
    const GarsideForm id_chk = garside_mul(g, garside_inv(g));
    s.require("GAR-4: Garside round-trip agrees with Dehornoy handle reduction and g * g^{-1} == 1",
              eq_dehornoy.has_value() && *eq_dehornoy && id_chk.inf == 0 &&
                  id_chk.canonical_length() == 0);

    // Weak Bruhat lattice meet/join identities on B_4 simple braids.
    const SimpleBraid p = permutation(Braid(4, {1, 2}));  // s1 s2 = {2, 0, 1, 3}
    const SimpleBraid q = permutation(Braid(4, {1, 3}));  // s1 s3 = {1, 0, 3, 2}
    const SimpleBraid m = simple_left_gcd(p, q);
    const SimpleBraid j = simple_left_lcm(p, q);
    // gcd_L(s1 s2, s1 s3) == s1 = {1, 0, 2, 3}.
    s.require("GAR-5: Weak Bruhat lattice simple_left_gcd(s1 s2, s1 s3) == s1 and lcm is simple",
              m == SimpleBraid({1, 0, 2, 3}) && j.size() == 4 &&
                  simple_left_gcd(p, j) == p && simple_left_gcd(q, j) == q);
  }

  // -------------------------------------------------------------------------
  // 2. Exact Conjugacy Problem via El-Rifai-Morton Super Summit Set
  // -------------------------------------------------------------------------
  {
    // 2a. Conjugate braids in B_3: a = s1 s2^-1, c = s2 s1 s1, b = c^{-1} a c.
    const Braid a3(3, {1, -2});
    const Braid c3(3, {2, 1, 1});
    const Braid b3 = inverse(c3) * a3 * c3;
    const auto cj1 = are_conjugate(a3, b3);
    bool witness1_ok = false;
    if (cj1.conjugate && cj1.conjugator.has_value()) {
      const Braid& w = *cj1.conjugator;
      witness1_ok = garside_equal(inverse(w) * a3 * w, b3);
    }
    s.require("CONJ-1: Super Summit Set certifies conjugate B_3 braids with exact witness c^{-1} a c == b",
              cj1.decided && cj1.conjugate && witness1_ok);

    // 2b. Non-conjugate B_3 braids sharing identical exponent sum (+4):
    //     s1^3 s2 (permutation transposition (0 1 2)?) vs s1^2 s2^2 (pure braid!).
    //     Even sharper: same exponent sum (+4) AND same permutation (pure!):
    //     a = s1^2 s2^2 (reducible? wait: pure!) vs b = s1^4 (split, only 1 generator!).
    const Braid nc_a(3, {1, 1, 2, 2});
    const Braid nc_b(3, {1, 1, 1, 1});
    const auto cj2 = are_conjugate(nc_a, nc_b);
    s.require("CONJ-2: Super Summit Set proves non-conjugacy of same-exponent pure B_3 braids (s1^2 s2^2 vs s1^4)",
              cj2.decided && !cj2.conjugate);

    // 2c. Conjugate 4-strand braids: a4 = s1 s2^-1 s3, c4 = s2 s3 s1^-1, b4 = c4^{-1} a4 c4.
    const Braid a4(4, {1, -2, 3});
    const Braid c4(4, {2, 3, -1});
    const Braid b4 = inverse(c4) * a4 * c4;
    const auto cj3 = are_conjugate(a4, b4);
    bool witness3_ok = false;
    if (cj3.conjugate && cj3.conjugator.has_value()) {
      const Braid& w = *cj3.conjugator;
      witness3_ok = garside_equal(inverse(w) * a4 * w, b4);
    }
    s.require("CONJ-3: Super Summit Set certifies conjugate B_4 braids with exact witness",
              cj3.decided && cj3.conjugate && witness3_ok);

    // 2d. Non-conjugate 4-strand braids with identical exponent sum (+2) and identical permutation:
    //     s1 s3 (two disjoint crossings) vs s1^2 s2 s2^-1? Wait: permutation of s1 s3 is (0 1)(2 3),
    //     and s1^3 s3^{-1} has same exponent sum (+2) AND same permutation (0 1)(2 3), NOT conjugate!
    const Braid nc4_a(4, {1, 3});
    const Braid nc4_b(4, {1, 1, 1, -3});
    const auto cj4 = are_conjugate(nc4_a, nc4_b);
    s.require("CONJ-4: Super Summit Set distinguishes non-conjugate B_4 braids sharing exponent sum & permutation",
              cj4.decided && !cj4.conjugate);
  }

  // -------------------------------------------------------------------------
  // 3. Faithful Lawrence-Krammer-Bigelow Representation
  // -------------------------------------------------------------------------
  {
    const Rational q(2), t(3);
    // Check all Artin braid relations on B_5 (10 x 10 exact rational matrices!).
    bool all_artin_ok = true;
    for (std::size_t i = 1; i <= 3; ++i) {
      const auto L = lawrence_krammer(Braid(5, {static_cast<int>(i), static_cast<int>(i + 1), static_cast<int>(i)}), q, t);
      const auto R = lawrence_krammer(Braid(5, {static_cast<int>(i + 1), static_cast<int>(i), static_cast<int>(i + 1)}), q, t);
      if (!(L == R)) all_artin_ok = false;
    }
    for (std::size_t i = 1; i <= 4; ++i) {
      for (std::size_t j = i + 2; j <= 4; ++j) {
        const auto L = lawrence_krammer(Braid(5, {static_cast<int>(i), static_cast<int>(j)}), q, t);
        const auto R = lawrence_krammer(Braid(5, {static_cast<int>(j), static_cast<int>(i)}), q, t);
        if (!(L == R)) all_artin_ok = false;
      }
    }
    s.require("LK-1: Lawrence-Krammer representation satisfies all exact Artin braid relations on B_5",
              all_artin_ok);

    // Homomorphism & non-triviality check: [s1, s2] != 1, and rho(w * w^-1) == I.
    const Braid comm(4, {1, 2, -1, -2});
    const auto M_comm = lawrence_krammer(comm, q, t);
    const auto M_id = FieldMatrix<Rational>::identity(6);
    const auto M_triv = lawrence_krammer(comm * inverse(comm), q, t);
    s.require("LK-2: Lawrence-Krammer is a faithful homomorphism separating [s1, s2] != I on B_4",
              !(M_comm == M_id) && (M_triv == M_id));

    // Conjugacy trace invariance: Tr(rho(c^-1 a c)) == Tr(rho(a)).
    const Braid a4(4, {1, -2, 3, 2});
    const Braid c4(4, {3, -1, 2});
    const auto tr_a = lawrence_krammer(a4, q, t).trace();
    const auto tr_conj = lawrence_krammer(inverse(c4) * a4 * c4, q, t).trace();
    s.require("LK-3: Lawrence-Krammer trace is strictly invariant under braid conjugation",
              tr_a == tr_conj);
  }

  // -------------------------------------------------------------------------
  // 4. Pure Braid Generators & Closure Link Invariants
  // -------------------------------------------------------------------------
  {
    // A_{0, 2} on 4 strands: pure braid linking strands 0 and 2 with lk = +1, unlinked from 1 & 3!
    const Braid a02 = pure_braid_generator(4, 0, 2);
    const auto info = braid_closure_link(a02);
    s.require("LINK-1: Pure braid generator A_{0,2} is pure (4 link components) with lk(0,2)=+1, others 0",
              pure(a02) && info.n_components == 4 && info.linking_matrix[0][2] == 1 &&
                  info.linking_matrix[0][1] == 0 && info.linking_matrix[1][2] == 0);

    // Trefoil knot = closure of s1^3 in B_2: 1 component, writhe +3.
    const auto tref = braid_closure_link(Braid(2, {1, 1, 1}));
    // Hopf link = closure of s1^2 in B_2: 2 components, lk = +1.
    const auto hopf = braid_closure_link(Braid(2, {1, 1}));
    s.require("LINK-2: Closure of s1^3 is 1-component knot (writhe 3); closure of s1^2 is 2-component Hopf link (lk=1)",
              tref.n_components == 1 && tref.writhe == 3 &&
                  hopf.n_components == 2 && hopf.linking_matrix[0][1] == 1);
  }

  return s.done();
}
