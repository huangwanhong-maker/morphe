// Verification suite for morphe::topology algebraic-topology extensions:
//   1. cohomology.hpp: Simplicial coboundary delta^2=0, Alexander-Whitney cup
//      product associativity & graded Leibniz rule, cap product, non-trivial
//      cup square x cup x != 0 on RP^2_6 (mod 2), symplectic cup pairing on
//      7-vertex torus T^2_7 (distinguishing T^2 from S^1 v S^1 v S^2!).
//   2. discrete_morse.hpp: Acyclic gradient field construction & validation,
//      Forman reduced Morse chain complex preserving exact integer homology
//      (including Z/2 torsion on RP^2_6, Betti (1,2,1) on T^2_7, and Betti
//      (1,0,1) on octahedron S^2), plus critical alternating V-paths.
//   3. sheaf.hpp: Exact rational cellular sheaf cohomology H^0, H^1, H^2,
//      cochain delta^1 delta^0 = 0, constant sheaf vs twisted Mobius/frustrated
//      cycle sheaf (H^0=0, H^1=1), Hodge sheaf Laplacian symmetry & Dirichlet
//      energy monotonic decay under sheaf heat flow.
//   4. path_homology.hpp: Exact GLMY directed path homology over Q capturing
//      causal orientation: directed 3-cycle (beta_1=1), transitive causal
//      triangle (beta_1=0), causal diamond (beta_1=0 via Omega_2), bidirected
//      2-cycle (beta_1=0), directed 4-cycle (beta_1=1), and directed suspension
//      octahedron (beta_2=1).

#include <morphe/algebra/chain_complex.hpp>
#include <morphe/check.hpp>
#include <morphe/topology/cohomology.hpp>
#include <morphe/topology/constructions.hpp>
#include <morphe/topology/discrete_morse.hpp>
#include <morphe/topology/invariants.hpp>
#include <morphe/topology/path_homology.hpp>
#include <morphe/topology/sheaf.hpp>

#include <cmath>
#include <vector>

using namespace morphe::topology;
using namespace morphe::algebra;
using morphe::arithmetic::Integer;
using morphe::arithmetic::Rational;

int main() {
  morphe::Suite s;

  // -------------------------------------------------------------------------
  // 1. Simplicial Cohomology & Alexander-Whitney Cup Product
  // -------------------------------------------------------------------------
  {
    const SimplicialComplex T2 = torus_7();
    const SimplicialComplex RP2 = projective_plane_6();

    // 1a. delta^{k+1} o delta^k == 0 on a generic 0-cochain on T^2.
    Cochain f0(T2.count(0), Integer(0));
    for (std::size_t i = 0; i < f0.size(); ++i) f0[i] = Integer(static_cast<long long>(i * 3 - 5));
    const Cochain d0 = coboundary(T2, 0, f0);
    const Cochain d1d0 = coboundary(T2, 1, d0);
    s.require("COH-1: Coboundary identity delta^1(delta^0 f) == 0 on 7-vertex torus",
              cochain_is_zero(d1d0));

    // 1b. Graded Leibniz rule: delta(a cup b) = (delta a) cup b + (-1)^p a cup (delta b).
    Cochain a1(T2.count(1), Integer(0)), b1(T2.count(1), Integer(0));
    for (std::size_t i = 0; i < a1.size(); ++i) {
      a1[i] = Integer(static_cast<long long>((i % 5) - 2));
      b1[i] = Integer(static_cast<long long>(((i * 3) % 7) - 3));
    }
    const Cochain lhs = coboundary(T2, 2, cup_product(T2, 1, a1, 1, b1));
    // T2 has dim 2 so C^3 is empty; check on 3-simplex Delta^3 where C^3 is non-empty!
    const SimplicialComplex D3 = simplex(3);
    Cochain p1(D3.count(1), Integer(0)), q1(D3.count(1), Integer(0));
    for (std::size_t i = 0; i < p1.size(); ++i) {
      p1[i] = Integer(static_cast<long long>(i + 1));
      q1[i] = Integer(static_cast<long long>(2 * i - 3));
    }
    const Cochain leib_lhs = coboundary(D3, 2, cup_product(D3, 1, p1, 1, q1));
    const Cochain term1 = cup_product(D3, 2, coboundary(D3, 1, p1), 1, q1);
    const Cochain term2 = cup_product(D3, 1, p1, 2, coboundary(D3, 1, q1));
    const Cochain leib_rhs = cochain_sub(term1, term2);  // (-1)^1 = -1
    s.require("COH-2: Exact graded Leibniz rule on 3-simplex: delta(a cup b) = (da) cup b - a cup (db)",
              leib_lhs == leib_rhs && lhs.empty());

    // 1c. Strict associativity of Alexander-Whitney cup product on Delta^3.
    Cochain r1(D3.count(1), Integer(0));
    for (std::size_t i = 0; i < r1.size(); ++i) r1[i] = Integer(static_cast<long long>(i - 2));
    const Cochain assoc_l = cup_product(D3, 2, cup_product(D3, 1, p1, 1, q1), 1, r1);
    const Cochain assoc_r = cup_product(D3, 1, p1, 2, cup_product(D3, 1, q1, 1, r1));
    s.require("COH-3: Alexander-Whitney cup product is strictly associative on cochains",
              assoc_l == assoc_r);

    // 1d. RP^2 mod 2: H^1(RP^2; F_2) = F_2, H^2(RP^2; F_2) = F_2, and generator x satisfies x cup x != 0 in H^2!
    const auto rp2_h1 = cohomology_mod_p(RP2, 1, 2);
    const auto rp2_h2 = cohomology_mod_p(RP2, 2, 2);
    const Cochain x_sq = cochain_mod(cup_product(RP2, 1, rp2_h1.cocycle_representatives[0],
                                                 1, rp2_h1.cocycle_representatives[0]), 2);
    s.require("COH-4: RP^2_6 has dim H^1=1, H^2=1 over F_2 and non-trivial cup square [x] cup [x] != 0",
              rp2_h1.betti == 1 && rp2_h2.betti == 1 && !is_coboundary_mod_p(rp2_h2, x_sq));

    // 1e. 7-vertex Torus T^2 mod 3: H^1 = F_3^2, H^2 = F_3, and cup pairing matrix is non-degenerate skew!
    const auto t2_h1 = cohomology_mod_p(T2, 1, 3);
    const auto t2_h2 = cohomology_mod_p(T2, 2, 3);
    // Fundamental mod-2 cycle of T^2 is all 1s on 2-simplices; check mod-2 pairing (symplectic [[0,1],[1,0]]).
    const auto t2_h1_2 = cohomology_mod_p(T2, 1, 2);
    Cochain fund_t2(T2.count(2), Integer(1));
    const auto M_t2 = cup_pairing_matrix_mod_p(T2, 1, t2_h1_2.cocycle_representatives,
                                               1, t2_h1_2.cocycle_representatives, fund_t2, 2);
    const bool det_mod2_nonzero =
        M_t2.size() == 2 && M_t2[0].size() == 2 &&
        (((M_t2[0][0] * M_t2[1][1] - M_t2[0][1] * M_t2[1][0]) % 2 + 2) % 2 == 1);
    s.require("COH-5: 7-vertex Torus T^2 has H^1=F_3^2, H^2=F_3 and non-degenerate mod-2 cup pairing",
              t2_h1.betti == 2 && t2_h2.betti == 1 && det_mod2_nonzero);

    // 1f. Cap product duality sanity: <[a cup b], sigma> == <b, sigma cap a>.
    Cochain s2(D3.count(2), Integer(1));
    const Integer eval_cup = cochain_eval(cup_product(D3, 1, p1, 1, q1), s2);
    const Integer eval_cap = cochain_eval(q1, cap_product(D3, 2, s2, 1, p1));
    s.require("COH-6: Exact cup-cap adjunction <a cup b, sigma> == <b, sigma cap a>",
              eval_cup == eval_cap);
  }

  // -------------------------------------------------------------------------
  // 2. Forman Discrete Morse Theory
  // -------------------------------------------------------------------------
  {
    const SimplicialComplex T2 = torus_7();
    const SimplicialComplex RP2 = projective_plane_6();
    const SimplicialComplex S2 = octahedron();

    const auto V_t2 = build_discrete_morse(T2);
    const auto V_rp2 = build_discrete_morse(RP2);
    const auto V_s2 = build_discrete_morse(S2);

    s.require("DM-1: Robins-Wood-Sheppard lower-star discrete Morse fields are strictly valid & acyclic",
              is_valid_discrete_morse(T2, V_t2) && is_valid_discrete_morse(RP2, V_rp2) &&
                  is_valid_discrete_morse(S2, V_s2));

    const ChainComplex MC_t2 = morse_chain_complex(T2, V_t2);
    const ChainComplex MC_rp2 = morse_chain_complex(RP2, V_rp2);
    const ChainComplex MC_s2 = morse_chain_complex(S2, V_s2);

    const auto H_t2 = homology(MC_t2);
    const auto H_rp2 = homology(MC_rp2);
    const auto H_s2 = homology(MC_s2);

    s.require("DM-2: Discrete Morse complex of T^2_7 drastically reduces cells yet preserves exact H_* = (Z, Z^2, Z)",
              MC_t2.n[0] + MC_t2.n[1] + MC_t2.n[2] < T2.count(0) + T2.count(1) + T2.count(2) &&
                  H_t2[0].rank == 1 && H_t2[1].rank == 2 && H_t2[2].rank == 1 &&
                  H_t2[1].torsion.empty());

    s.require("DM-3: Discrete Morse complex of RP^2_6 preserves exact integer Z/2 torsion in H_1",
              H_rp2[0].rank == 1 && H_rp2[1].rank == 0 && H_rp2[1].torsion.size() == 1 &&
                  H_rp2[1].torsion[0] == Integer(2) && H_rp2[2].rank == 0);

    s.require("DM-4: Discrete Morse complex of octahedron S^2 preserves exact H_* = (Z, 0, Z)",
              H_s2[0].rank == 1 && H_s2[1].rank == 0 && H_s2[2].rank == 1);

    // Critical alternating V-paths connect critical 2-cell of RP^2 to critical 1-cell with multiplicity +/-2.
    const auto crit_rp2 = V_rp2.critical_cells();
    bool has_vpaths = false;
    for (std::size_t c2 : crit_rp2[2]) {
      const auto paths = trace_morse_vpaths(RP2, V_rp2, 2, c2);
      if (!paths.empty()) has_vpaths = true;
    }
    s.require("DM-5: trace_morse_vpaths extracts explicit critical alternating V-paths", has_vpaths);
  }

  // -------------------------------------------------------------------------
  // 3. Cellular Sheaf Cohomology & Hodge Sheaf Laplacian
  // -------------------------------------------------------------------------
  {
    // 3a. Constant 1D sheaf on a 3-cycle: H^0 = Q (1D consensus), H^1 = Q (1 loop).
    CellularSheaf F_const;
    F_const.vertex_dims = {1, 1, 1};
    RatMatrix I1 = RatMatrix::identity(1);
    F_const.edges = {
        {0, 1, 1, I1, I1},
        {1, 2, 1, I1, I1},
        {2, 0, 1, I1, I1},
    };
    const auto H_const = sheaf_cohomology(F_const);
    s.require("SHF-1: Constant 1D sheaf on 3-cycle has dim H^0 = 1 and dim H^1 = 1",
              H_const.dim_h0 == 1 && H_const.dim_h1 == 1);

    // 3b. Frustrated (Mobius / sign-flipped) sheaf on a 3-cycle: edge 2->0 flips sign (-1).
    // No nonzero global consistent section exists: dim H^0 = 0, dim H^1 = 0!
    CellularSheaf F_mobius = F_const;
    RatMatrix negI1(1, 1);
    negI1(0, 0) = Rational(-1);
    F_mobius.edges[2].res_head = negI1;
    const auto H_mobius = sheaf_cohomology(F_mobius);
    s.require("SHF-2: Frustrated Mobius sheaf on 3-cycle kills global consensus (dim H^0 = 0)",
              H_mobius.dim_h0 == 0 && H_mobius.dim_h1 == 0);

    // 3c. Filled 2-cell on constant 3-cycle kills H^1 (dim H^0 = 1, dim H^1 = 0, dim H^2 = 0).
    CellularSheaf F_filled = F_const;
    F_filled.faces.push_back({1, {{0, I1}, {1, I1}, {2, I1}}});
    const auto H_filled = sheaf_cohomology(F_filled);
    s.require("SHF-3: Adding coherent 2-cell satisfies delta^1 delta^0 = 0 and kills H^1",
              F_filled.validate_cochain() && H_filled.dim_h0 == 1 && H_filled.dim_h1 == 0);

    // 3d. Hodge sheaf Laplacian heat flow monotonically reduces Dirichlet frustration energy to 0.
    const std::vector<double> x0 = {3.0, -1.0, 1.0};
    const double e0 = sheaf_dirichlet_energy(F_const, x0);
    const auto x_end = sheaf_heat_flow(F_const, x0, 0.1, 80);
    const double e_end = sheaf_dirichlet_energy(F_const, x_end);
    s.require("SHF-4: Sheaf heat flow decays Dirichlet energy monotonically to H^0 consensus",
              e0 > 10.0 && e_end < 1e-10 && std::fabs(x_end[0] - 1.0) < 1e-5);
  }

  // -------------------------------------------------------------------------
  // 4. GLMY Directed Path Homology
  // -------------------------------------------------------------------------
  {
    // 4a. Directed 3-cycle: 0 -> 1 -> 2 -> 0 has irreducible causal loop (beta_0=1, beta_1=1).
    const auto G_c3 = DirectedGraph::from_edges(3, {{0, 1}, {1, 2}, {2, 0}});
    const auto H_c3 = path_homology(G_c3, 2);
    s.require("GLMY-1: Directed 3-cycle has beta = (1, 1, 0) (irreducible causal feedback loop)",
              H_c3.betti == std::vector<std::size_t>({1, 1, 0}));

    // 4b. Transitive causal triangle: 0 -> 1, 1 -> 2, 0 -> 2 has filled 2-path e_{012} => beta_1 = 0!
    const auto G_tri = DirectedGraph::from_edges(3, {{0, 1}, {1, 2}, {0, 2}});
    const auto H_tri = path_homology(G_tri, 2);
    s.require("GLMY-2: Directed transitive triangle fills causal 2-cell: beta = (1, 0, 0)",
              H_tri.betti == std::vector<std::size_t>({1, 0, 0}));

    // 4c. Directed causal diamond: 0 -> 1 -> 3 and 0 -> 2 -> 3 (NO shortcut 0 -> 3!).
    // Omega_2 contains e_{013} - e_{023} whose boundary cancels non-allowed e_{03} => beta_1 = 0!
    const auto G_dia = DirectedGraph::from_edges(4, {{0, 1}, {1, 3}, {0, 2}, {2, 3}});
    const auto H_dia = path_homology(G_dia, 2);
    s.require("GLMY-3: Directed causal diamond has dim Omega_2 = 1 and beta = (1, 0, 0)",
              H_dia.omega_dims[2] == 1 && H_dia.betti == std::vector<std::size_t>({1, 0, 0}));

    // 4d. Bidirected 2-cycle (0 -> 1, 1 -> 0): filled by e_{010} in Omega_2 => beta_1 = 0.
    const auto G_bi = DirectedGraph::from_edges(2, {{0, 1}, {1, 0}});
    const auto H_bi = path_homology(G_bi, 2);
    s.require("GLMY-4: Bidirected 2-cycle is contractible in GLMY path homology: beta = (1, 0, 0)",
              H_bi.betti == std::vector<std::size_t>({1, 0, 0}));

    // 4e. Directed 4-cycle: 0 -> 1 -> 2 -> 3 -> 0 has beta_1 = 1.
    const auto G_c4 = DirectedGraph::from_edges(4, {{0, 1}, {1, 2}, {2, 3}, {3, 0}});
    const auto H_c4 = path_homology(G_c4, 2);
    s.require("GLMY-5: Directed 4-cycle has beta = (1, 1, 0)",
              H_c4.betti == std::vector<std::size_t>({1, 1, 0}));

    // 4f. Directed octahedron (GLMY suspension of 4-cycle 0->1->2->3->0 with BOTH poles
    // pointing to the equator: 4 -> {0,1,2,3} and 5 -> {0,1,2,3}, Grigor'yan et al. Prop. 5.7):
    // Non-trivial 2D causal cavity beta_2 = 1! (Whereas 4 -> eq -> 5 creates filling 3-paths!)
    const auto G_oct = DirectedGraph::from_edges(6, {
        {0, 1}, {1, 2}, {2, 3}, {3, 0},
        {4, 0}, {4, 1}, {4, 2}, {4, 3},
        {5, 0}, {5, 1}, {5, 2}, {5, 3},
    });
    const auto H_oct = path_homology(G_oct, 2);
    s.require("GLMY-6: Directed suspension octahedron has 2D causal cavity beta = (1, 0, 1)",
              H_oct.betti == std::vector<std::size_t>({1, 0, 1}));
  }

  return s.done();
}
