# algebra: Exact Linear Algebra, Homology, Groups and Their Representations

*Status: draft (2026-10-24): integer matrices and the Smith normal form, chain complexes and their homology, finitely presented groups, finite groups; linear algebra over exact fields, character tables, group algebras and their Wedderburn decomposition, the representations of the symmetric groups, Fourier transforms on finite groups.* Automatic groups, Lie algebras over general rings and universal algebra are planned ([decision 0004](../development/decisions/0004-the-first-slice-cell-complexes.md), §2.1).

*New (2026-11-13):* the braid groups ([decision 0014](../development/decisions/0014-braid-groups.md)): words in Artin's generators, the word problem by Dehornoy's handle reduction and by Artin's action on the free group, Dynnikov's coordinates, and the Burau representation with the Alexander polynomial of a closure. kinesis reads braids from trajectories on them.

*New (2026-10-24):* the representation theory of finite groups, exactly: the character table of any group given by its table (Dixon–Schneider, values in ℚ(ζ_e)); the group algebra K[G] with its central primitive idempotents and its blocks, ℂ[G] ≅ ⊕_χ M_{χ(1)}(ℂ) measured rather than assumed, and the rational blocks, ℚ[C_n] ≅ ⊕_{d | n} ℚ(ζ_d); Young's seminormal form of S_n with the Murnaghan–Nakayama rule and the hook length formula, the Fourier transform on S_n and the matrix units of ℚ[S_n]; the Fourier transform of finite abelian groups and the fast Walsh–Hadamard transform. They are the algebra of group-equivariant grammars for genomes.

[Finite-index subgroups](cosets.md) include coset enumeration with replayable proofs, Schreier presentations, membership and cellular covering spaces.

[Word rewriting](rewriting.md) completes shortlex rules with replayable origins, checks critical overlaps and counts distinct elements by shortest length.

[Integer modules](integer_modules.md) include row Hermite form with witnesses, integral solutions, submodule intersections and induced maps of abelian presentations.

[Hyperplane arrangements](arrangements.md) connect exact signed circuits and real faces to Varchenko–Gel'fand chamber functions, Orlik–Solomon cohomology, symmetry and Aomoto resonance.

[Matroid geometry](matroid_geometry.md) connects weighted ultrametric fitting to balanced Bergman fans, tropical divisor intersections, Chow rings and exact Hodge–Riemann signatures. A road-distance example checks the fit by enumerating every binary hierarchy of five cities.

[Chain maps](chain_maps.md) compute induced maps on integral homology, explicit fillings, mapping cones and homotopies.

[Polynomial matrices and canonical forms](canonical_forms.md) include resultants, square-free factors, polynomial Smith witnesses, cyclic bases, primary projectors and additive Jordan–Chevalley decomposition over ℚ.

[Exact polynomial systems](ideals.md) cover sparse multivariate arithmetic, certified Gröbner bases, elimination, saturation, quotient matrices and tangent spaces over ℚ.

[Finite schemes](finite_schemes.md) add certified order conversion, real root counts, separating coordinates and sign queries at isolated points.

[Tensor algebra and arithmetic tensor geometry](arithmetic_tensor.md) include exact contractions, site maps, symbolic shared indices and finite dyadic estimates.

[Exterior and Clifford algebra](exterior.md) covers signed products, metric duality, linear maps, reflection and exact recovery of subspaces from Plücker coordinates.

[Complex geometry](complex_geometry.md) covers the projective line, conformal metric scaling and polynomial winding counts along rational polygons.

[Lie algebras over ℚ](lie.md) include exact structure and representation checks, derived series, central extensions and Chevalley–Eilenberg cohomology.

[Permutation groups](stabilizer_chain.md) use deterministic Schreier–Sims for orders, stabilizers, membership and indexed traversal without a full group table.

[Graded quotients and syzygies](graded.md) add Hilbert functions, dimension and multiplicity, first relations and constructive radical membership.

[Polynomial modules and minimal graded resolutions](resolutions.md) add module Gröbner bases with lifts, kernels, pullbacks and intersections, higher syzygies, exactness checks and Betti tables over ℚ.

[Derived functors and intersections](derived.md) give presentations of Tor and graded Ext, maps in both variables, comparison homotopies, connecting morphisms, Yoneda products, extension classes and explicit splittings. Geometric examples compute excess intersection classes and finite-length Tor sums.

## 1. Purpose

The algebra that topology, physics and the study of symmetric structures need exactly: linear algebra over ℤ and over exact fields, the homology of chain complexes with its generators, groups given by generators and relations, finite groups with the homomorphisms into them, and their representations: characters, group algebras and Fourier transforms. Its numerical counterpart, linear algebra in floating point, is calx's `linalg`; Lie groups acting on space are physis's `symmetry`.

## 2. Concepts

- **The Smith normal form** U A V = diag(d₁ | d₂ | … | d_r, 0, …) with U, V unimodular (Smith 1861; Newman 1972, Theorem II.9). The invariant factors give the abelian group a matrix presents, and the rank over ℚ. The algorithm brings a least entry to the pivot, clears its row and column by division with remainder, and restores divisibility (Cohen 1993, Algorithm 2.4.14); the transforms and their inverses are accumulated on request.
- **Homology in two phases.** First an algebraic reduction of the chain complex by unit pivots (Kaczynski, Mischaikow and Mrozek 2004, §4.4), which for a cell complex contracts a spanning tree and removes free faces, keeping for each surviving cell its lift to an original chain; then the Smith normal form of the small remainder, from whose transforms the generators are read (Munkres 1984, §11). Generators are cycles of the original complex: a basis of the free part, and a cycle of the stated order for each torsion factor. Cohomology follows by the universal coefficient theorem, Betti numbers over 𝔽_p from ranks modulo p.
- **Presentations and Tietze moves.** Words are sequences of letters ±i; `simplify` reduces relators freely and cyclically, removes repeats up to rotation and inversion, and eliminates a generator occurring once in a relator (Lyndon and Schupp 1977, §II.2). It terminates and preserves the group, and claims no normal form: the isomorphism problem is undecidable (Adian 1957; Rabin 1958).
- **Finite groups and homomorphisms.** Groups by their tables, built for the classical families and by closure of permutations; homomorphisms from a presented group are enumerated by backtracking, testing each relator as soon as its generators are assigned. For the fundamental group of a surface the count is a character sum (Frobenius 1896; Mednykh 1978), which the checks use.
- **Braid groups.** B_n is presented by σ_1, …, σ_{n−1} with σ_i σ_j = σ_j σ_i for |i − j| ≥ 2 and σ_i σ_{i+1} σ_i = σ_{i+1} σ_i σ_{i+1} (Artin 1925; Kassel and Turaev 2008, §1.1). *Conventions:* a word is read from the left in time, and σ_i is the counterclockwise half-exchange of the strands at positions i and i + 1, the left one passing below; sources that take it clockwise are read with every letter inverted. *The word problem, twice.* Dehornoy's handle reduction (Dehornoy 1997): a σ_i-handle σ_i^e u σ_i^{−e}, with only letters of index above i in u, is reduced by deleting its ends and replacing each σ_{i+1}^d of u by σ_{i+1}^{−e} σ_i^d σ_{i+1}^e; every sequence of reductions ends, in a word whose letters of lowest index have one sign, and a braid is trivial exactly when its reduced word is empty. No polynomial bound on the steps is proved, so a bound is taken and passing it is reported. Artin's action on the free group (σ_i: x_i ↦ x_i x_{i+1} x_i⁻¹, x_{i+1} ↦ x_i) is faithful and decides short words: it is the independent check of the first. *Dynnikov's coordinates* (Dynnikov 2002; the rules as Thiffeault 2010, Eqs. 17–19, which are for his σ_i, this library's σ_i⁻¹): a curve system on the disc with n punctures is 2n − 4 integers, on which a generator acts by rules of +, −, max and min, so that a braid of length ℓ acts in O(ℓ) operations on integers without bound. *Burau's representation* (Burau 1936; Kassel and Turaev §3.1) sends σ_i to the identity with the block [[1 − t, t], [1, 0]] over ℤ[t, t⁻¹]; it is faithful for n ≤ 3 and not for n ≥ 5, and is never used to decide equality. A first minor of I − ψ(β) is the Alexander polynomial of the closure of β, up to a unit.
- **Linear algebra over a field.** Gaussian elimination is written once for any exact field K (ℚ, ℚ(ζ_m)): rank, determinant and inverse in O(m n r) operations for an m × n matrix of rank r. Over ℚ it is held to the Smith form's ranks and to Bareiss's determinants over ℤ.
- **Characters by the Dixon–Schneider method.** *Definitions.* For the classes K_j (h_j = |K_j|, g_j ∈ K_j) the class sums C_j span the centre of ℂ[G], C_j C_k = Σ_l a_{jkl} C_l with a_{jkl} = #{(x, y) ∈ K_j × K_k : x y = g_l}; the central character of an irreducible χ is ω_χ(C_j) = h_j χ(g_j)/χ(1). *Result.* ω_χ is an algebra homomorphism of the centre, so w_χ = (ω_χ(C_j))_j is a common eigenvector of the class matrices M_j = (a_{jkl})_{kl}, and the r vectors w_χ are, up to scalars, all of them. *The algorithm* (Dixon 1967; Schneider 1990): compute the common eigenvectors modulo the least prime p ≡ 1 (mod e) with p > 2√|G|. The reductions stay independent, since the column orthogonality relations survive modulo p with the units |C_G(g)| on the right, so the common eigenspaces are lines; they are found one class matrix at a time, each space split by the eigenspaces of the next matrix restricted to it. Then χ(1)² ≡ |G| / Σ_j ω_j ω_{j*} / h_j has one root in [1, √|G|]; the values θ(χ(g)) follow; and each is lifted to ℤ[ζ_e] exactly through the multiplicities m_k = (1/o) Σ_i χ(g^i) ζ_o^{−ik} of the eigenvalues of ρ(g), integers in [0, χ(1)] below p. It terminates on every finite group, in O(|G|² + |G| r + r⁴ + p r²) operations. The table carries the classes, their sizes and representatives, the class of each element and the inverse classes; with it come power maps, inner products of class functions, Frobenius–Schur indicators (Isaacs 1976, ch. 4) and the Galois conjugates of characters.
- **The group algebra and its blocks.** K[G] has the elements as basis and the convolution product. *Results* (Serre 1977, §2.6, Theorem 8, and ch. 6): e_χ = (χ(1)/|G|) Σ_g χ(g⁻¹) g are the central primitive idempotents of ℂ[G], e_χ e_ψ = δ_{χψ} e_χ, Σ_χ e_χ = 1, and ℂ[G] e_χ ≅ M_{χ(1)}(ℂ), so ℂ[G] ≅ ⊕_χ M_{χ(1)}(ℂ). Nothing of this is assumed in the code: the idempotents are formed from the computed table, their relations checked by exact multiplication, and each block's dimension measured as the rank of x ↦ x e_χ. Any f is the sum of its isotypic components f e_χ. Over ℚ the central primitive idempotents are the sums of the e_χ over the Galois orbits of characters (proved in `group_algebra.hpp`), of dimension |orbit| χ(1)², and there are as many as conjugacy classes of cyclic subgroups (Serre 1977, §13.1), which the checks count independently. For C_n this is ℚ[C_n] ≅ ⊕_{d | n} ℚ(ζ_d), each block generated by a root of Φ_d.
- **The representations of S_n.** Young's seminormal form gives ρ_λ by rational matrices for the Coxeter generators (i i+1) on the standard tableaux of shape λ: its diagonal the reciprocal axial distances, forced by the Jucys–Murphy elements, its off-diagonal pairs (1, 1 − α²) a rescaling of Young's orthogonal form (Okounkov and Vershik 1996); ρ(σ) is the product along the bubble-sort word of σ. The Murnaghan–Nakayama rule on β-numbers gives the characters as integers (Sagan 2001, §4.10), the hook length formula the degrees (Frame, Robinson and Thrall 1954; Sagan 2001, §3.10). *The Fourier transform* (Diaconis 1988, ch. 2): f̂(λ) = Σ_σ f(σ) ρ_λ(σ), inverted by f(σ) = (1/n!) Σ_λ d_λ tr(ρ_λ(σ⁻¹) f̂(λ)), with (f ∗ g)^ = f̂ ĝ for the product of ℚ[S_n]. The inverse transforms E^λ_{ST} of the matrix units are matrix units of ℚ[S_n], the explicit isomorphism ℚ[S_n] ≅ ⊕_λ M_{d_λ}(ℚ); the E^λ_{TT} are primitive idempotents generating minimal left ideals, and sum over T to e_λ.
- **Fourier transforms of abelian groups.** For A = C_{n_1} × ⋯ × C_{n_k}, f̂(y) = Σ_x f(x) ζ_N^{⟨x, y⟩} in ℚ(ζ_N), N = lcm(n_i), computed axis by axis in O(|A| Σ n_i), with its inverse, the convolution theorem and Plancherel's identity; for (C_2)^k, the Walsh–Hadamard transform over ℤ by k passes of butterflies, O(k 2^k), its matrix H_2^{⊗k} (Sylvester 1867), the inverse exact over ℚ.

## 3. Content

| Header | Content |
|---|---|
| `matrix.hpp` | `Matrix` (dense, row-major), `SparseMatrix` (by columns), `Vector` of `Entry{index, value}`, `axpy`, `coefficient`, products |
| `smith.hpp` | `smith(A, {U, V, U_inverse, V_inverse})` → `Smith{D, diagonal, U, V, U_inverse, V_inverse}`; `torsion`; `rank_mod(A, p)` |
| `chain_complex.hpp` | `ChainComplex{n, boundary}` with `validate`, `euler_characteristic`; `reduce`; `homology(C, generators)` → `HomologyGroup{rank, torsion, free_generators, torsion_generators}`; `betti(C, p)`; `cohomology(H)` |
| `presentation.hpp` | `Word`, `inverse`, `reduce`, `cyclic_reduce`, `canonical_cyclic`; `Presentation{generators, relators, names}`; `simplify` → `Simplified{presentation, kept}`; `abelianisation` → `AbelianGroup{rank, torsion}` |
| `determinant.hpp` | `determinant(A)` over ℤ by Bareiss's fraction-free elimination with row exchanges (Bareiss 1968), every intermediate a minor; `minor_matrix`, `minor`; `determinant(n, entries)` over ℚ by clearing the denominators of each row |
| `finite_group.hpp` | `FiniteGroup` (table, inverses, `evaluate`, `element_order`, `is_abelian`); `cyclic`, `dihedral`, `symmetric`, `alternating`, `quaternion`, `direct_product`, `permutation_group`; `conjugacy_classes`; `for_each_homomorphism`, `count_homomorphisms` |
| `action.hpp` | `GroupAction` of a finite group on a finite set, from the images of its elements, checked to be an action, with a sign ε: G → {±1} under which elements act on words by anti-automorphisms (reversal); `orbit`, `orbit_index`, `stabiliser`, `fixed_points`, `burnside` (Burnside's lemma, exact); on words `act_on_word`, `canonical` (the least image), `fixed_words` and `word_orbits` (the orbits of Σⁿ by Burnside's lemma without enumeration); `regular_action` (decision 0006: the actions behind formal's grammars with symmetry) |
| `braid.hpp` | `Braid{strands, word}` with `operator*`, `inverse`, `power`, `free_reduced`, `permutation`, `pure`, `exponent_sum`, `crossings` (the pairs of labelled strands that cross), `forget` (strands removed); `handle_reduce`, `trivial`, `equal`, `compare` (Dehornoy's order); `artin_images` on the free group, within a bound on length; `Dynnikov` coordinates, `generating_loops`, `act`; `burau` over ℤ[t, t⁻¹], `determinant`, `alexander` (decision 0014) |
| `field_matrix.hpp` | `FieldMatrix<K>` over an exact field: `identity`, `transpose`, `trace`, `echelon`, `rank`, `determinant`, `inverse`; `+ − ×` and scalars |
| `characters.hpp` | `CharacterTable` (classes, sizes, representatives and their orders, `class_of`, `inverse_class`, `values` as `Cyclotomic`, `value(χ, g)`, `degree`, the prime and root used); `character_table(G)` by Dixon–Schneider; `class_multiplication_coefficients`, `class_matrix`, `power_map`, `inner_product`, `decompose`, `frobenius_schur`, `galois_conjugate` |
| `group_algebra.hpp` | `GroupAlgebra<K>` (`zero`, `one`, `basis`, `add`, `subtract`, `scale`, `multiply`, `is_central`, `right_multiplication`, `ideal_dimension`); `central_idempotent`, `wedderburn` → `WedderburnBlock`, `isotypic_components`, `to_cyclotomic`; `rational_wedderburn` → `RationalBlock`; `cyclic_rational_decomposition` → `CyclicBlock` |
| `symmetric_representations.hpp` | `Partition`, `partitions`, `conjugate`, `cycle_type`, `standard_tableaux`, `hook_length_dimension`, `murnaghan_nakayama`; `SeminormalRep` (`generator`, `apply_generator`, `operator()(σ)`, `tableaux`, `content`); `symmetric_permutations`; `SnFourier` (`images`, `transform`, `inverse`, `matrix_unit`, `minimal_idempotent`), `fourier_sn`, `inverse_fourier_sn` |
| `abelian_fourier.hpp` | `AbelianFourier` (`coordinates`, `index`, `group`, `pairing`, `character`, `transform`, `inverse`, `transform_by_definition`, `convolve`); `abelian_fourier`, `inverse_abelian_fourier`; `walsh_hadamard`, `inverse_walsh_hadamard` |
| [`polynomial_modules.hpp`](include/morphe/algebra/polynomial_modules.hpp) | Free-module division, certified Gröbner bases, kernels, pullbacks and intersections over ℚ[x] |
| [`resolutions.hpp`](include/morphe/algebra/resolutions.hpp) | Minimal graded resolutions, comparison maps on cokernels, exactness, Betti tables, regularity, depth and Hilbert series |
| [`monomial_betti.hpp`](include/morphe/algebra/monomial_betti.hpp) | Multigraded Betti numbers of monomial quotients from exact Taylor strand homology |
| [`graded_modules.hpp`](include/morphe/algebra/graded_modules.hpp), [`comparison.hpp`](include/morphe/algebra/comparison.hpp) | Signed internal degrees, subquotient coordinates and fillings, comparison lifts and homotopies |
| [`derived.hpp`](include/morphe/algebra/derived.hpp), [`extensions.hpp`](include/morphe/algebra/extensions.hpp) | Tor, internal Ext, induced and connecting maps, Yoneda composition and short exact sequences |
| [`derived_intersection.hpp`](include/morphe/algebra/derived_intersection.hpp) | First Tor as intersection modulo product, Euler characteristic at the homogeneous origin |

## 4. Checks

[Polynomial module and resolution checks](resolutions.md#independent-checks-and-reproduction) include maps into both sides of an intersection, shifted unit elimination, exactness beyond zero compositions, and Betti tables compared against Taylor and Koszul homology.

[Derived functor checks](derived.md#verification) compare Tor and Ext with Singular, verify long exact sequences and distinguish extension classes through explicit maps.

`tests/check_algebra.cpp`: a textbook Smith form; U A V = D, unimodularity and the divisibility chain on 300 random matrices, d₁ and d₁d₂ against gcds of minors; ranks modulo primes; the homology of 40 complexes built from known elementary pieces and disguised by random unimodular changes of basis, with generators that are cycles, free generators independent modulo boundaries, and Betti numbers mod 2 by universal coefficients; ℝP² with its torsion generator and its cohomology; Tietze simplification and abelianisation (surface groups, the Klein bottle); orders and class numbers of seven groups up to A₅; homomorphisms from the groups of the torus, the genus-2 surface, the projective plane and the Klein bottle into them against the formulas of Frobenius and Mednykh, with Frobenius–Schur indicators for the non-orientable ones.

`tests/check_characters.cpp`: the Hessenberg characteristic polynomial modulo p against determinants over ℤ; on 26 groups of orders 1 to 720 (cyclic, elementary abelian, dihedral, quaternion, alternating, symmetric, the Frobenius group of order 21, SL(2, 3), PSL(2, 7), direct products), both orthogonality relations exactly, Σ χ(1)² = |G|, as many characters as classes, χ(g⁻¹) = conj χ(g), linear characters homomorphisms, Galois stability, the class multiplication coefficients and class matrices against the character formula, the regular character, Frobenius–Schur indicators in {−1, 0, 1} counting square roots, and as many real characters as real classes; C_n, V_4, S_3, D_4 and Q_8 (one table, told apart by the indicator), A_4, A_5, the Frobenius group, SL(2, 3) and PSL(2, 7) by invariants computed from the definitions (roots of unity, the golden ratio, (−1 ± √−7)/2, a quaternionic character); S_4, S_5 and S_6 against Murnaghan–Nakayama; six direct products against products of characters.

`tests/check_group_algebra.cpp`: ranks and determinants over ℚ against the Smith form and Bareiss; det(AB) = det A det B and A A⁻¹ = I over ℚ(ζ_5); associativity and unit of the convolution; on nine groups up to S_5, e_χ² = e_χ, e_χ e_ψ = 0, Σ e_χ = 1, centrality, dim ℂ[G] e_χ = χ(1)², isotypic components; the rational blocks idempotent, central, orthogonal, of dimension |orbit| χ(1)², as many as the conjugacy classes of cyclic subgroups; ℚ[C_n] ≅ ⊕_{d | n} ℚ(ζ_d) for n ≤ 18, each block of dimension φ(d) and generated by a root of Φ_d.

`tests/check_symmetric.cpp`: partitions against Euler's pentagonal recurrence; tableaux against the hook length formula, Σ d_λ² = n! and Σ d_λ the number of involutions, n ≤ 10; Murnaghan–Nakayama against both orthogonality relations, n ≤ 9; the seminormal matrices against the Coxeter relations for every λ ⊢ n ≤ 8, against ρ(σ τ) = ρ(σ) ρ(τ) on all of S_4 and on samples of S_6 and S_8 (dimensions up to 90), their traces against Murnaghan–Nakayama; the Fourier transform on S_4 and S_5 (inversion, convolution, Plancherel, point masses) and S_6 (inversion); the matrix units of ℚ[S_3], ℚ[S_4] and ℚ[S_5], their idempotents generating minimal left ideals and summing to the central idempotents of the Dixon–Schneider table and to 1.

`tests/check_abelian_fourier.cpp`: on twelve abelian groups up to order 30, the transform against its definition, inversion, the convolution theorem, the convolution as the product of the group algebra, Plancherel, the characters against the Dixon–Schneider table; the Walsh–Hadamard transform against its definition, its inverse, Σ ĥ² = 2^k Σ f², the XOR convolution theorem, and the abelian transform of (C_2)^k.

`tests/check_action.cpp`: maps that are not actions, and signs that are not homomorphisms, refused; the regular action of every group free and transitive; the orbit–stabiliser theorem and Burnside's count on S₄ acting on the cosets of its cyclic subgroups; the orbits of words of length up to 6 by Burnside's lemma against enumeration, for the Klein group on four letters and for actions with reversing elements.

`tests/check_braid.cpp` (39): Artin's relations as the identity by handle reduction; handle reduction against Artin's faithful action on words made trivial by inserted relators and on random words, for three to six strands; Garside's element (Δ² central, Δ σ_i Δ⁻¹ = σ_{n−i}, (σ_1 ⋯ σ_{n−1})ⁿ = Δ²); permutations, exponent sums and the crossings of labelled strands; Dehornoy's order total on a sample; Dynnikov's rules by the braid relations on random coordinates, the full twist fixing every curve system, and the growth rates of σ_1 σ_2⁻¹ and σ_1 σ_2 σ_3⁻¹ against log((3 + √5)/2) and the logarithm of the largest root of x⁴ − 2x³ − 2x + 1 (Ko, Los and Song 2002), both agreeing with the growth of Artin's words; the Burau matrices (the relations exactly, rows summing to 1, determinant (−t)^e) and the Alexander polynomials of the unknot, the Hopf link, the trefoil, the figure-eight knot and 5_1.

`tests/check_determinant.cpp`: Bareiss's elimination against the Leibniz expansion on random matrices with many zeros (so that pivots are exchanged); the sign of every permutation of five letters; multiplicativity on matrices whose determinants exceed 64 bits; Vandermonde's product; singular matrices; the Hilbert matrices over ℚ against det Hₙ = cₙ⁴ / c₂ₙ, cₙ = ∏_{i<n} i!; minors against the expansion along a row.

## 5. Dependencies

morphe `arithmetic`.

## 6. References

- Smith, H. J. S. (1861), On systems of linear indeterminate equations and congruences, *Phil. Trans. R. Soc.* 151, 293–326.
- Newman, M. (1972), *Integral Matrices*, Academic Press.
- Cohen, H. (1993), *A Course in Computational Algebraic Number Theory*, Springer, §2.4.
- Kaczynski, T., Mischaikow, K. and Mrozek, M. (2004), *Computational Homology*, Springer, ch. 3–4.
- Munkres, J. R. (1984), *Elements of Algebraic Topology*, Addison-Wesley, §11.
- Dumas, J.-G., Saunders, B. D. and Villard, G. (2001), On efficient sparse integer matrix Smith normal form computations, *J. Symb. Comput.* 32, 71–99.
- Lyndon, R. C. and Schupp, P. E. (1977), *Combinatorial Group Theory*, Springer.
- Mednykh, A. D. (1978), Determination of the number of nonequivalent coverings over a compact Riemann surface, *Soviet Math. Dokl.* 19, 318–320.
- James, G. and Liebeck, M. (2001), *Representations and Characters of Groups*, 2nd ed., Cambridge University Press.
- Dixon, J. D. (1967), High speed computation of group characters, *Numer. Math.* 10, 446–450.
- Schneider, G. J. A. (1990), Dixon's character table algorithm revisited, *J. Symbolic Comput.* 9, 601–606.
- Isaacs, I. M. (1976), *Character Theory of Finite Groups*, Academic Press, ch. 3 and 4.
- Serre, J.-P. (1977), *Linear Representations of Finite Groups*, Springer, §2.6, ch. 6 and §13.1.
- Okounkov, A. and Vershik, A. (1996), A new approach to representation theory of symmetric groups, *Selecta Math. (N.S.)* 2, 581–605.
- Sagan, B. E. (2001), *The Symmetric Group*, 2nd ed., Springer, §3.10 and §4.10.
- Frame, J. S., Robinson, G. de B. and Thrall, R. M. (1954), The hook graphs of the symmetric group, *Canad. J. Math.* 6, 316–324.
- Diaconis, P. (1988), *Group Representations in Probability and Statistics*, Institute of Mathematical Statistics, ch. 2.
- Sylvester, J. J. (1867), Thoughts on inverse orthogonal matrices, simultaneous sign successions, and tessellated pavements in two or more colours, *Phil. Mag.* 34.

## 7. Open Questions

1. **Large residues.** The dense phase is cubic; complexes whose reduction leaves thousands of cells would need modular Smith forms (Dumas, Saunders and Villard 2001).
2. **Larger groups.** The character table is computed from a multiplication table, so its |G|² entries must fit in memory, and every class matrix is formed in full. Groups of permutations by Schreier–Sims, class matrices formed from the elements column by column, and the Galois action used to split several eigenspaces at once would reach much larger groups. The formula of Frobenius and Mednykh and the gauge theories of finite groups can now use the computed tables.
3. **Automatic groups** with multiplier automata and certificates of the fellow traveller property.
4. **Representations beyond S_n.** Characters give the central idempotents of any group, but primitive (non-central) idempotents and explicit matrices need the representations themselves, and over ℚ their Schur indices as well; constructing them from the characters, or by induction from subgroups, is open.
5. **Fast Fourier transforms on S_n.** The transform here costs O((n!)²); transforms adapted to the chain S_1 ⊂ S_2 ⊂ ⋯ ⊂ S_n, for which the seminormal basis is made, would reduce it to a small power of n times n!.
