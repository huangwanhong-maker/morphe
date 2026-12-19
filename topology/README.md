# topology: Complexes and Their Invariants

*Status is draft.* The module covers CW and simplicial complexes, homology, cohomology, fundamental groups, surfaces, manifolds, collapses, dual 2-complexes, coloured graphs, Atkin's Q-analysis and worldline complexes. Cellular persistence and cycle support use ℤ/2. [Cup products and higher operations](operations.md) work over prime fields, including persistence of product spans, degree partitions, Bockstein images and a marked Massey triple. Simplicial sets and the recognition of 3-manifolds and knots remain open ([decision 0004](../development/decisions/0004-the-first-slice-cell-complexes.md), §2.2).

[Cubical filtrations and bottleneck distance](cubical.md) distinguish vertex and closed-cell samples, support missing entries and periodic axes, and certify the distance by a matching and an obstruction. [Filtered Morse contractions](filtered_morse.md) return generators and fillings on the original complex. [Steenrod operations](steenrod.md) resolve additional structure on cohomology. [Zigzag and grid persistence](zigzag.md) handle changing simplicial complexes and two simultaneous thresholds over F₂. See the [comparison of methods](methods-survey.md).

[Decomposing two-parameter persistence](grid.md) computes natural transformations, generalized ranks and genuine indecomposable factors on finite binary grids. A network example gives a checkable obstruction to interval decomposability.

[Integral loops and circular coordinates](circular.md) connect persistent degree-one classes over prime fields to integer representatives, torsion certificates, weighted harmonic maps and two-coordinate reduction. The guide includes an independent [seasonal observation check](circular.md#historical-observation-check) using historical Mauna Loa CO₂ lag pairs.

[Integral persistence and spectral sequences](integral_persistence.md) track torsion, transport cycles and certify a free interval basis or an obstruction. They compare successive pages and the stable filtration quotients, including examples with a nonsplit extension and a Möbius strip.

[Persistent sheaf Laplacians](persistent_sheaf.md) track compatible measurements and cohomology over a tower of restrictions. The examples certify interval representatives, spectral bounds, minimum-energy extensions and the effect of adding a sensor reading using exact rational arithmetic.

## 1. Purpose

Spaces built from cells, and what can be computed of them exactly. The 2-complex is the first object: it carries the fundamental group and the first homology groups; its 2-cells are where the curvature of a lattice gauge field is read; and the Feynman graphs of group field theory are 2-complexes, the dual 2-skeletons of the pseudomanifolds they encode. physis builds its gauge fields, spin foams and discrete spacetimes on these complexes.

## 2. Concepts

- **A CW complex, combinatorially.** Each 1-cell has a tail and a head; each 2-cell a base vertex and an attaching word, a closed edge path; each higher cell its cellular boundary as integer incidences (Hatcher 2002, §2.2). Up to homotopy in dimension 2, and for homology in every dimension, this is all that matters. The cellular chain complex is read from it, and `validate` checks that the words close and that ∂∂ = 0.
- **Simplicial complexes**, given by facets and holding every face, oriented by vertex order; links, stars, skeleta, the barycentric subdivision, joins, cones and suspensions (Spanier 1966; Rourke and Sanderson 1972). Each is also a CW complex, a triangle attached by [v₀v₁][v₁v₂][v₀v₂]⁻¹.
- **Constructions.** Polygons glued by words ("abAB" the torus, "aa" the projective plane, "abAb" the Klein bottle, "aaA" the dunce hat), with corners identified by union-find; spheres, real and complex projective spaces and lens spaces by their minimal cell structures; presentation complexes; products of CW complexes by the Leibniz rule, the 2-cells keeping attaching words, and with them lattice tori of any dimension; the standard small triangulations.
- **The fundamental group** on the edges outside a spanning tree of the 1-skeleton, with a relator from each 2-cell and a loop at the base for each generator (Hatcher, Proposition 1.26); its simplification and abelianisation by morphe `algebra`.
- **Surfaces** are recognised exactly (every edge on two sides or one, every vertex link a circle or an arc) and classified by orientability, Euler characteristic and boundary circles (Massey 1991, ch. 1), with a consistent orientation of the 2-cells when one exists.
- **Manifolds** among simplicial complexes: pseudomanifolds, and combinatorial manifolds by their vertex links, exactly in dimension at most 3, by homology above.
- **Collapses** of 2-complexes: free edges of 2-cells and free vertices of edges (Whitehead 1939). In dimension 2 the greedy order decides collapsibility; the dunce hat is contractible and not collapsible (Zeeman 1964).
- **The dual 2-complex** of a triangulated pseudomanifold: a vertex per top simplex, an edge per interior facet, a 2-cell per cycle around a codimension-2 simplex: the 2-complex of spin foams and lattice gauge theory on a triangulation (Reisenberger and Rovelli 1997; Oriti 2001).
- **Cycles over ℤ/2.** The k-cycles of a complex modulo 2, Z_k(X; ℤ/2) = ker ∂_k, with a basis by elimination over GF(2) and the support of the space: the cells that lie in some cycle. In dimension 2 they are the spin foams of a ℤ₂ gauge theory on X, which exist on non-orientable surfaces too (Reisenberger and Rovelli 1997; physis `gauge`).
- **The worldline complex.** A record of encounters (events in time, the participants present at each, pairs with the events at which they meet) makes a 2-complex with no further choice. Its vertices are the events, its edges each participant's segments between consecutive events, and its 2-cells the lenses, each pair between consecutive meetings, attached along a[p, q] · b[p, q]⁻¹. Its refinement opens each event into its presences, with a rung for each pair meeting there and a triangle for each three pairs that join three participants. It is the construction of the infrastructure's history complex and of its economics domain's spacetime of transactions.
- **Spins on the worldline complex** ([decision 0023](../development/decisions/0023-spins-on-a-worldline-complex.md)). A record closed at a moment, where everyone meets once more, has a lens for each meeting, so a label for each meeting labels the faces. A spin is a set of atoms, an element of ℤ₂^N. The boundary of a labelling on a segment is the ⊕ of the spins of the lenses along it. Cut just after an event, the complex gives a network: the participants alive, the lenses spanning the cut with their spins, and at each participant a defect, the ⊕ of its links, equal to the boundary on its segment. Coarsening the code by a partial map commutes with both.
- **Q-analysis.** A relation between two finite sets, read row by row, is a family of simplices (Dowker 1952). Two are q-near when they share at least q + 1 vertices, and q-connected through a chain of q-near ones; the numbers Q_q of q-connected components among the simplices of dimension at least q form the structure vector of the family (Atkin 1974, ch. 3).
- **Coloured graphs**, (D+1)-regular and properly edge-coloured, encode D-dimensional pseudomanifolds (Pezzana 1974; Ferri, Gagliardi and Grasselli 1986): k-cells are the components of the subgraphs on D − k colours. They are the Feynman graphs of coloured tensor models and group field theories (Gurau 2011); their jackets, degree and melonic family govern the large-N expansion (Bonzom, Gurau, Riello and Rivasseau 2011).

## 3. Content

| Header | Content |
|---|---|
| `cw_complex.hpp` | `Face{base, boundary}`, `Path` of `Step`; `CWComplex{name, vertices, edges, faces, higher, edge_names}` with `dimension`, `cells`, `counts`, `euler_characteristic`, `walk`, `one_skeleton`, `chain_complex`, `validate` |
| `simplicial.hpp` | `SimplicialComplex::from_facets`, `find`, `facets`, `is_pure`, `cofaces`, `chain_complex`, `cw`, `link`, `star`, `skeleton`; `renumbered`, `barycentric_subdivision`, `join`, `cone`, `suspension` |
| `constructions.hpp` | `parse_polygons`, `polygon_complex`; `orientable_surface`, `nonorientable_surface`, `klein_bottle`, `dunce_hat`, `sphere`, `real_projective_space`, `complex_projective_space`, `lens_space`, `presentation_complex`, `circle`, `interval`, `product`, `torus_lattice`; `simplex`, `simplex_boundary`, `torus_7`, `projective_plane_6`, `octahedron` |
| `invariants.hpp` | `homology`, `betti`; `fundamental_group(X, base)` → `FundamentalGroup{presentation, generator_edges, loops, simplified, simplified_loops, abelianisation}` |
| `cycles.hpp` | `cycles_mod2(X, k)` → `Cycles{dimension, basis, support}` |
| `q_analysis.hpp` | `q_analysis(family)` → the structure vector Q |
| `worldlines.hpp` | `Encounters{participants, present, pairs}`; `worldline_complex(R)` → `WorldlineComplex{cw, worldline, segments, segments_of, lenses, lenses_of, path}`; `refined_worldlines(R, W)` → `RefinedWorldlines{cw, presences, presence_of, temporal, rung_edge, rung_of_edge, triangles}` |
| `spins.hpp` | `Spin` (a sorted set of atoms, ℤ₂^N); `spin_sum`, `is_spin`, `character`, `pushforward`; `closed(R)`, `opened(W, pair, k)`, `jump`; `boundary(R, W, spins, N)`, `is_cycle`; `cut(R, W, spins, N, after)` → `SpinNetwork{after, nodes{participant, segment, defect}, links{lens, a, b, spin}, admissible()}` ([decision 0023](../development/decisions/0023-spins-on-a-worldline-complex.md)) |
| `persistence.hpp` | `Filtration{vertex, edge, face, higher}` (a stage for each cell, faces no later than cofaces); `persistent_homology(X, F, zero_length)` → `PersistenceDiagram{intervals}`, each `PersistenceInterval{dimension, birth, creator, death, killer}`, and `betti(dim, stage)`: the standard reduction of the boundary matrix over ℤ/2 in the order of the filtration (Edelsbrunner, Letscher and Zomorodian 2002; Zomorodian and Carlsson 2005; Edelsbrunner and Harer 2010, §VII.1) |
| [`cohomology_operations.hpp`](include/morphe/topology/cohomology_operations.hpp) | `operations::Ring` contracts cochains over a prime field. `lift_obstruction`, `bockstein` and `triple_massey` return representatives, primitives and indeterminacy where applicable. |
| [`presentation_space.hpp`](include/morphe/topology/presentation_space.hpp) | `operations::presentation_space` gives a simplicial presentation two-complex with oriented generator loops, relator discs and dual cochains. |
| [`cup_persistence.hpp`](include/morphe/topology/cup_persistence.hpp) | Signed `operations::Pullback`, `cup_profile`, `partition_profile`, and `massey_profile` for finite forward diagrams |
| [`zigzag.hpp`](include/morphe/topology/zigzag.hpp) | `zigzag::decompose` computes interval representatives for arbitrary finite paths over F₂. `verify` checks the decomposition, and `rank_invariant` and `invert` give an independent multiplicity calculation. |
| [`zigzag_homology.hpp`](include/morphe/topology/zigzag_homology.hpp) | `zigzag::Homology`, induced simplicial maps, changing snapshots with stable vertex labels, union or intersection bridges and lifted cycles |
| [`bifiltration.hpp`](include/morphe/topology/bifiltration.hpp) | `zigzag::bifiltration`, commuting grids, arbitrary comparable walks, signed rank rectangles and bigraded Betti numbers |
| [`persistent_one.hpp`](include/morphe/topology/persistent_one.hpp) | `circular::persistence` gives sparse representatives and a triangular certificate for prime-field degree-one intervals. `at` recovers the cocycle and index maps at a chosen grade. |
| [`integral_one.hpp`](include/morphe/topology/integral_one.hpp) | `circular::integral_basis` returns cycles, duals and torsion fillings. `integer_lift` produces either a congruent integral cocycle or a modular witness. `periods`, `content` and `primitive` measure and reduce winding. |
| [`circle_coordinates.hpp`](include/morphe/topology/circle_coordinates.hpp) | `circular::smooth` minimizes weighted energy over rational potentials. `verify_circle` checks divergence and pinning, `winding` pairs with closed walks and `interpolate` extends over simplices. |
| [`torus_coordinates.hpp`](include/morphe/topology/torus_coordinates.hpp) | `circular::reduce_pair` and `verify_pair` for two harmonic axes, a unimodular basis change and the index in their primitive closure |
| `surfaces.hpp` | `classify_surface(X)` → `SurfaceType{surface, closed, orientable, euler, genus, crosscaps, boundary_components, name, normal_form, reason, orientation}` |
| `manifolds.hpp` | `manifold_type(K)` → `ManifoldType{dimension, pure, pseudomanifold, manifold, exact, closed, reason}` |
| `collapse.hpp` | `collapse(X)` → `Collapse{attempted, collapsible, steps, moves, remaining, …}` |
| `dual.hpp` | `dual_two_complex(K)` → `DualTwoComplex{complex, vertex_simplex, edge_simplex, face_simplex}` |
| `coloured_graph.hpp` | `ColouredGraph{colours, p, sigma}` with `components`, `faces`, `face_count`, `bubbles`, `jacket_genera`, `degree`, `two_complex`, `dual_complex`; `elementary_melon`, `insert_melon`, `random_coloured_graph` |
| `bubbles.hpp` | bubbles, the interactions of invariant theories as bipartite r-coloured graphs: (φ̄φ)^k, (φ̄·φ)^k, tr(MM†)^k, the quadratic bubble, quartic melons, the wheel K₃,₃, the necklace; their automorphism groups; the gluing of bubbles by a propagator matching into (r+1)-coloured Feynman graphs (physis decision 0006) |

## 4. Checks

[Integral loop and phase checks](circular.md#reproduction) compare 1,800 field ranks against direct cycle and boundary dimensions, verify the obstruction missed by the first Bockstein on an order-nine Moore space, test gauge invariance and enumerate short torus bases. The optional offline check compares the phase with an independent geometric winding and a SymPy rational solve.

[Cohomology operations checks](operations.md#reproduction) compare exact contraction identities, Moore spaces of orders three and nine, Sq¹ on a suspension, degree partitions on wedges and persistent products under collapsing maps. An independent unitriangular calculation checks signed triple evaluations and all five members of a nontrivial affine coset.

[Zigzag and grid checks](zigzag.md#costs-related-methods-and-reproduction) include independent limit and colimit enumeration, direct-sum certificates, disappearing and returning cycles, scalar CW comparisons, and two grids with equal ranks and different relations.

`tests/check_topology.cpp`: the homology and classification of eleven complexes given by words (sphere, torus, genus 2, projective plane, Klein bottle, three crosscaps, Möbius band, annulus, disc, two tori on a common circle, two disjoint tori); π₁ of the torus with its loops; the H₂ generator of a lattice torus is its fundamental class Σ o_f f for the orientation found; ℝP⁵, ℂP³, S⁴ and L(5, q) with its π₁; ℝP² × S¹ against Künneth; lattice 3- and 4-tori (Betti numbers 1, 4, 6, 4, 1) and a 32 × 32 torus with its generators; the presentation complex of the (2, 3, 5) triangle group, whose π₁ has 121 homomorphisms into A₅; the 7-vertex torus, the 6-vertex projective plane, a barycentric subdivision, ∂Δ⁴ and a suspension recognised as 3-manifolds, a cone as a ball, two spheres on a point as a pseudomanifold only; collapses (a grid square and a disc collapse, the dunce hat and the torus do not); the dual 2-complexes of ∂Δ⁴ and of the 7-vertex torus; coloured graphs: the melon and melonic insertions encode S³, Gurau's face formula on random graphs, the surfaces of 3-coloured graphs have genus equal to their degree, and rooted melonic 4-coloured graphs are counted by the Fuss–Catalan numbers 1, 4, 22, 140.

`tests/check_worldlines.cpp` (12 checks): three participants meeting pairwise at two events make the theta-sphere (Betti 1 0 1) and a refined prism, also a sphere; a circle of encounters met once each is a graph with one loop; paths run along worldlines in time and not against it; on sixty random records both complexes are valid, with the cells the construction makes and words of the right lengths; faulty records are refused.

`tests/check_spins.cpp` (17 checks): ℤ₂^N's group and character laws; the theta closed at its moment, a 2-cycle when labelled alike and a defect at exactly the two participants of a relabelled lens; on 120 random records Propositions 1 to 3, the boundary by differences against the boundary along each word, cycles exactly when every network is admissible, jumps that telescope; faults refused.

`tests/check_cycles.cpp` (16 checks): on the torus, the surface of genus 2, the projective plane, the Klein bottle and a 4 × 3 lattice torus, one 2-cycle over ℤ/2, the whole surface, whose basis is closed modulo 2 and whose number is the Betti number over ℤ/2 of persistence; a disc beside a torus outside every 2-cycle; the 1-cycles of a graph, E − V + c of them; the Q-vectors of two families worked by hand, unchanged by relabelling, with Q_0 the number of components of the complex they generate.

## 5. Dependencies

morphe `algebra` (and through it `arithmetic`) and `combinatorics`.

## 6. References

- Hatcher, A. (2002), *Algebraic Topology*, Cambridge University Press.
- Massey, W. S. (1991), *A Basic Course in Algebraic Topology*, Springer.
- Spanier, E. H. (1966), *Algebraic Topology*, McGraw-Hill.
- Munkres, J. R. (1984), *Elements of Algebraic Topology*, Addison-Wesley.
- Rourke, C. P. and Sanderson, B. J. (1972), *Introduction to Piecewise-Linear Topology*, Springer.
- Whitehead, J. H. C. (1939), Simplicial spaces, nuclei and m-groups, *Proc. London Math. Soc.* 45, 243–327.
- Zeeman, E. C. (1964), On the dunce hat, *Topology* 2, 341–358.
- Cohen, M. M. (1973), *A Course in Simple-Homotopy Theory*, Springer.
- Gallier, J. and Xu, D. (2013), *A Guide to the Classification Theorem for Compact Surfaces*, Springer.
- Pezzana, M. (1974), Sulla struttura topologica delle varietà compatte, *Atti Sem. Mat. Fis. Univ. Modena* 23, 269–277.
- Ferri, M., Gagliardi, C. and Grasselli, L. (1986), A graph-theoretical representation of PL-manifolds, *Aequationes Math.* 31, 121–141.
- Gurau, R. (2011), The 1/N expansion of colored tensor models, *Ann. Henri Poincaré* 12, 829–847.
- Bonzom, V., Gurau, R., Riello, A. and Rivasseau, V. (2011), Critical behavior of colored tensor models in the large N limit, *Nucl. Phys. B* 853, 174–195.
- Reisenberger, M. and Rovelli, C. (1997), "Sum over surfaces" form of loop quantum gravity, *Phys. Rev. D* 56, 3490–3508.
- Oriti, D. (2001), Spacetime geometry from algebra: spin foam models for non-perturbative quantum gravity, *Rep. Prog. Phys.* 64, 1489–1544.
- Dowker, C. H. (1952), Homology groups of relations, *Ann. of Math.* 56, 84–95.
- Atkin, R. H. (1974), *Mathematical Structure in Human Affairs*, Heinemann, ch. 3.

## 7. Open Questions

1. **Higher defining systems** beyond triples, including coherent transfer of cochain operations across diagrams.
2. **Collapses in dimension 3 and above**, including the search for optimal discrete Morse matchings on regular complexes.
3. **Recognition of the 3-sphere** (Rubinstein and Thompson), to make manifold recognition exact in dimension 4.
4. **Non-orientable coloured graphs** (non-bipartite), and the coloured graphs of a given manifold (crystallisations of minimal size).
5. **Products and joins of simplicial complexes, and quotients by free actions,** which physis's `quantum_gravity` checks now build for themselves (staircase products ∂Δ³ × Cₙ for S² × S¹, joins of cycles and their quotients for lens spaces); and a test that a coloured graph encodes a manifold (all its bubbles spheres).
