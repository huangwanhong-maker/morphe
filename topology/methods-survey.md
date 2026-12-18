# Computational topology, geometry and Morse theory

This audit follows the headers and executable checks. Some early planning tables still list cup products, discrete Morse theory and cubical grids as future work. Implementations for those three topics were already present. The additions here address filtration-preserving certificates and higher cohomology operations.

## What the infrastructure already computes

| Layer | Existing capabilities | Boundary of the implementation |
|---|---|---|
| [morphe algebra](../algebra/include/morphe/algebra/chain_complex.hpp) | Sparse integer chains, unit cancellations, Smith normal form, free and torsion generators, universal coefficient groups | Unfiltered reduction may pair cells across distinct stages |
| [Cellular topology](include/morphe/topology/cw_complex.hpp) and [regular complexes](include/morphe/topology/regular_complex.hpp) | Attaching words, cellular boundaries, cubical grids through three dimensions, orientations, links, surfaces and low-dimensional manifold tests | Higher incidences alone do not specify attaching maps or a cup product |
| [Simplicial topology](include/morphe/topology/simplicial.hpp) | Ordered simplices, links, stars, subdivision, cones, suspension, conversion to CW cells | Explicit face storage grows exponentially in the size of a facet |
| [Discrete gradients](include/morphe/topology/discrete_morse.hpp) | Vertex lower stars, matched pairs, signed alternating paths and integral Morse boundaries | Listing paths can grow rapidly. A reciprocal pair of indices also needs an incidence check |
| [Persistence](include/morphe/topology/persistence.hpp) and [cycles](include/morphe/topology/cycles.hpp) | CW interval endpoints over F₂, static cycle bases and support | Static cycles need not match persistent creators |
| [Cohomology](include/morphe/topology/cohomology.hpp), [sheaves](include/morphe/topology/sheaf.hpp) and [path homology](include/morphe/topology/path_homology.hpp) | Alexander–Whitney cup, cap, prime-field cocycles, rational sheaf cohomology and directed path complexes | The ordinary cohomology ring misses some attaching information |
| [physis computational geometry](../../physis/computational_geometry/README.md) | Metric point data, spherical Delaunay triangulation and planar and surface constructions | An embedding or metric must be supplied for physical distances |
| [physis discretisation](../../physis/discretisation/README.md) | Geometric cochains, Hodge stars, Hodge Laplacians, sheaf operators and network laws | Inner products and harmonic representatives depend on geometric choices |
| [physis geometry](../../physis/geometry/README.md) | Chart metrics, connection, full metric curvature, geodesics and transport | Smooth tensors and the combinatorics of a chosen sampling complex answer different questions |

## Which methods suit which questions?

### 1. Choose a model of the space

For an existing mesh, retain its incidences and distinguish interior and boundary cells. A cubical complex avoids a triangulation choice for grid data. For point samples, a Čech complex records common intersections of metric balls. A Vietoris–Rips complex fills every clique of its threshold graph. It is often simpler to construct and can have more high-dimensional simplices. Do not equate a three-edge clique with a nonempty triple intersection of balls. In Euclidean settings, [alpha shapes](https://arxiv.org/abs/math/9410208) use Delaunay geometry to reduce the search. General alpha filtrations still need a geometric backend.

The new [weighted flag builder](include/morphe/topology/flag_filtration.hpp) accepts an explicit graph with integer grades. Grade an edge by the rank of its length to obtain Rips order. Keep the original scale for later physical interpretation. For exact squared distances one can use the squared values directly. This preserves the ordering and ties while changing interval lengths. A cutoff omits future edges, and a dimension limit omits future fillings. An essential class is essential only for the supplied filtration.

### 2. Understand topology across levels

Classical [smooth Morse theory](https://encyclopediaofmath.org/wiki/Morse_theory) relates a nondegenerate critical point to attachment of a handle whose index counts negative Hessian directions. Stable and unstable manifolds of a suitably transverse gradient flow give more geometric information than the counts alone. [Piecewise-linear Morse–Smale complexes](https://pub.ista.ac.at/~edels/Papers/2003-05-MorseSmaleComplexes2D.pdf) organize basins and separatrices on triangulated surfaces. They are useful for questions such as which peak drains to which saddle.

[Forman's discrete theory](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/forman5.pdf) uses a matching of incident cells without closed gradient paths. Critical cells generate a smaller chain complex. Exactness of the resulting homology and optimality of the matching are separate issues. At large scales, greedily finding many eliminable pairs is usually a more practical goal than minimizing their complement. A lower-star filtration assigns each simplex the largest scalar value on its vertices. Plateaus are genuine ties. A deterministic order inside a plateau may affect certificates, so report only positive-length intervals when timing is known only by level.

For a single space, unit pivots preserve integral homology. For a nested family, preserve the chain maps at every level as in [Mischaikow and Nanda](https://doi.org/10.1007/s00454-013-9529-6). [Wave 1](filtered_morse.md) computes a filtered integer contraction and permits direct checks on every generator. This handles nonunit reduced coefficients such as the factor two on the projective plane. It does not infer smooth critical points or sample trajectories of a gradient flow.

### 3. Track classes, representatives and robustness

[Field persistence](https://doi.org/10.1007/s00454-004-1146-y) decomposes a finite one-parameter system into interval summands. The coefficient field matters. An ordinary barcode alone gives neither an explicit cycle nor its physical localization. Wave 1 supplies a cycle at birth, a dual that detects its nontriviality while alive, and a filling at finite death. Representatives are algebraic, with no shortest-support guarantee. For larger inputs consider [compressed cohomology annotations](https://arxiv.org/abs/1304.6813) or [implicit Rips cofacets](https://arxiv.org/abs/1908.02518).

[Diagram stability](https://pub.ista.ac.at/~edels/Papers/2007-J-01-StabilityPersistenceDiagrams.pdf) bounds changes in a tame scalar filtration under bounded function perturbations. Stability concerns interval data under stated assumptions. It does not imply that a particular representative will stay on the same edges. The [2025 harmonic-chain barcode](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.SoCG.2025.58) studies persistence of harmonic representatives. [Minimum homological cuts](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.SoCG.2026.87) address a complementary robustness question about changes to the supporting complex.

For circular observations, begin with the [persistent circular coordinates](https://doi.org/10.1007/s00454-011-9344-x) of de Silva, Morozov and Vejdemo-Johansson. [Lifting criteria](https://arxiv.org/abs/2509.16102) distinguish classes that admit integer representatives from torsion obstructions. [Toroidal coordinates](https://arxiv.org/abs/2212.07201) use integral basis changes to reduce correlation. [Interpretable circular coordinates](https://arxiv.org/abs/2607.08230) compare candidate physical observables with persistent classes. The [exact degree-one tools](circular.md) recover representatives at a chosen scale, certify the integral lift or its failure, and smooth or reduce the chosen coordinates. A smooth winding may still traverse an observed cycle at highly variable speed.

### 4. Ask what multiplication and operations detect

The cohomology ring tests products of classes. A torus and a wedge of two circles with a two-sphere have the same field Betti numbers, yet the torus has a nonzero product of degree-one classes. [Persistent cup-length](https://arxiv.org/abs/2107.01553) tracks product structure across levels. Ordinary multiplication can vanish for dimensional reasons. [Higher cup-i operations](https://arxiv.org/abs/2105.08025) produce stable Steenrod squares over F₂. [Wave 2](steenrod.md) computes the rank invariant and intervals of the images on absolute sublevels, following the viewpoint of [persistence Steenrod modules](https://doi.org/10.1007/s41468-022-00093-7). A suspended complex projective plane versus a wedge of spheres is the test case. It matters that the cup-i formula is evaluated on ordered simplices. The sparse Morse boundary matrix by itself lacks a chosen diagonal approximation.

The [prime-field operations guide](operations.md) gives three further tests. First track the span of products across maps. A product alive on each adjacent interval can still fail to survive the whole range. Refine the factors by degree using [Dey and Rathod's partition modules](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.SoCG.2024.50) when equal cup-lengths and power ranks conceal different multiplication. Next examine coefficient lifts to detect torsion even when all products vanish. Finally, when two consecutive products are zero, compute their primitives and the entire triple Massey coset. Across ordered maps the quotient by indeterminacy records whether a marked triple excludes zero. A stage at which a consecutive product becomes nonzero ends the domain of that question.

### 5. Extend the indexing or coefficients when the data demand it

| Situation | Method and recent work | Status here |
|---|---|---|
| Cells both appear and disappear | Zigzag persistence, including [2026 work on representative computation](https://doi.org/10.1007/s00453-026-01386-4) | [Explicit interval representatives](zigzag.md) from arbitrary simplicial maps in both directions, with union or intersection bridges |
| Scale and density vary independently | Multigraded presentations, rank invariants, and [2025 decomposition methods](https://arxiv.org/abs/2504.08119) | [Finite-grid implementation](zigzag.md#two-parameters) with ranks, signed rectangles, bigraded Betti numbers and walk restrictions |
| Coefficient spaces depend on cells | Cellular sheaves and cosheaves. A [2026 preprint on filtered cosheaf homology](https://arxiv.org/abs/2610.20376) develops a discrete Morse approach | Static sheaf support exists. The new certificates use constant coefficients |
| Orientation matters but observations are directed | Directed path homology, cellular cochains and sheaf restrictions | The flag builder accepts undirected edges. Converting a directed graph to it would discard orientation data |

This separation suggests practical follow-up checks. Verify a geometric filtration against a reference implementation on degenerate and tied point sets. The [snapshot checks](tests/check_zigzag_homology.cpp) compare zigzag maps when a face is deleted and reinserted. For filtered sheaves, test that each cancellable incidence is an isomorphism of the relevant coefficient spaces before extending a contraction. None of these extra checks is implied by agreement of final Betti numbers.
