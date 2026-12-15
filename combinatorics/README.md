# combinatorics: Graphs and Combinatorial Structures

*Status: draft (2026-10-24): multigraphs, spanning forests, paths and distances; canonical forms and automorphism groups of labelled multigraphs; longest and heaviest increasing subsequences.* Enumeration and generating functions, designs, graphs and hypergraphs as C-sets, flows, matchings, colourings, isomorphism with pruning by automorphisms, matroids, exact combinatorial optimisation and the enumeration of Feynman graphs with their automorphisms are planned ([decision 0003](../development/decisions/0003-logic-and-combinatorics.md), [decision 0004](../development/decisions/0004-the-first-slice-cell-complexes.md)).

## 1. Purpose

Combinatorial structures and their algorithms. The first is the graph, as the 1-skeleton of a complex: its components and spanning forests, through which the fundamental group of a complex is presented.

## 2. Concepts

- **A multigraph** has vertices and edges (tail, head), loops and parallel edges allowed: the plain C-set over the schema E ⇉ V ([idea of 2026-10-21](../development/ideas/2026-10-21-c-sets-as-common-data-model.md)), held as arrays until a second schema calls for the generic form.
- **A spanning forest**, grown breadth first in O(n + m), has one tree per component and n − c edges; the path between two vertices of a tree is read as signed edges, which is how a loop of a complex is written (Hatcher 2002, §1.A).
- **A canonical form** of a multigraph with labelled vertices and edges is an encoding equal for two graphs exactly when they are isomorphic. Colour refinement (Weisfeiler and Leman 1968) partitions the vertices by label and then, repeatedly, by the multiset of (edge label, neighbour's colour) until the partition is stable. Every isomorphism respects that partition, so only the orderings within its cells are tried: the least encoding over them is the form, and the number that attain it is the order of the automorphism group (individualisation by refinement in its simplest form; McKay and Piperno 2014, §2). The search is exact and exponential only in the cells that refinement cannot split. Beyond a limit, the stable partition's encoding is returned, marked inexact: isomorphic graphs share it, and non-isomorphic ones rarely do.

## 3. Content

| Header | Content |
|---|---|
| `graph.hpp` | `Multigraph{vertices, edges}` with `incidence`; `Step{edge, sign}`; `spanning_forest(G, first)` → `SpanningForest` with `path(u, v, G)`, `components`; `distances(G, source)` |
| `blocks.hpp` | `blocks(G)` → `Blocks{cut, bridge, blocks, block_of}`: cut vertices, bridges and blocks of a multigraph read as undirected, by Hopcroft and Tarjan's lowpoints (decision 0020) |
| `eulerian.hpp` | Directed multigraphs: `degrees`, `edges_connected`, `eulerian_status` → `EulerianStatus{kind, start, end}`; `eulerian_circuit(G, first)` and `eulerian_trail(G)` by Hierholzer (1873); `for_each_eulerian_circuit`; `laplacian`, `count_arborescences(G, root)` by the matrix-tree theorem (Tutte 1948); `suppress_transit_vertices`; `count_eulerian_circuits` by the BEST theorem (van Aardenne-Ehrenfest and de Bruijn 1951; Smith and Tutte 1941) and `count_eulerian_trails`, exactly |
| `canonical.hpp` | `LabelledGraph{vertex, edges}`; `canonical_form(G, limit)` → `CanonicalForm{code, automorphisms, exact, order}` |
| `labelling.hpp` | `canonical_labelling(G, limit)` → `CanonicalForm`: individualisation and refinement in full, for graphs whose cells are large (rings); isomorphic graphs have one code, the leaves that attain it count the automorphisms; inexact past `limit` leaves (decision 0024) |
| `elimination.hpp` | Orders of elimination and the tree decompositions they are (decision 0024): `eliminate(n, edges, rank, connected)` → `Elimination{order, higher, fill, width, attached}`, greedy (no cut vertex of what remains, least filled degree, next to the last, least rank); `eliminate_within(n, edges, k, …)` → `Search{decided, found, elimination}`, the first such order of width at most k, by search; `elimination_width(n, edges, order)`; `treewidth(n, edges)`, exact to 24 vertices |
| `increasing.hpp` | `heaviest_increasing_subsequence(v, w)` and `longest_increasing_subsequence(v)`, strictly increasing, in O(n log n) by a Fenwick tree of prefix maxima (Fredman 1975; Jacobson and Vo 1992); `heaviest_chain(x, y, w)`, chains of points strictly increasing in both coordinates; ties broken by least index, so the answer is a function of the input. The genomics domain chains the maximal unique matches of two genomes with it |
| `acyclic.hpp` | Relations as arcs (decision 0015): `topological_order(n, arcs)` → `Ordering{acyclic, order, cycle}`; `down`, `up` and `reach` → the elements reached with their least number of arcs, to a bound; `reachability`, `comparable`; `reduction`, the covering relation; `quotient(n, arcs, cls, classes)` → the arcs between classes with their numbers. Rules with several premises: `closure(n, rules, givens, withheld)` by forward chaining, and `rests_on(n, rules, givens, c)` |
| `concepts.hpp` | Formal contexts (decision 0018): `Context{objects, attributes, incidence}`; `common_attributes`, `common_objects`, `closure`; `concepts(c)` → every `FormalConcept{extent, intent}` by NextClosure in lectic order; `lattice(c)` → `ConceptLattice{concepts, covers, top, bottom}`; `stem_base(c)` → the canonical basis of `Implication{premise, conclusion}`; `closure_under(implications, s, m)`, `holds(c, implication)` |
| `flows.hpp` | Flows in networks (decision 0019): `FlowArc{from, to, capacity, cost}`; `max_flow(n, arcs, s, t)` → `MaxFlow{value, flow, source_side, cut, cut_capacity}` by Dinic's algorithm, the least cut its certificate; `min_cost_flow(n, arcs, s, t, amount, price)` → `MinCostFlow{value, cost, flow, potential, path_costs, path_amounts}` by successive shortest paths with potentials, a unit shipped only while its path costs less than the price; `decompose(n, arcs, flow, s, t)` → `FlowPath{arcs, amount}`; `TimedArc{from, to, transit, capacity}`, `TimedSupply{vertex, amount, release}`, `TimedSink{vertex, capacity}`, `flow_over_time(n, arcs, supplies, sinks, horizon, storage)` → `OverTime{safe, quickest, absorbed, flow, waiting}`, the most that can reach a sink by every step on one time-expanded network |

## 4. Checks

`tests/check_flows.cpp` (13 checks): the network of Cormen et al.'s Figure 26.1 (23); on 300 random networks the greatest flow equal to the least of every cut, listed; bounds and conservation; Menger on a grid and on K_8; on 100 random assignments the cheapest flow equal to the least over every permutation, its potentials a certificate; a flow as paths; flows over time on one arc (by step T, (T − τ + 1) u; everyone by τ + ⌈A/u⌉ − 1), a late release, capacitated sinks; on 60 random networks the time-expanded value at every horizon equal to Ford and Fulkerson's temporally repeated flow; refusals.

`tests/check_combinatorics.cpp`: on 200 random multigraphs, n − c tree edges and forest paths that are walks between their ends; distances around a hexagon.

`tests/check_canonical.cpp` (15 checks): automorphism groups known by hand: the cycles C_3 to C_8 (2n), K_4 (24), the star K_{1,3} (6), the Petersen graph (120, where refinement splits nothing); labels and a doubled edge breaking symmetry; forty random relabellings of the Petersen graph sharing its code; the hexagon and two triangles, alike to colour refinement, told apart.

`tests/check_eulerian.cpp` (14 checks): the matrix-tree theorem against Cayley's n^{n−2}, the complete bipartite m^{n−1} n^{m−1} and arborescences enumerated one by one on random multigraphs with loops and parallel edges; Hierholzer's circuits and trails, each edge once along a walk, and none where the degrees forbid one; the BEST theorem against every circuit enumerated on random Eulerian multigraphs; the de Bruijn graphs, whose circuits are the de Bruijn sequences, (σ!)^{σ^{n−1}} / σ^n of them, the binary ones 2^{2^{n−1} − n}; long cycles counted after their transit vertices are suppressed.

`tests/check_labelling.cpp` (5 checks): the automorphisms of rings of up to 12 vertices, K₅, Petersen's graph and the cube; on 300 random labelled graphs a renamed copy has the same code and the graphs fall into the classes `canonical_form` gives; the limit returns an invariant marked inexact.

`tests/check_elimination.cpp` (9 checks): the treewidths of a path, a ring, K₅, K₃,₃, the cube, the 3 × 3 grid and Petersen's graph; the dynamic programme against every order on 300 random graphs; the minimum-degree order exact to treewidth 3, its bags a tree decomposition; the connected order keeping what remains connected and every vertex attached; a ring of 8 opened as a fan; on 400 random graphs the search deciding the treewidth and the least width over every connected order, and returning the greedy order when that is narrow enough; the cube, of treewidth 3, with no connected order within 3.

`tests/check_increasing.cpp` (9 checks): the heaviest increasing subsequence against every subsequence enumerated on 3000 short sequences with repeated values and weights of both signs, and against the quadratic recurrence on sequences of up to 3000 terms; the longest with unit weights; chains of points with ties in both coordinates against the quadratic recurrence; the theorem of Erdős and Szekeres (1935) on random permutations of rs + 1 terms, and its sharpness on r decreasing blocks of s.

## 5. Dependencies

morphe `algebra` (the determinant, for the matrix-tree and BEST theorems) and `arithmetic` (exact counts), since decision 0005; before it, none.

## 6. References

- Hatcher, A. (2002), *Algebraic Topology*, Cambridge University Press, §1.A.
- Massey, W. S. (1991), *A Basic Course in Algebraic Topology*, Springer, ch. VI.
- Patterson, E., Lynch, O. and Fairbanks, J. (2022), Categorical data structures for technical computing, *Compositionality* 4, 5.
- Weisfeiler, B. and Leman, A. (1968), The reduction of a graph to canonical form and the algebra which appears therein, *Nauchno-Technicheskaya Informatsia* 2(9), 12–16.
- McKay, B. D. and Piperno, A. (2014), Practical graph isomorphism, II, *J. Symbolic Comput.* 60, 94–112.
- Bodlaender, H. L. (1998), A partial k-arboretum of graphs with bounded treewidth, *Theor. Comput. Sci.* 209, 1–45.
- Arnborg, S. and Proskurowski, A. (1986), Characterization and recognition of partial 3-trees, *SIAM J. Alg. Disc. Meth.* 7, 305–314.
- Bodlaender, H. L., Fomin, F. V., Koster, A. M. C. A., Kratsch, D. and Thilikos, D. M. (2012), On exact algorithms for treewidth, *ACM Trans. Algorithms* 9, 12.
- Fredman, M. L. (1975), On computing the length of longest increasing subsequences, *Discrete Math.* 11, 29–35.
- Jacobson, G. and Vo, K.-P. (1992), Heaviest increasing/common subsequence problems, *Combinatorial Pattern Matching (CPM 1992)*, LNCS 644.
- Fenwick, P. M. (1994), A new data structure for cumulative frequency tables, *Software: Practice and Experience* 24, 327–336.
- Erdős, P. and Szekeres, G. (1935), A combinatorial problem in geometry, *Compositio Math.* 2, 463–470.

## 7. Open Questions

1. **C-sets** as the common representation, once a second schema (semi-simplicial sets, Petri nets) is written.
2. **Graph isomorphism at scale.** The canonical form tries every ordering within the stable cells. Individualising one vertex at a time and refining again, with the automorphisms found pruning the search tree (McKay and Piperno 2014), would make highly symmetric graphs cheap; the symmetry factors of Feynman graphs and the types of a history's bubbles would use it.

`tests/check_concepts.cpp` (9 checks): on 120 random contexts, the concepts equal the closed sets found among every subset of attributes, in lectic order; meets and joins by intersection; the covering relation by brute force; the stem base sound, complete, minimal and one implication per pseudo-intent; the contranominal scale's 2ⁿ concepts and the ordinal scale's n.
