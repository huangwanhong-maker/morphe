# Decision Log

Each record captures one decision that shapes the structure, interfaces or tooling of morphe.

- Records are numbered and are never rewritten.
- When a decision changes, write a new record that supersedes the old one, and update the old record's status to point to the new one.

## 1. Index

| No. | Decision | Status |
|---|---|---|
| [0001](0001-record-architecture-decisions.md) | Record architecture decisions | Accepted |
| [0002](0002-scope-boundaries-and-independence.md) | Scope, boundaries and independence | Accepted |
| [0003](0003-logic-and-combinatorics.md) | Logic and type theory, and combinatorics and graphs, in the plan | Accepted |
| [0004](0004-the-first-slice-cell-complexes.md) | The first slice: exact integers, linear algebra over ℤ, and cell complexes | Accepted, provisionally |
| [0005](0005-words-their-indexes-and-their-alignment.md) | Words, their indexes, and their alignment over semirings | Accepted |
| [0006](0006-representations-and-grammars-with-symmetry.md) | Representations of finite groups, and grammars with symmetry | Accepted |
| [0007](0007-graph-rewriting.md) | Graph rewriting by double pushouts, with relabelling | Accepted, provisionally |
| [0008](0008-regular-complexes-rewriting-traces-and-mobius.md) | Regular complexes and their rewriting, traces, and Möbius inversion | Accepted, provisionally |
| [0009](0009-grammars-written-in-bnf.md) | Grammars written in BNF over bytes, and the diagnostics of Earley's chart | Accepted, provisionally |
| [0010](0010-surfaces-given-as-triangles.md) | Surfaces given as lists of triangles: their complexes read directly, their components, and their orientation | Accepted, provisionally |
| [0011](0011-shortest-paths.md) | Shortest paths | Accepted, provisionally |
| [0012](0012-centralities.md) | Centralities: closeness and betweenness within a radius | Accepted, provisionally |
| [0013](0013-categories-as-objects-of-study-in-kategoria.md) | Categories as objects of study are kategoria's; morphe's `categories` is narrowed to the constructions its modules share | Accepted, provisionally |
| [0014](0014-braid-groups.md) | Braid groups (the word problem, Dynnikov's coordinates, Burau's representation), and Laurent polynomials | Accepted, provisionally |
| [0015](0015-acyclic-relations-and-forward-chaining.md) | Acyclic relations (the order, cones, the covering relation, quotients) and forward chaining over rules with several premises, with what rests on an element, in `combinatorics` | Accepted, provisionally |
| [0016](0016-logic-is-apodeixis.md) | Logic is apodeixis's: the planned `logic` row points to the foundation of logic and verification | Accepted, provisionally |
| [0017](0017-shortest-paths-of-either-sign.md) | Shortest paths with weights of either sign: Bellman–Ford with negative cycles found and named, Floyd–Warshall for every pair | Accepted, provisionally |
| [0018](0018-formal-concepts.md) | Formal contexts, their concepts by NextClosure, the concept lattice and the canonical basis of implications | Accepted, provisionally |
| [0019](0019-flows-in-networks.md) | Flows in networks: the greatest flow and its least cut (Dinic), the cheapest flow with potentials and a price, flows as paths, flows over time on the time-expanded network with the most that can reach a sink by every step | Accepted, provisionally |
| [0020](0020-blocks-cut-vertices-and-bridges.md) | Blocks, cut vertices and bridges of a multigraph, by Hopcroft and Tarjan's lowpoints in one iterative search | Accepted, provisionally |
| [0021](0021-normal-forms-of-traces.md) | Normal forms of traces: words over an alphabet with an independence, their causal order, lexicographic and Foata normal forms, equivalence checked apart by the projection lemma | Accepted, provisionally |
| [0022](0022-straight-line-grammars-by-re-pair.md) | Straight-line grammars of a set of words by Re-Pair: the most frequent pair replaced by a new letter until no pair occurs twice, occurrences without overlap, exact expansion | Accepted, provisionally |
| [0023](0023-spins-on-a-worldline-complex.md) | Spins on a worldline complex: faces labelled in ℤ₂^N, the record closed at a moment so that every meeting opens a lens, the boundary by differences, the network of a moment with each node's defect the boundary on its segment, pushforwards along partial maps of codes commuting with both | Accepted, provisionally |
| [0024](0024-canonical-labellings-elimination-orders-and-treewidth.md) | Canonical labellings by individualisation and refinement in full; orders of elimination, greedy and by search within a width, with a rule that keeps every vertex attached by an edge of the graph; treewidth exactly to 24 vertices | Accepted, provisionally (2026-12-03) |

## 2. Template

```markdown
# NNNN. Title

- **Status:** Proposed | Accepted | Superseded by NNNN
- **Date:** YYYY-MM-DD
- **Decided by:** …

## 1. Context
## 2. Decision
## 3. Alternatives Considered
## 4. Consequences
```
