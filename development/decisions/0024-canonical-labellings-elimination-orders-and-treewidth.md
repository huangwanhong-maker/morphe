# 0024. Canonical Labellings in Full, Elimination Orders and Treewidth

- **Status:** Accepted, provisionally (2026-12-03).
- **Date:** 2026-12-03
- **Decided by:** Claude, for syntaxis's stacked words (its decision 0008) and the molecular-science domain's graphs, at the infrastructure's request for a grammar of molecules whose letters are simplices: a molecule is read as a word by an order of elimination of its graph, and read the same however its atoms were numbered.

## 1. Context

Three general things were missing, none of which names a molecule.

- **A canonical form for graphs with large cells.** `canonical_form` (decision 0004) refines the colouring once and tries every ordering within the cells that remain. A ring of ten like vertices leaves one cell of ten and 10! orderings; rings are what molecules are made of.
- **Orders of elimination.** An order of elimination of a graph's vertices is a tree decomposition (Bodlaender 1998), and read backwards it builds a partial k-tree one vertex at a time, each new vertex joined to a clique. Nothing in morphe held them.
- **Treewidth.** Needed to say which graphs an order within a given width leaves out, and whether that is the order's fault or the graph's.

## 2. Decision

In `combinatorics`:

1. **`labelling.hpp`: `canonical_labelling(G, limit)`**, individualisation and refinement in full: a cell that refinement leaves is split by individualising each of its vertices in turn and refining again, to the leaves of the search tree; the least encoding over the leaves is the code, and the leaves that attain it count the automorphisms. The tree is invariant (colours numbered by labels and signatures, the cell split the first of the smallest), so isomorphic graphs have one code. No pruning by automorphisms: the tree of a ring of n has 2n leaves, of K_n it has n!. Past `limit` leaves it returns an invariant, marked inexact. Its codes are not `canonical_form`'s.
2. **`elimination.hpp`: `eliminate(n, edges, rank, connected)`**, a greedy order: only vertices that are no cut vertex of what remains (when `connected`), of least degree in the filled graph, next to the vertex eliminated last, of least rank. With the first rule every vertex has an edge of the graph into its higher neighbourhood, so the order read backwards attaches each new vertex by an edge of the graph. Without it, it is the minimum-degree order, exact for treewidth up to 3.
3. **`eliminate_within(n, edges, k, rank, connected, limit)`**, the first order of width at most k in the order of those rules, by depth-first search with the failed sets of remaining vertices remembered (the filled graph on what remains depends only on what was eliminated). It returns the greedy order whenever that is narrow enough. Without the rule of connection it decides whether the treewidth is at most k; with it, whether the graph can be built one vertex at a time, each attached by an edge of the graph to a clique of at most k vertices. At most 64 vertices.
4. **`treewidth(n, edges)`**, exact to 24 vertices by dynamic programming over subsets (Bodlaender, Fomin, Koster, Kratsch and Thilikos 2012), and `elimination_width` of a given order.

*Remark.* The rule of connection can cost width. The cube has treewidth 3 and no connected order within cliques of 3: the search decides it, and the checks hold it.

## 3. Alternatives Considered

- **Pruning the search by automorphisms** (McKay and Piperno 2014). Needed for graphs with large groups; the graphs this was written for have small ones, and the unpruned tree is simpler to hold to the definition. It can be added behind the same function.
- **The reduction rules of Arnborg and Proskurowski (1986) for treewidth 3.** Linear time, and a characterisation; the search decides every width and takes the rule of connection, which the reductions do not.
- **A tree decomposition as its own type.** The higher neighbourhoods of an order are one; nothing yet needs another form.

## 4. Consequences

`check_morphe_labelling` (5 checks): automorphisms known by hand (rings to 12, K₅, Petersen's graph, the cube), 300 random graphs against a renamed copy and against `canonical_form`'s partition into classes, the limit. `check_morphe_elimination` (9 checks): the treewidths of the classical graphs; the dynamic programme against every order on 300 random graphs; the minimum-degree order exact to treewidth 3; the connected order keeping what remains connected and every vertex attached; a ring opened as a fan; the search against every connected order on 400 random graphs, returning the greedy order when it is narrow enough; the cube.

syntaxis's `stacked` reads a graph by the first connected order within bases of three; the molecular-science domain's `graphs` takes its canonical Kekulé forms and its keys from the labelling.

Not built: pruning by automorphisms; the reduction rules; nice tree decompositions; treewidth beyond 24 vertices but by search at a given width.
