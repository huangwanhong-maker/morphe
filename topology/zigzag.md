# Persistence with deletions and two simultaneous thresholds

A tunnel visible at the beginning and end of a survey may have been filled and reopened in between. In a second application, a loop may survive raising either of two thresholds separately and die only when both rise. These questions require the linear maps between homology groups, even when every snapshot has the same Betti numbers.

The C++20 target `morphe::topology` now provides three complementary tools. All coefficients are in F₂. No additional dependencies are needed.

| Header | Construction | Evidence returned |
| --- | --- | --- |
| [zigzag.hpp](include/morphe/topology/zigzag.hpp) | Finite diagrams of vector spaces with either arrow direction | Interval representatives, an independent rank computation, multiplicities and a direct-sum verifier |
| [zigzag_homology.hpp](include/morphe/topology/zigzag_homology.hpp) | Explicit simplicial maps or snapshots connected by unions or intersections | Cycle bases, quotient coordinates, induced maps and lifts to the original vertex IDs |
| [bifiltration.hpp](include/morphe/topology/bifiltration.hpp) | Finite commuting grids, including sampled intersections of two simplicial filtrations | Walk restrictions, ranks of comparable pairs, signed rectangle coefficients and bigraded Betti numbers |

## One loop disappears and returns

All intervals below have **inclusive integer vertex endpoints**. A generator at a single observation is retained. The final index is the end of the recorded window. To compare with the existing [ordinary persistence](include/morphe/topology/persistence.hpp), a finite interval [b,d) there becomes [b,d−1] here and an essential interval ends at the final sample. A tied, zero-duration event within one ordinary filtration stage has no separate vertex.

```cpp
#include <morphe/topology/zigzag_homology.hpp>
#include <array>
#include <iostream>

int main() {
  namespace zz = morphe::topology::zigzag;
  zz::Snapshot ring{{1,5}, {5,12}, {12,1}};
  zz::Snapshot disc{{1,5,12}};
  std::array observations{ring, disc, ring, ring};
  auto sequence = zz::bridge(observations, zz::Bridge::unite);
  auto h = sequence.homology(1);
  auto bars = zz::decompose(h.path);
  if (!zz::verify(h.path, bars)) return 1;
  for (const auto& bar : bars) {
    auto first_cycle = h.cycle(bar, bar.first);
    auto edges = sequence.global(bar.first, 1, first_cycle);
    std::cout << bar.first << ' ' << bar.last() << ' ' << edges.size() << '\n';
  }
  auto ranks = zz::rank_invariant(h.path);
  std::cout << ranks[0][6] << ' ' << ranks[4][6] << '\n';
}
```

The output is

```text
0 0 3
4 6 3
0 1
```

The observed complexes occupy vertices 0, 2, 4 and 6. Their pairwise unions occupy the intervening odd vertices. The first class is killed by the filling. Deleting the face creates a new interval. The rank spanning the entire record is zero even though both endpoint cycles have the same three vertex pairs.

With `Bridge::intersect` the arrows reverse at every step and the intervals become [0,1] and [3,6]. Choose a bridge according to the observation model. A union can create a loop present only in the bridge. An intersection can split a connected snapshot. Report any bridge-only bars separately from features measured at observation times. Both operations close each generating family under faces first. A singleton generator records an isolated vertex and an empty family means no observed vertices. IDs are compacted independently at each step and matched by persistent labels. A vertex labelled 12 alone contributes one vertex.

## Homology maps

`Homology(K,k)` retains the original local [simplicial complex](include/morphe/topology/simplicial.hpp) and a chosen basis of ordinary, unreduced Hₖ. Sparse binary vectors are strictly increasing sets of zero-based indices. Addition is symmetric difference.

1. Validate the simplicial tables with the existing [filtered Morse](include/morphe/topology/filtered_morse.hpp) chain constructor at constant grade. Every nonzero boundary incidence is ±1 and hence 1 over F₂.
2. Reduce the boundary columns of degree k, carrying identity columns as labels. Each dependency yields a k-cycle. At degree zero, every vertex is a cycle.
3. Seed a second echelon basis with boundaries from degree k+1, carrying zero labels. Extend it with independent cycles, assigning a new coordinate to each class. `coordinates(chain)` reduces a cycle against that basis and rejects any residual outside the cycle space. `cycle(coefficients)` lifts coordinates to a chosen representative. The lift need not have minimal support.
4. `induced(source,target,vertices)` checks the image of **every** simplex. A simplex with repeated image vertices contributes zero in its original degree. A nondegenerate image is a target simplex. Reduce each mapped cycle in the target quotient. A twice-wound circle maps to zero on H₁ over F₂, while contracting a few edges can preserve its generator.

For an arbitrary sequence use `homology_path(complexes, arrows, k)`. Supply one `SimplicialArrow` per adjacent pair. A forward vertex assignment lists images of vertices on the left, a backward assignment lists images of vertices on the right. An omitted assignment asserts literal inclusion by local index. Validate the meaning of vertex correspondence before using it on independently numbered data. Coordinates returned by a path are local to its chosen bases. Representatives at adjacent vertices agree **in homology**, so their chains can differ by a boundary.

## Two ways to recover a zigzag barcode

A `Path` gives a dimension at each vertex and one `Arrow` per adjacent pair. A `Map` stores its target dimension and the sparse image of each basis vector of its source. The backward arrow joining i and i+1 always maps from i+1 to i. Zero spaces and simultaneous rank changes are allowed. [Carlsson and de Silva](https://arxiv.org/abs/0812.0197) describe interval decomposition and the right filtration for zigzag persistence.

### A constructive certificate

`decompose` orders active histories by the right filtration. A new forward birth follows all survivors. A new backward birth precedes them. Initially each standard basis vector gives one history.

* **Forward arrow.** Reduce the images of active generators in filtration order. Apply each column addition to the corresponding histories on their common support. A zero image closes an interval. The independent images extend the surviving intervals. Standard vectors at unused pivots complete a basis of the next space.
* **Backward arrow.** Express the incoming map in the current active basis. Column elimination gives a kernel basis and one lift per pivot. A pivot p has an image equal to its old vector plus a combination of earlier vectors. Update histories in decreasing pivot order to preserve every earlier source. Nonpivot histories end, and a basis of the kernel starts at the next vertex.

Why is the history update valid? At the first point of overlap, the later-born vector is either a forward birth outside the incoming image or a backward birth in the outgoing kernel. In the forward case adding the earlier vector to the newborn one preserves the old image. In the backward case the newborn vector maps to zero and can be added to an older one. On the remaining common support each addition is a simultaneous basis change. This preserves the direct sum after every step.

`verify(path,bars)` checks a basis at **each** vertex, compatibility under every internal arrow and annihilation across each outward endpoint. Together these checks prove that the proposed histories give an isomorphism from the stated sum of interval modules. The barcode is invariant up to ordering. Choices of representatives can change with the basis.

### Independent ranks and inversion

`rank_invariant` computes each upper-triangular entry without using the recovered histories. A section assigns one vector to each vertex of a subpath satisfying every arrow equation. Starting at i, propagate two subspaces of possible right endpoints, first from the full space at i, then from zero. For a forward arrow take the image. For a backward arrow f take the preimage of the existing space W by computing the kernel of f followed by the quotient by W.

The rank r(i,j) is the difference in dimensions of the two spaces reached at j. This operation is additive on direct sums. On a single interval the difference is one exactly when the interval contains [i,j]. Thus it computes the number of spanning intervals and agrees with the [limit-to-colimit rank](https://link.springer.com/article/10.1007/s00454-023-00584-z) for a path. `invert` recovers the multiplicity at exact endpoints as

```text
m(i,j) = r(i,j) − r(i−1,j) − r(i,j+1) + r(i−1,j+1).
```

Ranks outside the window are zero. A malformed table or negative multiplicity is rejected. Adjacent ranks alone can fail. In a diagram F₂ → F₂² ← F₂ both arrows can have rank one. Coincident image lines give a spanning bar and a middle singleton, while transverse lines give only [0,1] and [1,2].

## Two parameters

`bifiltration(K, fx, fy, xs, ys, k)` takes two face-monotone [filtrations](include/morphe/topology/persistence.hpp) of the same complex. At grade (i,j) retain each simplex with fx ≤ xs[i] and fy ≤ ys[j]. Both arrays of sampled thresholds must increase strictly. The output stores their values and maps every local simplex back to the original vertex labels. Restricting the sample can hide transitions between grades.

```cpp
#include <morphe/topology/bifiltration.hpp>
#include <morphe/topology/constructions.hpp>
#include <array>
#include <iostream>

int main() {
  namespace mt = morphe::topology;
  namespace zz = mt::zigzag;
  auto k = mt::simplex(2);
  mt::Filtration x{{0,0,0}, {0,0,0}, {3}, {}};
  mt::Filtration y{{0,0,0}, {0,0,0}, {7}, {}};
  auto h = zz::bifiltration(k, x, y, zz::Column{0,3}, zz::Column{0,7}, 1);
  zz::GridRanks ranks(h.module);
  auto terms = zz::signed_rectangles(ranks);
  auto betti = zz::bigraded_betti(h.module);
  using G = zz::Grade;
  auto p = zz::restrict_path(h.module, std::array{G{1,0}, G{0,0}, G{0,1}});
  std::cout << ranks.at({0,0}, {1,1}) << ' ' << terms.size() << ' '
            << betti.back().relations << ' ' << zz::rank_invariant(p)[0][2] << '\n';
}
```

The output `0 3 1 1` has four meanings. The loop dies at the upper corner. Three signed terms describe the pairwise ranks. There is one relation at that corner. The walk through the other three grades carries a spanning class.

### Rank expansion and its limits

For user-supplied `GridModule` data, x varies fastest in all arrays. Horizontal arrows have width W−1, vertical arrows have width W. Every elementary square must commute. `restrict_path` accepts comparable successive grades, including long steps and repeated grades. Monotone walks give slices. A walk that turns gives a zigzag. A spanning rank of an arbitrary walk describes that walk alone. Recovering the rank over a larger two-dimensional indexing region requires a justified choice of restriction, as in [generalized rank algorithms](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.SoCG.2022.34).

`GridRanks` computes ranks of the composites for all comparable pairs p ≤ q. The coefficient of [p,q] in `signed_rectangles` is the mixed finite difference of these ranks, moving each lower endpoint one step down and each upper endpoint one step up. Out-of-grid values are zero. Summing coefficients over all rectangles containing [p,q] recovers its rank by telescoping. This is the finite-grid version of a [signed rank decomposition](https://link.springer.com/article/10.1007/s10208-024-09672-9).

In the loop example the horizontal and vertical arms each contribute +1. Their common singleton contributes −1 so the lower corner counts once. Such coefficients describe a rank function. A negative coefficient precludes interpreting that expansion as an actual direct sum of rectangle modules.

### Local generators, relations and syzygies

Write V for the value at a grade and L, B, A for its left, lower and diagonally lower-left neighbors. Missing predecessors are zero. The three-term Koszul complex at this grade is

```text
A  ──d₂──▶  L ⊕ B  ──d₁──▶  V.
```

The two arrows into V form d₁. Stack the two arrows out of A to form d₂. Commutativity and characteristic two give d₁d₂ = 0. The reported bigraded Betti numbers are dim V − rank d₁, dim L + dim B − rank d₁ − rank d₂ and dim A − rank d₂. They count minimal generators, relations and second syzygies, respectively. Only grades in the window are reported. See [Lesnick and Wright](https://arxiv.org/abs/1902.05708) for algorithms computing minimal presentations and bigraded Betti numbers.

Two grids can share every pairwise rank. Put zero at the lower corner, one dimension on each side and two at the upper corner. Map the sides to either coincident or independent lines. The first grid has one new generator and one relation at the upper corner. The second has neither. A zigzag through the upper corner also distinguishes them. These invariants offer complementary diagnostics without providing a general classification of multiparameter modules.

## Costs, related methods and reproduction

With N path vertices and maximum dimension D, sparse elimination can take cubic work in D per step. Updating explicit histories can add a factor of N, giving a conservative O(N²D³) upper bound when D ≥ 1, with O(ND²) representative storage. Computing the independent rank table also takes O(N²D³) worst-case work plus O(N²) table storage. Simplicial stages store all faces and rebuild cycle bases, with cubic worst-case reduction in stage size. The grid rank table has W(W+1)H(H+1)/4 entries. Each can require map composition and reduction. Prefer selected walks for large grids.

This implementation prioritizes direct certificates and support for arbitrary simplicial maps. For long elementary insertion and deletion filtrations, [FastZigzag](https://arxiv.org/abs/2204.11080) reduces zigzag computation to ordinary persistence. Graphs have [specialized near-linear algorithms](https://arxiv.org/abs/2103.07353). Recent work on [apex representatives](https://arxiv.org/abs/2502.17704) and [updating zigzag representatives](https://arxiv.org/abs/2607.16153) addresses efficient recovery and updates. [End-curves for two parameters](https://arxiv.org/abs/2505.13412) investigate information beyond classical rank and Betti tables. These are separate methods for further comparison.

From the Morphe root, run

```sh
cmake -S . -B build/zigzag -G Ninja -DMORPHE_CHECKS=ON
cmake --build build/zigzag --target check_morphe_zigzag check_morphe_zigzag_homology check_morphe_bifiltration
ctest --test-dir build/zigzag -R '^check_morphe_(zigzag|zigzag_homology|bifiltration)$' --output-on-failure
python3 topology/tests/zigzag_reference.py
```

[The Python reference](tests/zigzag_reference.py) uses only finite-set enumeration. For all 1,024 pairs of binary maps on three planes and all orientations combined, it enumerates compatible triples and colimit cosets. Each monotone orientation gives rank counts [58,162,36] and each turning orientation gives [85,135,36]. The [path checks](tests/check_zigzag.cpp) also enumerate sections on every subpath of 350 random diagrams. [Simplicial tests](tests/check_zigzag_homology.cpp) compare forward maps to CW persistence on random torus filtrations. [Grid tests](tests/check_bifiltration.cpp) compare 1,500 ranks to separate scalar reductions and recover the rectangle coefficients and Betti tables of random direct sums.
