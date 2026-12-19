# Splitting a two-parameter persistence module

Can every feature found under two thresholds be tracked independently? A [bifiltration](zigzag.md) gives vector spaces and maps at the sampled grades. Pairwise ranks can conceal a dependence among three loops. Even **all generalized interval ranks** can agree between an interval sum and a module with an indecomposable factor of higher local dimension.

These C++20 methods operate exactly over $\mathbb F_2$ in `morphe::topology::grid`. Link `morphe::topology`. Inputs use the existing `zigzag::GridModule` format. A grade $(x,y)$ has index $x+\mathrm{width}\,y$. Columns list the strictly increasing support of a binary vector. Each commuting square must have equal composites.

## A network with competing thresholds

Consider a representative observation network. Four stations have fixed spokes from station 0. Peripheral links 12, 13 and 23 require respective pairs of resource levels $(0,2),(1,1),(2,0)$. One could index energy and airtime allowances in this way. Both coordinates are ordinal. A filled patch records independent evidence that a route bounds an observed region. A triangle of links by itself gives no such evidence. This is a synthetic simplicial model without inference about physical coverage.

```cpp
#include <morphe/topology/grid_decomposition.hpp>
#include <morphe/topology/grid_obstructions.hpp>
#include <iostream>

int main() {
  namespace t = morphe::topology;
  namespace g = t::grid;
  auto k = t::SimplicialComplex::from_facets({{0,1},{0,2},{0,3},{1,2,3}});
  t::Filtration x{{0,0,0,0},{0,0,0,0,1,2},{2},{}};
  t::Filtration y{{0,0,0,0},{0,0,0,2,1,0},{2},{}};
  g::Column levels{0,1,2};
  auto h = t::zigzag::bifiltration(k,x,y,levels,levels,1);
  auto d = g::decompose(h.module);
  g::Fan fan{{2,2},{g::Grade{0,2},g::Grade{1,1},g::Grade{2,0}}};
  auto w = g::obstruction(h.module,fan);
  std::cout << g::verify(h.module,d) << ' ' << d.factors.size() << ' '
            << d.interval_decomposable() << ' '
            << (w && g::verify(h.module,fan,*w)) << '\n';
  auto outer = g::Support{2,5,6,7,8};
  std::cout << g::generalized_rank(h.module,outer) << ' '
            << g::split_copies(h.module,outer).multiplicity() << '\n';
}
```

The first line is `1 1 0 1`. The verified decomposition has a single indecomposable, fails to split into intervals and has a verified local obstruction. The second line is `0 0`. The nonrectangular region spanning both extreme thresholds has zero generalized rank and no split copies.

The filtration arrays follow lexicographic simplex order. Three loops $A=012$, $B=013$, $C=023$ appear at mutually incomparable grades. In this first model the patch at grade $(2,2)$ is the face 123. Its boundary gives $A+B+C=0$. All three classes are nonzero, so these are three different lines in a plane over $\mathbb F_2$. An interval decomposition would make all three lines coordinate subspaces in the same basis. A plane has only two coordinate lines.

In the [second model](examples/grid_models.hpp), station 4 and four triangles fill the quadrilateral 0123 at the last grade. The relation becomes $A+C=0$. Now the outer interval on indices $\{2,5,6,7,8\}$ has one copy. A second interval covers $\{4,5,7,8\}$. The two models agree on all ordinary comparable-pair ranks and local bigraded Betti numbers. Their different predictions concern the **same class** being observable across the two thresholds. `GridHomology::cycle` lifts an inclusion column back to named edges at any grade. Individual lifts can differ by a boundary.

## Four calculations

### Natural transformations

[`hom(A,B)`](include/morphe/topology/grid_morphisms.hpp) returns a basis of simultaneous linear maps $F_i$ satisfying $B_{ij}F_i=F_jA_{ij}$ for every horizontal and vertical arrow. These equations suffice by commutativity. Unknowns are ordered by grade, source column and target row. Elimination carries labels of the input columns so a dependence directly decodes to a natural transformation. `natural` checks an offered transformation and `direct_sum` concatenates coordinates.

### Actual multiplicities versus restricted ranks

[`interval` and `intervals`](include/morphe/topology/grid_intervals.hpp) construct and enumerate nonempty connected order-convex supports. Consecutive occupied rows $[a,b]$ and $[c,d]$ must satisfy $c\le a\le d\le b$. The outer inequalities enforce convexity and the middle one ensures a connecting arrow. The corresponding module $I$ is one-dimensional on the support with identity internal maps, zero elsewhere.

For a fixed interval, pair a section $f:I\to M$ with a retraction $g:M\to I$ by $gf$. The composite is a scalar because the support is connected. Compute the pairing on two Hom bases and reduce it to dual pairs $g_i f_j=\delta_{ij}$. Their images split simultaneously. Conversely every collection of split copies gives an identity block of that size in the pairing. Thus the rank equals the global multiplicity. `split_copies` returns both sets of maps.

`generalized_rank` first restricts $M$ to the requested support, removing all outside arrows. Sections now represent the limit and the retractions the dual of the colimit. The same pairing gives the rank of the canonical limit-to-colimit map, or the number of full copies **in the restriction**. See [Brüstle, Desrochers and Leblanc](https://arxiv.org/abs/2510.10837) for reductions of this calculation and [Dey, Kim and Mémoli](https://arxiv.org/abs/2111.15058) for an approach using boundary zigzags.

`diagram` computes signed weights by descending support size,

$$
w(I)=r(I)-\sum_{J\supsetneq I}w(J).
$$

It returns the rank, signed weight and global multiplicity, omitting all-zero rows. A signed weight can be negative. [Asashiba, Gauthier and Liu](https://arxiv.org/abs/2403.08308) study interval replacements on finite posets. In our first network the nonzero weights are

| Support indices | Weight |
| --- | --- |
| 2,5,7,8 | 1 |
| 4,5,7,8 | 1 |
| 5,6,7,8 | 1 |
| 5,7,8 | −1 |

Adding a genuine interval on the last support cancels its negative weight. The result agrees in every generalized rank with the sum of the first three intervals. Its original noninterval factor survives. [The interval checks](tests/check_grid_intervals.cpp) compare these two modules on all 83 connected convex regions of a three-by-three grid.

### A local obstruction

[`obstruction`](include/morphe/topology/grid_obstructions.hpp) takes a `Fan` of three incoming images or three outgoing kernels at one grade. Coordinate subspaces satisfy distributivity. For spaces $U,V,W$ a failure is demonstrated by

$$
a=b+c,\quad a\in U,\quad b\in V,\quad c\in W,\quad
\ell(a)=1,\quad \ell((U\cap V)+(U\cap W))=0.
$$

Dependencies of the concatenated basis columns generate the candidates. Extend a basis of the two intersections' sum by a separating candidate and then to a full basis to construct $\ell$. `verify` checks the returned vectors and functional. One successful witness rules out an interval decomposition. Absence of a witness on a chosen fan is inconclusive.

### Exact indecomposable factors

[`decompose`](include/morphe/topology/grid_decomposition.hpp) works directly with the representation. Its mathematical basis is the [Fitting lemma and Krull–Schmidt theorem](https://www.math.uni-bielefeld.de/~wcrawley/1920noncommalg2/NA2.pdf#page=4).

1. Compute a basis of the endomorphism ring. A nonzero module with only scalar endomorphisms is indecomposable. The converse can fail.
2. Choose a grade $i$ with smallest positive dimension. Search for nonzero vectors $x\in M_i$, $y\in M_j$ and an endomorphism $F$ satisfying $F_i x=x$ and $F_j y=0$. For each pair this is a linear feasibility problem in the endomorphism basis. Any splitting supplies a projection of this kind by choosing the summand visible at $i$ and the complementary summand at some $j$.
3. A feasible $F$ has nonzero stable kernel and image. Square repeatedly to a common exponent at least the maximum point dimension. Kernel and image then complement each other at every grade and naturality makes them submodules. Invert each concatenated basis, transport arrows and continue splitting. Total dimension decreases in each child.
4. Group isomorphic indecomposables by comparing dimensions and testing for an invertible member of a Hom basis. For isomorphic indecomposables the nonisomorphisms correspond to the proper radical of the local endomorphism ring. They cannot contain an entire basis. This shortcut requires indecomposability.

Every factor carries inclusion and retraction maps in the original coordinates. `verify_split` checks naturality, dimension totals and that the sum of the inclusion-retraction products is the identity. The combined matrices are square, so the reverse product is also the identity. `verify` additionally repeats indecomposability tests and checks `class_of`, whose entries point to the first isomorphic factor. Bases, factor order and choices of splitting can change. The isomorphism classes with multiplicities are unique over the specified field.

The four-plane control in [the example](examples/grid.cpp) uses the two coordinate planes and graphs of $I,T$ in $V\oplus V$ for $V=\mathbb F_2^2$. Endomorphisms must restrict to the same map on both coordinate planes and commute with $T$. An irreducible quadratic companion gives a degree-two field extension. A size-two Jordan block gives the dual numbers. Both modules are indecomposable over the binary field, with identical dimension vectors. Taking $T=I$ instead gives two isomorphic factors.

## Costs and scope

For $a_i=\dim A_i$ and $b_i=\dim B_i$, Hom uses $\sum_i a_i b_i$ unknowns and $\sum_{i\to j} a_i b_j$ equations. Elimination can densify. The exact splitting search can require $(2^{a_i}-1)\sum_j(2^{a_j}-1)$ tests for a single module. The full diagram enumerates all staircases and can grow exponentially. Query a particular region or fan when a complete search is impractical. `Limits` bounds solve dimensions, basis storage estimates, probe count and support enumeration. A resource exception is inconclusive. Limits are operation guards, without a hard byte guarantee.

For larger finitely presented modules, compare the presentation reduction of [Dey, Jendrysiak and Kerber (2025)](https://arxiv.org/abs/2504.08119). [Hernández-García, Hernández Serrano and Sánchez Gómez (2026 preprint)](https://arxiv.org/abs/2607.28134) study sufficient interval splitting conditions on particular finite posets. This implementation concerns finite rectangular grids. Sampling or perturbing thresholds can change the decomposition. Physical stability requires a separate study.

## Reproduction

From the workspace root with Morphe initialized, run

```sh
out=build/earth-next/extra-topology/release
cmake -G Ninja -S foundations/morphe -B "$out" -DMORPHE_CHECKS=ON -DCMAKE_BUILD_TYPE=Release
cmake --build "$out" --target example_morphe_grid check_morphe_grid_morphisms \
  check_morphe_grid_intervals check_morphe_grid_decomposition check_morphe_grid_obstructions
ctest --test-dir "$out/topology" -R '^check_morphe_grid_' --output-on-failure
"$out/topology/example_morphe_grid"
python3 foundations/morphe/topology/tests/grid_reference.py "$out/topology/example_morphe_grid"
```

The example uses 0 for the rim and 1 for the quadrilateral patch. Each `interval` row reports the model, a bit mask with bit $i$ denoting grade $i$, restricted rank, signed weight and split multiplicity. The [independent Python check](tests/grid_reference.py) uses the standard library. It enumerates edge chains, quotient classes and limit-to-colimit cosets, computes primitive idempotents by exhaustive finite search and checks all 136 commuting squares with dimension vector $(1,2,2,1)$. It compares all 187 rows including the optional `--diamonds` output.
