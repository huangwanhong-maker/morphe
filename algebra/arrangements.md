# Hyperplane arrangements from real chambers to complex resonance

A system of pairwise comparisons partitions real space into possible rankings, with ties on the walls. The same equations over the complex numbers describe collisions of labelled points in a plane. This module computes exact invariants of both spaces from one rational matrix.

For four points with all six comparisons, there are **24 strict rankings** and **75 faces** including ties. The complex collision-free space has Betti numbers **1, 6, 11, 6**. Their sum is 24. Multiplication and symmetry reveal information that the dimensions alone miss.

Use C++20 and `morphe::algebra`. All names below are in `morphe::algebra::arrangements`. The status is draft.

| Question | Entry point |
|---|---|
| What intersections, dependencies and real faces exist? | [Arrangement, Fan and Signs](include/morphe/algebra/arrangement.hpp) |
| What is the product of two chamber statistics at a given filtration level? | [ChamberAlgebra](include/morphe/algebra/chamber_algebra.hpp) |
| Which products of logarithmic forms survive, and what happens on deleting a wall? | [OrlikSolomon and DeletionRestriction](include/morphe/algebra/orlik_solomon.hpp) |
| For which weights does a twisted differential acquire extra cohomology? | [AomotoLine](include/morphe/algebra/resonance.hpp) |

## From rows to regions

Row $a_i$ of the $m\times d$ matrix defines $a_i x=0$. Rows are nonzero. Every wall passes through the origin. Zero-based label $i$ has bit $2^i$ in a `Mask`. Labels may be parallel, repeated or oppositely oriented. A `Signs` pair stores the positive mask first and negative mask second. For a face, missing signs require **equality**. The following example finds an impossible strict comparison, a path between opposite rankings and an explicit relative-interior point of a common wall.

```cpp
#include <morphe/algebra/arrangement.hpp>
#include <cassert>
#include <iostream>

int main() {
  using namespace morphe::algebra::arrangements;
  Matrix m(6, 4);
  std::size_t row = 0;
  for (std::size_t i = 0; i < 4; ++i)
    for (std::size_t j = i + 1; j < 4; ++j) {
      m(row, i) = 1;
      m(row++, j) = -1;
    }
  Arrangement a(m);
  Fan f(a);
  // Labels 01, 02, 03, 12, 13, 23 in order.
  // Coordinate 0 > 1 > 2 > 0, with all three also above 3.
  const Signs cycle{61, 2};
  auto id = a.conflict(cycle);
  assert(id && !f.contains(cycle));
  const auto& c = a.circuits().at(*id);
  assert(c.signs.support() == 11);  // relation a01 - a02 + a12 = 0
  const auto route = f.gallery({63, 0}, {0, 63});
  const auto& facet = f.meet(route[0], route[1]);
  assert(facet.dimension == 3 && a.signs(facet.point) == facet.signs);
  std::cout << f.faces().size() << " faces, " << f.chambers().size()
            << " chambers, " << route.size() - 1 << " crossings\n";
  // 75 faces, 24 chambers, 6 crossings
}
```

### Linear dependencies and the intersection lattice

`rank(S)` is the row rank on labels $S$. If a deletion of $S$ is dependent then $S$ is dependent, and the maximum deletion rank equals its rank. Otherwise the constructor uses [exact elimination](include/morphe/algebra/field_matrix.hpp). In this second case a dependence is minimal, hence a **circuit**. Row reduction with an appended identity yields the coefficients, normalized to one at the least supported label. In a realizable sign vector the signed products with any circuit either all vanish or include both signs. A sign failure makes a nonnegative sum with a strictly positive term equal to zero, possibly after negating the relation. `conflict` gives an index into `circuits()`, or an empty optional for a feasible face. Sufficiency follows from the linear alternative and conformal decomposition of dependencies. See [Dorpalen-Barry, §3, Proposition 11 and Observation 13](https://arxiv.org/pdf/2104.02740).

The closure of $S$ adds all rows in its span. A flat is a closed set and encodes the intersection of its labelled walls. Inclusion of label sets reverses inclusion of intersections. `Flat::mobius` is the alternating subset sum on the fiber of closure. For ambient dimension $d$ and total rank $r$, the outputs are

$$
\chi(q)=\sum_F\mu(\emptyset,F)q^{d-r(F)},\qquad
T(x,y)=\sum_S(x-1)^{r-r(S)}(y-1)^{|S|-r(S)} .
$$

`characteristic()` lists coefficients of increasing powers, including any common lineality factor $q^{d-r}$. `tutte(x,y)` evaluates the labelled matroid polynomial at integer arguments. Repeated labels can change $T$ without changing $\chi$. The chamber count is $(-1)^d\chi(-1)=T(2,0)$. [Stanley, Theorems 2.4, 2.5 and 4.12 and Corollary 2.2](https://services.math.duke.edu/~ezra/PCMI2004/stanley.jcp.pdf) covers the subset formula, region count, broken circuits and the braid example. [Ardila's survey](https://arxiv.org/abs/1710.01424) develops the Tutte polynomial and alternatives for counting at scale.

A broken circuit deletes the **least** label of a circuit in our order. `basis(k)` lists the increasing masks of the $k$-subsets containing no broken circuit (NBC sets). `obstruction(S)` returns an original circuit whose broken set is contained in $S$, or zero. The number of NBC sets of each size is returned by `betti()`.

### Witnesses, intersections and shortest galleries

Mod out the common kernel. Each rank $r-1$ flat gives two opposite extreme rays. To lift one, set the first form outside the flat to one, solve on pivot coordinates, and set free coordinates to zero. Generate all faces by adding rays with no conflicting signs. This suffices because each pointed face closure is generated by its extreme rays. Their sum is in its relative interior. Every sign vector is inserted once, with dimension $d-r(Z)$ for zero set $Z$. The all-zero face has dimension $d-r$ and may contain an entire translation direction.

`x.below(y)` is face incidence and `x.compose(y)` keeps every nonzero sign of $x$, filling zeros using $y$. Geometrically it perturbs a witness for $x$ slightly toward one for $y$. `Fan::meet` sums the common rays of two closures. Simply retaining equal signs may be infeasible. For forms $x,y,x+y$, the chambers $(+,-,+)$ and $(-,+,+)$ meet only at the origin.

A **gallery** crosses adjacent chambers. `Fan::gallery` includes both endpoints and crosses every separating geometric wall once, flipping a whole parallel class together. A generic segment between interior points avoids codimension-two crossings, so at every intermediate chamber a feasible separating flip exists. Any gallery must cross all separators. Greedily taking the first feasible flip in flat order thus yields a shortest gallery. See [Aguiar and Mahajan, *Topics in Hyperplane Arrangements*, §1.10](https://pi.math.cornell.edu/~maguiar/books.html) and [Gaetz and Gao, §2](https://arxiv.org/pdf/2105.08762).

## Two products on the same NBC indexing sets

In the real chamber algebra, $h_i$ indicates positivity of the $i$th form. Products of at most $k$ indicators span the $k$th filtered piece. In the complex complement, $e_i$ represents the normalized logarithmic form $(2\pi\mathrm{i})^{-1}d\log(a_i x)$. A sign reversal sends $h_i$ to $1-h_i$ and fixes $e_i$. This distinction is visible even with three lines.

```cpp
#include <morphe/algebra/chamber_algebra.hpp>
#include <morphe/algebra/orlik_solomon.hpp>
#include <cassert>
#include <iostream>

int main() {
  using namespace morphe::algebra::arrangements;
  Matrix m(3, 2);
  m.a = {1, 0, 0, 1, 1, 1};
  Arrangement a(m);
  ChamberAlgebra vg(a);
  auto h = vg.indicator({1, 0});
  assert(vg.product(h, h) == h);
  assert(vg.product(h, h, 0) == Vector(h.size()));
  OrlikSolomon os(a);
  auto yz = os.product(os.generator(1), os.generator(2));
  assert(os.coordinates(2, yz) == (Vector{-1, 1}));
  DeletionRestriction seq(os, 1);
  auto i = seq.inclusion(2);
  auto p = seq.residue_map(2);
  assert((p * i).is_zero() && i.rank() + p.rank() == 2);
  std::cout << i.rank() << " inherited class, " << p.rank() << " residue class\n";
}
```

### Filtered chamber functions and Rees specialization

`ChamberAlgebra::basis()` concatenates the NBC lists in ascending degree. `values` multiplies these coordinates by $E_{C,S}=\mathbf{1}[S\subseteq C^+]$ in increasing chamber-positive-mask order. `interpolate` applies the exact inverse. For `indicator(pattern)` only, a missing sign is a **wildcard**, so `indicator({1,0})` selects every chamber positive at label zero. `indicator({0,0})` is the unit. Both functions return coordinates in the filtered basis. The basis theorem is [Dorpalen-Barry, Theorem 1](https://arxiv.org/pdf/2104.02740), with the cone equal to the entire space. Parallel classes reduce to their first labels since other indicators are equal or complementary.

`product(x,y,t)` implements the Rees multiplication. For inputs of degrees $i,j$ expand the pointwise product and multiply its degree-$k$ term by $t^{i+j-k}$. The degree filtration guarantees $k\le i+j$. The code convolves degree slices in chamber values then interpolates. At the default $t=1$ this is pointwise multiplication. At $t=0$ it is the commutative associated graded product. A basis element $h_i$ of degree one satisfies $h_i^2=t h_i$. `indicator` always returns **filtered** coordinates. To use an arbitrary indicator's leading class at zero, first discard its lower degrees. See [Dorpalen-Barry, Proudfoot and Wang, §1 and Theorem 1.1](https://arxiv.org/pdf/2208.04855) for Rees specialization and the equivariant interpretation.

### Complex cohomology and residue

The Orlik–Solomon presentation is the [exterior algebra](include/morphe/algebra/exterior.hpp) modulo all circuit boundaries. The derivation $\partial e_i=1$ gives the alternating deletion signs in `boundary`. This computes the rational cohomology ring of the complex complement by [Orlik and Solomon, Theorem 5.2](https://sites.math.washington.edu/~billey/classes/561.fall.2019/past.articles/orlik.solomon.1980.pdf). `Form` uses sparse masks and rational coefficients. `coordinates(k,f)` and `form(k,v)` convert between grade $k$ and its NBC coordinates.

For `reduce(f)`, discard dependent blades, which vanish in the quotient. If an independent mask $S$ contains a broken circuit with deleted label $i$, then $i\notin S$ and $\partial(e_i\wedge e_S)=0$ in the quotient. Replace $e_S$ with $e_i\wedge\partial e_S$. Surviving terms replace a larger bit by $i$, guaranteeing termination. The NBC basis guarantees uniqueness. In the three-line example $e_1e_2=e_0e_2-e_0e_1$. For further applications of the initial monomial ideal see [Eisenbud, Popescu and Yuzvinsky, §1](https://arxiv.org/abs/math/9912212).

For a distinct hyperplane $H$, `DeletionRestriction` removes its row and parameterizes its kernel by solving for one pivot coordinate. `parameterization()` maps restricted coordinates back into the ambient space. Restrict the other rows by matrix multiplication. Coincident restricted walls retain their labels and represent equal degree-one classes. In every grade the code provides matrices for

$$
0\longrightarrow A^k(\mathcal A\setminus H)
\xrightarrow{\text{inclusion}} A^k(\mathcal A)
\xrightarrow{\text{residue}} A^{k-1}(\mathcal A^H)\longrightarrow 0.
$$

Residue moves the removed generator to the **left** before dropping it, so the sign is $(-1)$ to the number of preceding factors. It lowers degree and is a linear map. See [Dupont, §3.1.2, equation (3.4)](https://imag.umontpellier.fr/~dupont/articles/these.pdf). Deleting one of several identical walls would leave that same wall in the complement's defining equations. The constructor rejects that case.

## Resonance and jump multiplicities along a line

For weights $w$ put $\omega=\sum_i w_i e_i$. The Aomoto differential is left multiplication by $\omega$. It squares to zero by alternation. `aomoto_map(w,k)` returns the degree-$k$ matrix. `aomoto(w)` returns all differentials, rational cocycle representatives and dimensions. The representatives extend a basis of the incoming image inside the outgoing kernel by exact column pivots. The relation $\partial d+d\partial=(\sum_i w_i)I$ gives a contracting homotopy when the total is nonzero.

For the six braid walls, color the pairs of opposite edges alike. Their classes are $(01,23)$, $(02,13)$ and $(03,12)$. Giving each pair the same weight and making the three colors sum to zero produces a two-dimensional isotropic subspace. This is a $(3,2)$-net, a source of global resonance by [Falk and Yuzvinsky, Theorem 2.4](https://arxiv.org/pdf/math/0603166), applied after removing the common translation direction and projectivizing. Three edges on a triangle also give a local component. The example moves between these two components.

```cpp
#include <morphe/algebra/resonance.hpp>
#include <cassert>
#include <iostream>

int main() {
  using namespace morphe::algebra::arrangements;
  Matrix braid(6, 4);
  braid.a = {1,-1,0,0,  1,0,-1,0,  1,0,0,-1,
             0,1,-1,0,  0,1,0,-1,  0,0,1,-1};
  OrlikSolomon os{Arrangement(braid)};
  Vector net{1,2,-3,-3,2,1}, triangle{1,2,0,-3,0,0};
  Vector direction = triangle;
  for (std::size_t i = 0; i < net.size(); ++i) direction[i] -= net[i];
  AomotoLine line(os, net, direction);
  const auto t = AomotoLine::Poly::x();
  auto g = line.jump(1);
  assert(g == t * (t - 1));
  assert(line.jump(2, 3) == g * g && line.jump(2, 4) == g);
  assert(os.aomoto(triangle).dimensions() == line.dimensions_at(1));
  const auto at_net = os.aomoto(net);
  auto cocycle = at_net.representatives[1].at(0);
  assert(os.product(Form::vector(net), cocycle).is_zero());
  for (const Q& x : Vector{0, Q(1,2), 1}) {
    std::cout << x.str();
    for (auto h : line.dimensions_at(x)) std::cout << ' ' << h;
    std::cout << '\n';
  }
}
```

| Parameter | $H^0$ | $H^1$ | $H^2$ | $H^3$ |
|---|---:|---:|---:|---:|
| 0, global net | 0 | 1 | 4 | 3 |
| 1/2, generic on this line | 0 | 0 | 2 | 2 |
| 1, local triangle | 0 | 1 | 4 | 3 |

`AomotoLine(os,u,v)` computes the family on the affine line $w=u+Tv$ over the rational polynomial ring. It also accepts a constant family. For each differential it computes and verifies [polynomial Smith form](canonical_forms.md). Every basis change is unimodular. The nonzero diagonal factors from `factors(k)` therefore describe every finite specialization. `generic_dimensions()` uses ranks over the rational function field. `dimensions_at(t)` counts factors nonzero at a rational parameter.

For cochain dimension $n_k$ the condition $\dim H^k\ge h$ is defined by the order $n_k-h+1$ minors of $d_{k-1}\oplus d_k$. This is the cohomology jump ideal of [Budur and Wang, Definition-Proposition 2.2](https://arxiv.org/pdf/1309.2264). `jump(k,h)` returns the monic generator, with zero for the whole line and one for an empty locus. The default depth is one. Write $\Delta_i(D)$ for the product of the first $i$ Smith factors, with $\Delta_0=1$ and zero above the rank. Block structure then gives

$$
g_{k,h}=\gcd_{i+j=n_k-h+1}
\left(\Delta_i(d_{k-1})\Delta_j(d_k)\right).
$$

This works over field extensions too. A nonconstant generator describes a geometric locus whose rational points may need separate checking. In the example $g_{1,1}=T(T-1)$ locates both exceptional parameters. The same support occurs with multiplicity two in $g_{2,3}$ and multiplicity one in $g_{2,4}$. These are multiplicities of **determinantal ideals on the chosen line**. They do not count components or imply that the ambient resonance variety is nonreduced. Only finite parameters of the requested line are covered. Twisted local systems on the complement require extra hypotheses. For connections and distinctions see [Falk on resonance](https://arxiv.org/abs/math/0405210) and [Budur and Wang on jump loci](https://arxiv.org/abs/1507.06714).

## Symmetry and current directions

`source.induced(target,L,k)` checks every source circuit boundary after mapping generator $i$ to column $i$ of $L$. The result maps source NBC columns to target NBC rows. It certifies a graded algebra map. Geometric realizability of an arbitrary algebra map is a separate question.

`vg.graded_action(image,negate,k)` requires a permutation preserving the realized chamber set after reorientation. A bit in `negate` replaces $h_i$ by $1-h_{\mathrm{image}[i]}$, while other generators go to $h_{\mathrm{image}[i]}$. It interpolates this substitution on chambers and keeps the grade-$k$ block. For a family of matrices `fixed_space(n,generators)` returns columns spanning the joint kernel of $g-I$. The empty family fixes all of $\mathbb Q^n$.

The [symmetry check](tests/check_orlik_solomon.cpp) builds adjacent swaps of the four coordinates. Sorting each image edge back into increasing order contributes a sign reversal precisely for the reversed edge. The logarithmic generators simply permute. For each action the dimensions of invariants in degrees zero through three are

| Permutations allowed | Complex cohomology | Graded chamber functions |
|---|---|---|
| Identity | 1, 6, 11, 6 | 1, 6, 11, 6 |
| First three coordinates | 1, 2, 2, 1 | 1, 1, 1, 1 |
| All coordinates | 1, 1, 0, 0 | 1, 0, 0, 0 |

The middle row models three interchangeable points and one distinguished point. [Karn's 2026 preprint, Theorems 1 and 2 and Proposition 14](https://arxiv.org/abs/2603.24884) gives presentations for this family. The test recovers these dimensions by linear algebra and verifies that the sum of the three graded comparison classes involving the distinguished point has nonzero cube and zero fourth power.

Two recent directions clarify what information could be extracted beyond this implementation.

* [Yagi and Yoshinaga, Theorems 1.2 and 1.3](https://arxiv.org/abs/2509.19905) reconstruct the oriented matroid from filtered or graded Varchenko–Gelfand algebras under a genericity condition in codimension two and coefficient hypotheses. The braid example has dependent triples and falls outside that genericity condition. This implementation starts from normals.
* [Shaw and Yuen](https://arxiv.org/abs/2501.11295) compare dual chamber filtrations with constructions from spectral sequences and augmentation ideals over the two-element field. The rational filtration computed here does not perform their mod-two comparison.

## Costs, limits and failure behavior

The algorithms terminate for finite inputs within the stated representation and resource limits. Costs below count field operations or word-mask operations. Rational coefficient growth, allocator costs and polynomial arithmetic matter in practice.

* For $m$ rows in dimension $d$ and $B=2^m$, building `Arrangement` takes at most $O(Bm^2(d+m))$ arithmetic operations plus $O(B\log B)$ ordered-map work. Tables cost $O(B+md)$ words or entries plus $O(m)$ rationals per circuit. Rank, closure and obstruction queries use direct indexing. A point needs $O(md)$ arithmetic operations. A conflict query scans the circuits. Tutte evaluation traverses all subsets and uses integer powers. The default subset budget is 65,536, or 16 labels. A mask must fit strictly below the bit width of both `size_t` and `uint64_t` for the subset count to fit.
* With $F$ faces and $R$ signed rays, `Fan` takes $O(Rm^2(d+m)+FR\log(F+1)+Fd)$ time and $O(F(d+1))$ stored entries. The default face limit is 100,000. Meet takes $O(R+\log(F+1))$. A gallery takes at most $O(m^2\log(F+1))$ membership work.
* With $N$ chambers, constructing `ChamberAlgebra` also needs $O(N^3)$ elimination and $O(N^2)$ storage. Interpolation and the ordinary product cost $O(N^2)$. General Rees multiplication costs $O((r+1)N^2+(r+1)^2 N)$. A graded action uses $O(N(m+\log N+n_k^2))$ operations.
* Straightening processes each mask at most once, in descending order, with at most $m$ children and logarithmic map operations per child. A product first pairs the sparse input terms. Exterior powers can have exponentially many terms. Induced maps apply the exterior power once per source circuit and basis blade. Aomoto matrices use one reduced product per source blade. Kernel and image computations are cubic in the largest adjacent matrix dimension per grade. Deletion and restriction rebuild two smaller arrangements and use a $d\times(d-1)$ frame.
* Dense routines take an entry budget, default 1,048,576. The chamber inverse accounts for its $N\times2N$ workspace, and `aomoto` limits both the combined saved differentials and each elimination workspace. The byte cost depends on coefficient size. The line calculation enforces the [Smith implementation's](include/morphe/algebra/polynomial_matrix.hpp) limits of 128 rows or columns and polynomial degree 4096, including intermediates. Each Euclidean pivot restart decreases the pivot degree. Verifying the transformations uses cubic matrix products in polynomial operations. Jump extraction uses linear many polynomial products and gcds in the grade dimensions.
* Invalid dimensions, unknown masks or labels, incompatible maps and resource violations throw standard exceptions. There is no numerical tolerance or approximate fallback. The module accepts rational central realizations. Affine offsets, arbitrary abstract oriented matroids, integral torsion, and full multivariate jump-locus decomposition are outside its scope.

## Reproduction

From the Morphe project root, choose a scratch directory in the shell variable `build` and run

```sh
cmake -S . -B "$build" -DMORPHE_CHECKS=ON -DCMAKE_BUILD_TYPE=Release
cmake --build "$build" -j2 --target check_morphe_arrangement check_morphe_orlik_solomon reference_morphe_arrangement
ctest --test-dir "$build" -R '^check_morphe_(arrangement|orlik_solomon)$' --output-on-failure
python3 algebra/tests/arrangement_reference.py "$build/algebra/reference_morphe_arrangement"
```

The [geometry checks](tests/check_arrangement.cpp) and [algebra checks](tests/check_orlik_solomon.cpp) run without Python. The optional [oracle](tests/arrangement_reference.py) drives a [batch executable](tests/arrangement_reference.cpp) and requires Python 3.10+ with SymPy. It never reads the headers. It uses exact Fourier–Motzkin elimination on ternary sign assignments, replacing strict inequalities by unit margins via positive scaling. It also computes Möbius values recursively, evaluates every squarefree chamber monomial, and projects the full exterior algebra by annihilating the span of dependent blades and boundaries of dependent blades. The Leibniz rule ensures those relations span the whole ideal in each degree. Independent quotient coordinates then give one block matrix per grade for SymPy's Smith algorithm.

On Python 3.13.5 with SymPy 1.13.3, seed 70531 gives five fixed cases and 60 randomized cases. The batch checks **12,433 sign assignments, 1,603 feasible faces, 1,405 blades and corresponding indicators, and 457 jump ideals**. This includes repeated opposite normals, nonessential arrangements, zero differentials, lines through the origin and the net-to-triangle family.
