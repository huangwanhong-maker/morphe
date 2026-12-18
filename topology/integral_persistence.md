# Integral persistence and spectral sequences

## 1. A perimeter can survive with index two

Wrap a rectangular strip around a cylinder and glue its ends. A half-twist gives a Möbius strip. The perimeter of the Möbius strip winds twice around its core. Its image in first homology has rank one over $\mathbb Z$, vanishes over $\mathbb F_2$ and has rank one over every field of odd characteristic. The inclusion carries more information than the two endpoint Betti numbers.

[The worked experiment](examples/integral.cpp) assembles four rectangles, each divided into two triangles. Include the perimeter first, then all other edges, then the triangles. [The construction](examples/integral_cases.hpp) uses the existing simplicial-to-CW conversion and identifies perimeter edges by counting incident triangles.

| Surface | $H_1$ at the three prefixes | Perimeter image in the surface | Cokernel | Free integral intervals |
|---|---|---|---|---|
| Cylinder | $\mathbb Z^2,\mathbb Z^9,\mathbb Z$ | $\mathbb Z$ | $0$ | One $[10,\infty)$, one $[10,30)$, seven $[20,30)$ |
| Möbius strip | $\mathbb Z,\mathbb Z^9,\mathbb Z$ | $2\mathbb Z$ in a core basis | $\mathbb Z/2$ | Impossible |

On the Möbius strip both adjacent cokernels are free. The obstruction appears in the **composite**. The calculation returns a cycle $z$, an earlier cycle $u$, a filling $b$ and a modular functional proving that $2z=u+\partial b$ and that $z$ itself cannot be inherited modulo boundaries.

The following smaller CW presentation exhibits the same index-two phenomenon. Its two loops are $a,b$. The face at time 30 imposes $a=2b$. Link `morphe::topology` and compile as C++20.

```cpp
#include <morphe/topology/integral_intervals.hpp>
#include <morphe/topology/spectral_sequence.hpp>
#include <iostream>

int main() {
  using namespace morphe::topology;
  using namespace morphe::topology::integral;
  CWComplex x;
  x.vertices = 1;
  x.edges = {{0, 0}, {0, 0}};
  x.faces = {{0, {{0, 1}, {1, -1}, {1, -1}}}};
  Filtration f{{10}, {10, 20}, {30}, {}};
  FilteredChains c(x, f);
  Persistence h(c, 1);
  auto a = h.arrow(c.prefix(10), c.prefix(30));
  if (!h.verify_arrow(1, 3, a.matrix, a.map.relation_witness())) return 1;
  auto answer = decompose(h);
  if (!verify(h, answer)) return 1;
  const auto& o = std::get<Obstruction>(answer);
  std::cout << o.from << ' ' << o.to << ' ' << o.order.str() << '\n';
  auto limit = stable(h, 2);
  if (!verify(limit)) return 1;
  std::cout << limit.source.group.invariants().torsion.at(0).str() << '\n';
}
```

The first line prints `1 3 2`. The second prints `2`, from the stable filtration quotient introduced at prefix two. Total first homology of this example is infinite cyclic.

## 2. Filtered chains and coordinate conventions

[`FilteredChains`](include/morphe/topology/filtered_chains.hpp) represents a finite increasing filtration of a nonnegative chain complex of finite-rank free abelian groups. All maps act on columns and $BA$ applies $A$ first. Integral values use [Morphe integers](../arithmetic/). Choose either input form.

* `FilteredChains(x, f, events)` takes a `CWComplex` and its `Filtration`. For a simplicial complex use `x.cw()`. The constructor checks attaching paths including cancelling steps, loop endpoints and base vertices. Above dimension two, the input records cellular incidences only, so the checks concern the filtered chain complex.
* `FilteredChains(chains, grades, events)` takes an `algebra::ChainComplex` and one label per generator ordered by dimension. The sparse differentials must have sorted, distinct, nonzero entries, square to zero and preserve sublevels. With this input the filtration concerns chains directly.

The optional `events` argument is a strictly increasing list containing every supplied label. By default it is the sorted list of distinct labels. Equal labels enter together. **Indices for computations are prefix numbers** $p=0,\ldots,m$. The complex $F_0$ is empty and $F_p$ includes all events through `events()[p-1]` for $p>0$. Use `prefix(label)` to convert a threshold and `Persistence::at_label` to look up the corresponding homology. No numeric label is reserved for infinity.

An extra grid event can leave every chain group unchanged. This repeats a level of the persistence diagram and can change the page number of a higher differential. Preserve the grid when comparing filtrations.

`basis(k,p)` selects the active cells inside the final chain group. `boundary(k)` is the full integer differential. `cycles(k,p,q)` gives an integral basis of $\{x\in F_p C_k : \partial x\in F_q C_{k-1}\}$. It removes the boundary constraints already in $F_q$ and takes the integer kernel by Hermite reduction. At $q=0$ these are the cycles $Z_p$.

## 3. Persistent groups and witnesses

[`Persistence(c,k)`](include/morphe/topology/integral_persistence.hpp) stores a presentation $H_i=Z_i/B_i$ at every prefix, where $B_i=\partial F_i C_{k+1}$. Each `level(i)` is an [integral presentation](../algebra/include/morphe/algebra/chain_maps.hpp). Its `cycles` columns form an integral cycle basis $C_i$ in original cell coordinates. Its `group` is $\mathbb Z^{\mathrm{cols}(C_i)}/\operatorname{im}R_i$, with the active incoming boundaries expressed as columns of $R_i$. Use `group.invariants()` for the free rank and nonunit Smith factors. A basis for the cycle lattice may have boundary relations, so its column count alone gives no Betti number.

For $i\le j$, `arrow(i,j)` returns both the exact coordinate matrix $A$ and a [homomorphism of presented groups](../algebra/include/morphe/algebra/integer_modules.hpp). `verify_arrow` checks the two identities

$$
C_j A = C_i, \qquad A R_i = R_j W,
$$

where $W$ is `map.relation_witness()`. The kernel, image and cokernel of `map` are respectively

$$
(Z_i\cap B_j)/B_i,\qquad
(Z_i+B_j)/B_j,\qquad
Z_j/(Z_i+B_j).
$$

Use `map.kernel().group` and its `inclusion` matrix for the kernel. Image generators use source coordinates. The cokernel uses target coordinates. These presentations retain the integral embedding when the image has nonunit index.

For a single cycle column $z$ in **original cell coordinates**, `order(p,z)` returns an optional order $n$, a filling if finite, and dual rows acting on cycle coordinates. A finite order has $\partial b=nz$ with $b$ supported by $F_p$. Each modular row annihilates $R_p$ modulo its modulus $d$. If its value on the cycle is $v$, then $d/\gcd(d,v)$ divides the true order. `verify_order` checks that the least common multiple of those lower bounds equals $n$. The zero class has order one. Infinite order uses a nonzero pairing with an integral row vanishing on all relations. This also handles elements such as $2$ in $\mathbb Z/4$ whose order is smaller than their detecting modulus.

## 4. Birth and death subquotients

Fix a birth prefix $i>0$. Inside its cycle lattice put $J=Z_{i-1}$ and $K_j=Z_i\cap B_j$ for $i\le j\le m$. Set $K_\infty=Z_i$. For $j>i$ define

$$
D_{i,j}=(K_j+J)/(K_{j-1}+J)
       \cong K_j/[K_j\cap(K_{j-1}+J)],
$$

using $m$ as the predecessor of infinity. `piece(i,j)` returns the right-hand presentation with representatives in $K_j$. Use `piece(i,{})` for infinity. In this presentation `cycles` spans the indicated numerator and `group.relations()` describes the quotient. Its relations may include older cycles. To obtain an actual filling of a dying generator use `level(j).filling(z)` in active incoming-cell coordinates, then multiply by `c.basis(k+1,j)`.

These pieces record successive quotients, including torsion. On a loop capped by a face of degree two the subgroup of dying multiples is $2\mathbb Z$, and $\mathbb Z/2$ survives. A free interval for the dying multiples plus an independent surviving torsion interval would give the wrong original group.

### 4.1. A free interval basis or an obstruction

[`decompose(h)`](include/morphe/topology/integral_intervals.hpp) decides whether this **finite one-parameter diagram** is a direct sum of intervals with fiber $\mathbb Z$ and identity maps along their support. It uses the [free-cokernel criterion of Luo and Henselman-Petrusek](https://arxiv.org/abs/2310.07971). Check every composite, including those from the empty prefix, which test pointwise freeness.

* A nonunit Smith factor $d$ of $[A\ R_j]$ yields an `Obstruction`. The cycle $z$, inherited cycle $u$, and filling give $dz=u+\partial b$. A dual row is one on $z$ modulo $d$ and zero on boundaries and on older cycles. Hence $z$ has order exactly $d$ in the cokernel. The verifier uses lattice membership and direct pairings.
* Otherwise choose Smith lifts of a basis of each $D_{i,j}$. For finite $j$ these are actual cycles killed in $F_j$, and their fillings are returned in the original cells. `Barcode` records half-open prefix intervals with an optional death. `verify` tests support, boundaries, fillings and the active basis at every prefix. It requires index **one** in the full cycle lattice after adjoining the boundary basis. Thus a rational basis with an integral index defect fails.

*Justification.* A sum of free intervals has free cokernels. Conversely, for $j\ge i$ the quotient $Z_i/(K_j+J)$ embeds into $H_j/\operatorname{im}(H_{i-1}\to H_j)$, a free group under the tests. Thus each $D_{i,j}$ is free, being a subgroup of the preceding such quotient. Free quotients split, so the chosen lifts give a basis adapted to the death filtration modulo older classes. At each prefix $t\ge i$, the lifts still alive form a basis of $\operatorname{im}(H_i\to H_t)/\operatorname{im}(H_{i-1}\to H_t)$. Induction on birth gives the entire active basis. The representatives remain the same chains until their deaths, so the bases intertwine all structure maps. The intervals are intrinsic up to permutation. The representative choices generally are not unique.

## 5. Homological spectral sequences

[`term(c,r,p,k)`](include/morphe/topology/spectral_sequence.hpp) presents $E^r_{p,k-p}$. The final index in the C++ call is **total degree** $k$. The differential lowers $k$ by one and $p$ by $r$. Extend $F_j$ by zero below the filtration and by the full chain complex beyond it. Following the [filtered chain complex construction](https://drewkh.folk.ntnu.no/MA3408/the-spectral-sequence-of-a-filtered-chain-complex.html), put

$$
Z^r_{p,k}=\{z\in F_p C_k:\partial z\in F_{p-r}C_{k-1}\}.
$$

Page zero is $F_p C_k/F_{p-1}C_k$. For $1\le r\le m$,

$$
E^r_{p,k-p} =
\frac{Z^r_{p,k}}
     {Z^{r-1}_{p-1,k}+\partial Z^{r-1}_{p+r-1,k+1}}.
$$

`page(c,r,p,k)` returns the preceding, central and following presentations along the differential, plus both maps. The numerator columns need only satisfy the stated filtration drop. Apply the actual boundary to get the next numerator coordinates. Both arrows descend through the denominators, and the implementation checks their composite is zero. A differential's `map.image()` retains finite parts invisible to a rational rank.

`turn(c,r,p,k)` compares the next page with the homology of this three-term window. The source presentation is $E^{r+1}$ by the formula. The target uses the integer preimage of the kernel of the outgoing map, modulo the central relations and the incoming image. The forward map uses the same chain representatives. The backward map lifts generators through the forward map and can correct an old representative by lower terms. `verify(comparison)` checks the supplied presentations and maps for the forward chain identity, preservation of relations and both inverse identities modulo relations.

*Example.* In [`correction()`](examples/integral_cases.hpp) the early loop $a$ has prefix 1. A loop $b$ and a face $w$ with $\partial w=b$ enter at prefix 2. A face $y$ with $\partial y=b+3a$ enters at prefix 3. On page zero $w$ cancels $b$. On page one the class of $y$ has zero outgoing differential, but the chain $y$ itself still has a boundary term at prefix 2. The backward comparison produces $y-w$. Its boundary $3a$ gives $d^2$ with cokernel $\mathbb Z/3$. Inserting two empty events between the same cell births in the example moves this differential to $d^4$.

### 5.1. The extension problem

At $r=m$ all outgoing and incoming differentials vanish. The numerator is $Z_p$ and the denominator $Z_{p-1}+(Z_p\cap B_m)$. Thus `stable(h,p)` compares the last page to `h.piece(p,{})`, the successive quotient in the filtration of the final homology group by the images of earlier levels.

In [`extension()`](examples/integral_cases.hpp) impose $2a=0$ at prefix 1 and $a=2b$ at prefix 2. Both stable pieces have order two. The final group is cyclic of order **four**, with $a$ represented by twice the generator. Simply adding the two stable groups would lose that extension. Keep the persistence arrows and their representatives when recovering total homology.

## 6. Filtered chain maps and cone sequences

[`FilteredMap(source,target,components)`](include/morphe/topology/filtered_maps.hpp) takes one matrix per degree through the larger dimension. It checks a common event grid, chain-map identities and preservation of sublevels. `homology(p,k)` and `spectral(r,p,k)` return exact induced arrows. If two complexes use different labels, construct both on the union of the two event grids.

For $f:A\to B$, `cone()` uses the [mapping cone construction](https://math.mit.edu/~hrm/palestine/weibel/01-chain_complexes.pdf#page=19) in [Morphe algebra](../algebra/include/morphe/algebra/chain_maps.hpp). At every prefix the degree-$k$ chains are $B_k\oplus A_{k-1}$ with $\partial(b,a)=(\partial b+fa,-\partial a)$. `sequence(p,k)` constructs and checks

$$
H_k(A)\longrightarrow H_k(B)\longrightarrow H_k(\operatorname{Cone}f)
\longrightarrow H_{k-1}(A)\longrightarrow H_{k-1}(B).
$$

`exact` checks exactness at the three internal terms of the displayed sequence. It compares both integral lattices after pulling the image and kernel back to the generator lattice, including all relations. A degree-three circle map contributes a cyclic cokernel of order three. Multiplying its matrix by two preserves rational ranks but spoils exactness in the unchanged sequence.

[`check_filtered_maps.cpp`](tests/check_filtered_maps.cpp) reuses the [filtered Morse contraction](filtered_morse.md) of a triangulated projective plane. Pass `m.reduced`, `m.stages` and the original event list to `FilteredChains`. Convert the projection and inclusion components with `.dense()`. The tests check naturality on homology and commutation with differentials, page isomorphisms from page one onward, and acyclicity of the projection cone. This is also a way to move generators of a small Morse model back to original cells.

## 7. Scope, cost and literature

* [Zomorodian and Carlsson](https://doi.org/10.1007/s00454-004-1146-y) give the classical algebraic treatment of finite persistence over fields. The [existing field routines](include/morphe/topology/persistence.hpp) are appropriate when only a field barcode is needed. Reduction modulo a prime may lose a nonprimitive image or gain classes from torsion one degree below. [Obayashi and Yoshiwaki](https://doi.org/10.1007/s00454-023-00544-7) relate field dependence to torsion in relative homology.
* [Romero, Rubio and Sergeraert](https://arxiv.org/abs/cs/0602064) compute spectral sequences and their maps with effective homology. [Romero, Heras, Rubio and Sergeraert](https://arxiv.org/abs/1403.7086) develop the connection with persistence over the integers. Here all chain groups and filtrations must be finite.
* The [finite PID criterion](https://arxiv.org/abs/2310.07971) and [its extension to infinite index sets, revised in 2026](https://arxiv.org/abs/2511.07614) explain the need to inspect all composites and, under torsion-freeness hypotheses, the relation to independence from the coefficient field. The construction here uses successive subquotients and dense normal forms. [Upegui Keagy's 2026 preprint](https://arxiv.org/abs/2602.13560) studies projective constant decompositions over Noetherian rings and more general indexing shapes. The implementation covers ordinary increasing integral filtrations. An obstruction rules out the specified free intervals only.
* For changing simplicial complexes over a field see [zigzag persistence](zigzag.md). For degree-one modular cohomology lifts, torsion pairings and harmonic coordinates see [integral loops](circular.md).

*Cost.* These are small exact calculations. Every matrix operation is finite-dimensional. The underlying Hermite and Smith reductions use terminating Euclidean steps, with coefficient growth dependent on input and pivot choices. With $m$ events and maximal chain width $w$, storing the diagram in one degree takes $O(mw^2)$ integer slots. A pair query, a page window and a page turn each use a bounded number of reductions and matrix products of dimensions $O(w)$. Interval decomposition uses $O(m^2)$ such calculations. Entry growth can make dense transforms expensive even when input entries are small. The estimates count reductions, with no polynomial bit-cost guarantee.

The limits are 384 generators per chain degree, 256 events and a storage estimate $3(m+1)(n_k+n_{k+1})^2\le12{,}000{,}000$ for a cached persistence diagram. The same width limit applies to mapping cones. Above these sizes consider first applying a filtration-preserving reduction. Invalid shapes, noncanonical sparse columns, increasing differentials and invalid prefixes throw before the corresponding calculation. The methods require no primality assumptions or floating-point tolerances.

## 8. Reproduction and independent comparisons

Run in the Morphe repository root. The C++ checks require no other library. The last command adds an optional independent SymPy calculation.

```sh
out=build/integral
cmake -S . -B "$out" -DCMAKE_BUILD_TYPE=Release -DMORPHE_CHECKS=ON
cmake --build "$out" -j2 --target check_morphe_integral_persistence \
  check_morphe_integral_intervals check_morphe_spectral_sequence \
  check_morphe_filtered_maps example_morphe_integral
ctest --test-dir "$out" --output-on-failure \
  -R '^check_morphe_(integral_persistence|integral_intervals|spectral_sequence|filtered_maps)$'
"$out/topology/example_morphe_integral"
python3 topology/tests/integral_reference.py "$out/topology/example_morphe_integral"
```

[`integral_reference.py`](tests/integral_reference.py) independently builds both strips, the nonsplit extension, two grids for the corrected face, a four-dimensional projective space and a degree-three mapping cone. For a matrix $A$, it computes the column Hermite basis of the graph lattice $\binom{I}{A}$. The columns with zero lower block generate the full integer kernel. The reference uses lattice sums and intersections in **ambient chain coordinates**, recovers relation coordinates by exact rational linear algebra with integrality checks and obtains invariant factors with SymPy. It reads only group invariants from `--audit`.

The comparison matches 1,536 groups, 57 containing torsion, under SymPy 1.13.3 and 1.14.0. Each of the kernel, image, cokernel and birth/death comparisons contributes 192 groups. Each of the spectral term and differential image comparisons contributes 384. Further C++ checks cover invalid and altered witnesses, arbitrary-size integer orders, 60 known interval diagrams disguised by unimodular changes and 640 spectral terms with known differentials after changes of chain bases. Tests on particular inputs complement the explicit certificate checks.
