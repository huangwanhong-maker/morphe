# Persistent loops, integral lifts and circular coordinates

A loop in a point cloud suggests a periodic parameter. Three questions matter before interpreting that parameter.

1. At which scales does a particular class survive, and over which field?
2. Can that modular class actually be the reduction of an integer cocycle?
3. If the answer is yes, how does a chosen metric distribute the winding? A smooth phase need not advance uniformly in calendar time.

The C++20 functions below are in `morphe::topology::circular`. Link `morphe::topology`. Incidence signs follow increasing vertex order, phases are rational turns in $[0,1)$, and all algebra uses exact arithmetic. The complex must be finite with the sorted face tables of [`SimplicialComplex`](include/morphe/topology/simplicial.hpp). Sublevel maps are inclusions, with cohomology pulled back by restriction. The integral calculations concern one complex at a time.

## Three worked cases

The square has a persistent class on $[4,8)$ in squared distance. Its four edge resistances sum to two, so the unit-period minimizer has energy $1/2$. The projective plane has an order-two cycle and a dual modulo two. Its lift fails. The seven-vertex torus has two free directions. Adding 307 copies of one to the other gives a poorly aligned input basis.

```cpp
#include <morphe/topology/flag_filtration.hpp>
#include <morphe/topology/torus_coordinates.hpp>
#include <morphe/topology/constructions.hpp>
#include <iostream>
using namespace morphe::topology;
using namespace morphe::topology::circular;

int main() {
  auto [k, f] = flag_filtration(4, std::vector<FlagEdge>{
      {0,1,4}, {1,2,4}, {2,3,4}, {0,3,4}, {0,2,8}, {1,3,8}}, 2);
  auto bars = persistence(k, f, 47);
  if (!verify(k, f, bars) || bars.betti(6) != 1) return 1;
  auto slice = at(k, f, bars, 0, 6);
  auto& x = slice.complex;
  auto result = integer_lift(slice);
  if (!verify_lift(x, slice.cocycle, slice.prime, result)) return 2;
  if (std::holds_alternative<NoLift>(result)) return 3;
  Cochain weights{1, 3, 2, 6};  // edges 01, 03, 12, 23
  auto c = smooth(x, std::get<Cochain>(result), weights);
  if (!verify_circle(x, c, weights)) return 4;
  std::cout << winding(x, c, Simplex{0,1,2,3,0}).str() << " "
            << c.energy.str() << " "
            << interpolate(x, c, Simplex{3,0}, Values{1,1}).str() << "\n";

  auto rp = projective_plane_6();
  auto factors = integral_basis(rp);
  if (!verify_basis(rp, factors)) return 5;
  auto& g = factors.at(0);
  auto obstruction = integer_lift(rp, g.dual, g.order);
  if (!verify_lift(rp, g.dual, g.order, obstruction)) return 6;
  std::cout << std::get<NoLift>(obstruction).divisor.str() << "\n";

  auto torus = torus_7();
  auto basis = integral_basis(torus);
  auto a = basis[0].dual, b = cochain_add(cochain_scale(307, a), basis[1].dual);
  auto pair = reduce_pair(torus, a, b);
  if (!verify_pair(torus, a, b, pair)) return 7;
  std::cout << pair.index.str() << " " << pair.axes[0].energy.str()
            << " " << pair.axes[1].energy.str() << "\n";
}
```

The three output lines are `1 1/2 11/12`, `2` and `1 2 2`. The first records winding, energy and the phase at the midpoint of the edge across the wrap. The last records the index of the input pair and the two reduced energies.

## Field persistence and its certificate

[`persistent_one.hpp`](include/morphe/topology/persistent_one.hpp) specializes [persistent (co)homology duality](https://arxiv.org/abs/1107.5665) and [simplex annotations](https://arxiv.org/abs/1304.6813) to degree one. It uses sparse ordered maps. The full compression scheme of Boissonnat, Dey and Maria is unnecessary for these small examples.

- `persistence(k, f, p)` takes a face-compatible [filtration](include/morphe/topology/persistence.hpp) and prime $2\le p<2^{63}$. The total order is (grade, dimension, simplex index). An edge connecting different components joins the spanning forest. Each other edge is a chord and creates a cochain supported on itself. Store active cochain values by edge.
- On a triangle, evaluate all active cochains on its oriented boundary. If the vector $v$ is nonzero, save the youngest participating cochain $\alpha_q$ and its death. For each other survivor set $\alpha_i\gets\alpha_i-(v_i/v_q)\alpha_q$. Clear the pivot. This keeps all surviving evaluations zero on every processed face.
- `Barcode::bars` follows creator order and retains zero-length pairs for verification. `creator` and `killer` index original edges and triangles. Empty `death` means survival through the supplied filtration. `betti(stage)` counts half-open intervals. Equal-grade tie breaking can affect representatives.
- `at(k, f, bars, j, stage)` verifies the barcode, checks that class `j` is alive and restricts the saved row. The result contains the local two-skeleton, maps `vertices`, `edges` and `triangles` from local to original indices and a dense `cocycle` with residues centered in $(-p/2,p/2]$. Higher-dimensional cells leave $H^1$ unchanged.

**Why the certificate works.** Each saved row vanishes on tree edges, starts with one on its own chord and has no earlier entry. At any prefix, the rows whose creators have appeared restrict to a triangular basis modulo vertex coboundaries on the graph. Rows born later restrict to zero. Each killed row evaluates nontrivially on its own killer and trivially on every earlier face. Thus the killed rows have linearly independent images under coboundary, by a second triangular matrix ordered by killer. All other rows are closed. They form a basis for the kernel at that prefix and agree under restriction for their whole lifetimes. `verify` checks these conditions including distinct killers. It needs no elimination replay. This certifies a decomposition, allowing valid choices of representatives.

## What lifts to the integers?

The universal coefficient theorem identifies $H^1(K;G)$ with $\operatorname{Hom}(H_1(K;\mathbb Z),G)$ since $H_0$ is free ([Hatcher, Theorem 3.2](https://math.uchicago.edu/~farb/algtop2023/Hatcher.pdf#page=102)). An integral class must vanish on torsion. Modulo $m$, a class can detect torsion even when $H^1(K;\mathbb Z)$ is torsion-free. A successful [one-step coefficient lift](operations.md) can still fail at a later step.

### Forest coordinates and Smith factors

[`integral_one.hpp`](include/morphe/topology/integral_one.hpp) chooses a spanning forest in lexicographic edge order. Subtracting the vertex difference obtained by integrating along the trees sets every tree entry to zero. This identifies integral edge cochains modulo exact cochains with values on the chords. Dually, each graph cycle is determined by its chord coefficients. Completing its tree entries by conservation from leaves to roots recovers the full cycle.

Let $A$ be the face-by-chord matrix of coboundary in this gauge. Then $H^1=\ker A$ and $H_1=\operatorname{coker}(A^\mathsf T)$ over the integers. Compute $UAV=D$ using [Smith reduction](../algebra/include/morphe/algebra/smith.hpp) (Newman, *Integral Matrices*, Theorem II.9). For each nonunit diagonal entry $d_i$ and each free column beyond the rank, `integral_basis(k)` returns a `Factor`.

| Member | Construction | Check |
|---|---|---|
| `order` | $d_i$ for torsion, zero for free | Invariant factors and rank by [chain homology](../algebra/include/morphe/algebra/chain_complex.hpp) |
| `cycle` | Row $i$ of $V^{-1}$ completed along the forest | Integer boundary zero |
| `dual` | Column $i$ of $V$ with zero tree entries | Closed modulo $d_i$ or integrally when free, and exact identity pairings with all listed cycles |
| `filling` | Row $i$ of $U$ for torsion, empty when free | Its boundary equals $d_i$ times the cycle |

The filling gives an upper bound on order and the dual forces every annihilating multiple to be divisible by that order. `verify_basis` checks all four conditions. It uses the existing sparse reduction for the group comparison, which also invokes Smith on its residual complex.

### A positive answer or a checkable obstruction

For an integer representative $a$ closed modulo $m\ge2$, including composite $m$, set $r=\delta a/m$. A congruent integral cocycle exists exactly when $Ax=r$ has an integer solution. The rational system is consistent because $a/m$ works before gauge fixing. The only possible obstructions are failures of $d_i\mid (Ur)_i$.

- On success, `integer_lift(k, a, m)` returns the `Cochain` $z=a-mx$ after solving in Smith coordinates and restoring zero tree entries of $x$. It returns $a$ immediately if already closed. `integer_lift(slice)` uses the field prime.
- On failure, the `NoLift` alternative gives a divisor $d_i>1$ and the corresponding row $w$ of $U$ as a two-chain. Its boundary vanishes modulo $d_i$ on **all** edges, as every edge cochain is equivalent modulo a gradient to a chord cochain. Yet $\langle w,r\rangle$ is nonzero modulo $d_i$, contradicting the existence of $x$.
- `verify_lift` checks closure and congruence or those two obstruction properties directly. Changing a representative by a modular gradient cannot remove the obstruction, since the vertex values defining the gradient also lift to integers.

On the Moore space with relation $x^9$, the class evaluating to one on $x$ lifts from modulo three to modulo nine. The marked disc has boundary $9x$ and pairs with $r$ to give three, providing the obstruction modulo nine.

A chosen lift can wind multiple times. `periods(k, z)` returns its fundamental graph periods, and `content` takes the nonnegative gcd. Zero means exact. `primitive(k, z)` divides the gauge-fixed periods by their gcd and rejects the exact case. The kernel of $A$ is saturated, so division preserves closure. This operation can **change the modular class**. It is always explicit. Multiple lifts can differ by $m$ times another integral cocycle, and the Smith solution need not minimize energy among such choices. See [Gaukstad, Nordal and Thaule (2025)](https://arxiv.org/abs/2509.16102) for coefficientwise lifting and winding reduction.

## A harmonic representative with known winding

[`circle_coordinates.hpp`](include/morphe/topology/circle_coordinates.hpp) implements a weighted version of the smoothing step of [de Silva, Morozov and Vejdemo-Johansson (2011)](https://doi.org/10.1007/s00454-011-9344-x). For an integral cocycle $z$, let $B$ be the edge-by-vertex incidence matrix (head minus tail), and $W$ a diagonal matrix of positive integer conductances. `smooth(k, z, weights)` uses unit weights when omitted. Rational weights can be scaled to integers by a common denominator, which multiplies the energy by the same factor.

$$
h=z+Bu,\qquad E=h^\mathsf T W h,\qquad B^\mathsf T W B u=-B^\mathsf T W z.
$$

Ground the smallest vertex in each component at zero. This makes the restricted Laplacian positive definite, since a function with zero differences is constant on each component. Solve the augmented system by fraction-free Bareiss elimination and rational back substitution ([Bareiss 1968, equations 2.4–2.6](../algebra/include/morphe/algebra/determinant.hpp)). Return `cocycle`, `potential` $u$, `phase` $u\bmod 1$, `increments` $h$, `multiplicity` and `energy`. The pinned roots fix otherwise arbitrary phase offsets. Components have no common origin specified by topology.

`verify_circle` checks these identities and $B^\mathsf T W h=0$. For any perturbation $v$, the energy difference is then exactly $\|Bv\|_W^2$. This proves optimality without solving the system again. Changing $z$ by an integral vertex difference leaves phases and increments invariant.

- `winding(k, c, walk)` sums signed increments along a closed vertex walk, including the final edge back to the first vertex. It equals the pairing with the integral cocycle. A five-turn square can have exactly the same vertex phases as a one-turn square.
- `interpolate(k, c, vertices, weights)` takes distinct vertices of a single simplex and nonnegative rational masses with positive sum. Normalize to barycentric weights $\lambda_i$. Return $(\mathrm{phase}_b+\sum_i\lambda_i h_{bi})\bmod 1$ with the first vertex as base $b$. Signed triangle closure makes this independent of the base. On edges it preserves increments that exceed half a turn. Both queries assume a valid coordinate table for the supplied complex. Verify imported tables first.

## Two circular coordinates

[Scoccola et al.](https://arxiv.org/abs/2212.07201) reduce geometric correlation using lattice reduction. [`torus_coordinates.hpp`](include/morphe/topology/torus_coordinates.hpp) implements the exact rank-two case. `reduce_pair(k, a, b, weights)` smooths the two integral inputs in the same metric. It computes the gcd of all two-by-two minors of the pair of period vectors, the second [determinantal divisor](https://arxiv.org/abs/1602.00166). Zero means rational dependence modulo gradients. A positive value `index` is the index in the primitive closure of this pair, since the integral cohomology lattice is saturated in chord coordinates. Individual primitive classes can span a proper sublattice, for example $(1,1)$ and $(1,-1)$.

The two-dimensional Gauss algorithm orders the axes by squared norms $A\le B$ and computes the overlap $C$. If $2|C|>A$, subtract the nearest integer to $C/A$ times the first axis from the second. Round half ties towards positive infinity. Update the cocycles, potentials, increments and change of basis together. Each shear strictly decreases total energy, and energies lie in a fixed discrete rational subgroup for this input. Thus the iteration terminates. Each swap or shear is unimodular, preserving the input lattice.

`verify_pair` checks the integer basis change with determinant $\pm1$, both harmonic certificates, the index and the inequalities $A\le B$, $2|C|\le A$. To see why this gives successive minima in the supplied rank-two lattice, write a vector with coordinates $(i,j)$ in the output basis. For $j=0$ every nonzero vector has squared norm at least $A$. For $|j|=1$ the lower bound is $B+A(i^2-|i|)\ge B$. For $|j|\ge2$ completing the square gives the lower bound $j^2(B-C^2/A)\ge3B$. The displayed axes attain both bounds for successive minima.

*Caveat.* These are directions in the chosen subgroup. A pair of coordinates does not establish a torus-shaped source, injectivity, orthogonality or statistical independence. Even a wedge of two circles admits such a pair. [Grande and Meila (2026 preprint)](https://arxiv.org/abs/2607.08230) approach interpretation through a dictionary of measured angles. The examples here use direct comparisons after fitting. No sampling-density correction or continuum consistency is asserted for the unit graph weights.

## Historical observation check

The [R `co2` series](https://search.r-project.org/R/refmans/datasets/html/co2.html) contains monthly Mauna Loa concentrations from Keeling and Whorf, January 1959 through December 1997, on the historical SIO scale. Revisions of the observations may differ. February–April 1964 were interpolated in that series and lie outside every window used here.

The optional [Python comparison](tests/season_reference.py) parses the checksum-pinned data as text. With $c_t$ in hundredths of a ppm, form

$$
z_t=24c_t-c_{t-6}-c_{t+6}-2\sum_{j=-5}^5c_{t+j},\qquad x_t=(z_t,z_{t-3}).
$$

This subtracts a centered annual moving average and scales by 24. The 36 landmark pairs cover 1980–1982. The 72 held-out pairs cover 1990–1995. The required raw-data windows are disjoint. The annual filter and quarter-year delay encode prior seasonal knowledge, and the filter looks six months forward. The exercise measures retrospective recovery, with no claim of forecasting or independent discovery of the period.

1. [The executable](examples/season.cpp) grades all landmark edges by squared Euclidean distance and fills flag triangles at the maximum boundary grade. It computes persistence over $\mathbb F_{47}$ and selects the longest positive interval in these grades, resolving ties by creator order. Squaring distances preserves ordering and changes interval lengths.
2. Among 595 pairs, one has positive lifetime, $[27505829,128982730)$. At the lower integer midpoint 78244279 the two-skeleton has 252 edges and 867 triangles. Its verified lift has multiplicity one and the unit-weight energy is $21470674896165312/8551908457526527$.
3. For each held-out pair, visit landmarks strictly inside that squared radius in increasing distance then index order. Keep each if it still forms a simplex with those already chosen. Stop at three. Interpolate with weights equal to the stage minus squared distance. Empty support yields `missing`. This local rule can jump as the chosen simplex changes. It covers all 72 queries here.
4. Independently reduce signed triangle boundaries by columns over $\mathbb F_{47}$. Build a geometric cocycle by counting clockwise crossings of the positive horizontal ray. Check closure, equality with the program's lift up to an integral vertex difference and gcd of periods using a separate spanning tree. Solve the grounded system in SymPy from this geometric cocycle. Compare **every** rational landmark phase, energy and held-out phase, using the last support vertex as interpolation base.
5. For evaluation only, use the calendar labels of nearest landmarks. Circular distance is $\min(|a-b|,1-|a-b|)$. Keep all tied labels. Compare to nearest landmarks in the original lag-pair plane and to a constant-speed clock anchored at January 1980 with direction determined by February 1980. The latter rounds signed turns times twelve to the nearest month, with ties to even.

| Readout | Unique month labels | Exact matches over possible tie choices | Within one month under every tie choice |
|---|---:|---:|---:|
| Nearest circular phase | 66 | 66–72 | 72 |
| Nearest lag pair | 72 | 71 | 72 |
| Constant speed | 72 | 6 | 36 |

All six June queries tie between May and June. An earliest-index tie break happens to be right six times. Reporting a single perfect score would hide that ambiguity. The lag-pair baseline already locates the month well. The constant-speed result illustrates how unevenly the graph distributes the winding. Samples share moving-average windows and the counts have no independent-trial interpretation.

## Costs and failure modes

Write $V,E,F$ for vertex, edge and triangle counts, $c$ for connected components, $g=E-V+c$ for chord count and $n=V-c$. All procedures terminate for finite valid inputs within available resources. Costs below count arithmetic operations, excluding shared validation of the simplicial tables and construction of any input filtration. Arbitrary precision bit costs grow with coefficient size.

| Operation | Work and storage |
|---|---|
| Persistence | Sort $N=E+F$ events in $O(N\log(2+N))$. A triangle touches at most three edge annotations of length at most $g$. Each of at most $g$ pivots scans $E$ edges and may update $g$ entries on each. With ordered maps the extra worst-case cost is $O((Fg+Eg^2)\log(2+g))$ plus forest operations and $O(V+N+Eg)$ storage. Verification skips the pivot updates. `at` verifies the whole certificate on every call. |
| Periods and primitive direction | Forest construction and integration take near-linear graph work and linear storage, plus a gcd scan. |
| Basis and lift | The Smith step stores $O(F^2+g^2)$ integers. Each pivot pass searches a remaining rectangle, and each elementary row or column update with transforms costs $O(F+g)$. Remainders decrease the pivot until divisibility holds. Pass counts and coefficient growth depend on the matrix. Basis output costs up to $O(g(E+F))$ entries. Lift verification needs linear chain work, while basis verification also uses standard homology and up to $O(g^2 E)$ pairing work. |
| Smoothing | $O(E+n^3)$ arithmetic and $O(V+E+n^2)$ storage. Verification is linear apart from forest construction, coboundary lookups and exact arithmetic. Walking or interpolating uses one edge lookup per step, with an extra sorted simplex lookup for interpolation. |
| Pair reduction | Two solves, $O(g^2)$ minors and $O(V+E)$ per shear. Verification checks two circles and recomputes the index. |

`integer_lift`, `integral_basis`, `smooth` and `reduce_pair` take a final `max_entries`, default 1,000,000, limiting each dense work matrix. The Smith step needs room for the larger of $F^2$ and $g^2$ entries, and the grounded solve needs $n(n+1)$. The limit excludes sparse tables, returned generators, coefficient bit lengths and `verify_basis`'s independent homology computation. Complete flag two-skeleta already need cubic storage in the point count. Use small complexes or a justified landmark construction, for example [Perea's sparse circular coordinates](https://arxiv.org/abs/1809.09269), for larger studies.

Invalid shapes, fields, cochains, walks or weights throw `std::invalid_argument`. A zero primitive direction or dependent pair throws `std::domain_error`. Exceeding the storage budget throws `std::length_error`. A mathematical lift obstruction is a result. Verifiers return false on a bad certificate for a valid problem and may throw for malformed input data.

## Reproduction

From the Morphe root, use an ignored build directory for the binaries and optional data. The four checks require only C++20. They cover 1,800 direct rank comparisons on random filtrations, binary pairings against cellular persistence, composite and large moduli, marked relators, arbitrary-precision gradient changes, exact orthogonality, interpolation across wraps, negative certificates and short-vector enumeration on weighted tori.

```sh
b=build/circular
cmake -S . -B "$b" -DMORPHE_CHECKS=ON -DCMAKE_BUILD_TYPE=Release
cmake --build "$b" --parallel 2 --target check_morphe_persistent_one \
  check_morphe_integral_one check_morphe_circle_coordinates \
  check_morphe_torus_coordinates example_morphe_season
ctest --test-dir "$b" --output-on-failure \
  -R '^check_morphe_(persistent_one|integral_one|circle_coordinates|torus_coordinates)$'
printf '4\n0 0\n2 0\n2 2\n0 2\n1 0\n4 4\n' | "$b/topology/example_morphe_season"
```

The standalone planar example reads a count of 4–128 landmarks, then that many integer pairs and optional query pairs until EOF. Coordinates must be in $[-10^7,10^7]$ and grades must fit `size_t`. The final two sample records for the square give `1/8` and `missing`. A missing positive interval or verified integer lift stops the example.

For the optional independent check use Python 3.10+ with SymPy (tested with 1.13.3). The R source is read as data without execution. The script verifies SHA-256 `93d32de94b845ab30f73740e87db6df3725664bdaa2847f5a8c50132cf68ca01` before parsing.

```sh
curl --fail --location --output "$b/co2.R" \
  https://raw.githubusercontent.com/wch/r-source/R-4-5-branch/src/library/datasets/data/co2.R
python3 topology/tests/season_reference.py --data "$b/co2.R" \
  --executable "$b/topology/example_morphe_season"
```
