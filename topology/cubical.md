# Cubical filtrations and certified bottleneck distance

*Draft. C++20, target `morphe::topology`.*

Consider a square ring with a centre that enters late. There is one loop until the centre joins. If the centre is never observed, the loop persists to the end. A missing value and a high measurement have different meanings.

```cpp
#include <morphe/topology/cubical.hpp>
#include <morphe/topology/bottleneck.hpp>
#include <iostream>

int main() {
  using namespace morphe::topology;
  using Grid = CubicalFiltration;
  std::vector<Grid::Stage> values(9, 0);
  values[4] = 5;
  Grid a({3,3}, CubicalSamples::top_cells, values);
  values[4] = 8;
  Grid b({3,3}, CubicalSamples::top_cells, values);
  const auto x = a.diagram(), y = b.diagram();
  const auto proof = bottleneck(x,y);
  if (!verify_bottleneck(x,y,proof) || !proof.distance) return 1;
  std::cout << x.betti(1,4) << " " << x.betti(1,5) << "\n";
  std::cout << proof.distance->whole << (proof.distance->half ? ".5" : "") << "\n";

  values[4] = std::nullopt;
  Grid punctured({3,3}, CubicalSamples::top_cells, values);
  return !punctured.inclusion_into(a) || bottleneck(x,punctured.diagram()).distance.has_value();
}
```

The program prints `1 0` and `3`. The two finite loops match at cost 3. Discarding them both costs 4, half the longer lifetime. With the centre missing, the discrepancy in the number of essential loops forces the distance to infinity.

## What each sample represents

[`CubicalFiltration`](include/morphe/topology/cubical.hpp) uses the V and T constructions of [Bleile, Garin, Heiss, Maggs and Robins](https://arxiv.org/abs/2102.11397). Pass the sample counts along one to six axes, the sample placement, and flattened nonnegative integer stages. The last axis varies fastest. Optionally specify one periodicity flag per axis. All axes are open by default. Empty axes, bad counts and invalid flags throw. Products and lattice extents are checked for overflow.

| Placement | Admission rule | Consequence in two dimensions |
|---|---|---|
| `vertices` | A cube requires every vertex. Its stage is their maximum. | Two diagonal samples alone remain disconnected. |
| `top_cells` | Insert each observed closed cube with all its faces. A shared face enters at the minimum stage of its observed cofaces of top dimension. | Diagonal pixels meet at the shared corner. |

Missing top cells contribute no faces. A neighboring present cell still contributes the shared edge. Missing vertices suppress every incident cube. Every `size_t` value, including the maximum, is a legal stage. Infinity is represented by a missing death. No finite stage substitutes for absence.

An open axis has one extra lattice vertex in the T construction. In both constructions a periodic axis has as many vertices as samples. A single periodic site has a loop. With two periodic sites there are two different edges. Treating this as a simple graph could erase a cycle. A wrapped axis is appropriate only when the ends are identified by the geometry of the observations.

### Chains and inclusions

Each `Cube` is identified by a lattice origin and a bit mask of its axes. Bit zero is the first coordinate. Within a dimension the basis order is mask, then origin. Use `cube(k,i)` followed by `coordinates(origin)` to locate a creator. The killer of a class in degree $k$ is in degree $k+1$. Ties at a stage can change a representative without changing the interval multiset.

The orientation is the product of positively directed intervals in increasing axis order. The boundary is

$$
\partial c=\sum_{r=0}^{k-1}(-1)^r(c_r^+-c_r^-).
$$

This is the cellular product rule in [Hatcher, *Algebraic Topology*, `3.B](https://pi.math.cornell.edu/~hatcher/AT/AT.pdf). Edges retain their endpoints and squares retain their attaching words, including repeated edges. Coincident upper and lower facets cancel in the higher integer boundaries. `complex().validate()` checks closed words and $\partial^2=0$. `diagram()` uses the [cellular persistence reduction](include/morphe/topology/persistence.hpp) over $\mathbb F_2$, omitting zero-length intervals by default.

For two filtrations of subcomplexes of the same lattice, `a.inclusion_into(b)` gives the identity on every source cube, with the basis index in the target and the least nonnegative shift

$$
\delta=\max\bigl(\{0\}\cup\{s_b(c)-s_a(c):c\in A\}\bigr).
$$

The orientation and boundary are unchanged, so the map commutes with the boundary and carries $A_t$ into $B_{t+\delta}$. The formula is necessary at the birth of each cell. Shifts are mathematical integers. Computing the difference never requires adding the shift to a machine-sized stage. Missing target cells yield `nullopt` and incompatible lattice shapes or periodicity throw. Composing the maps adds their shifts and can overestimate the minimum shift of the composite.

On the same support, if every sample changes by at most $r$, each cell's minimum or maximum changes by at most $r$. Thus both shifts are bounded by $r$ and the bottleneck distance is at most $r$ by [persistence stability](https://doi.org/10.1007/s00454-006-1276-5). For this application one can subdivide the cubes and extend the face grades linearly over flags. Each sublevel retracts onto its admitted subcomplex. Changing the mask removes the common-support premise. Equal diagrams also do not certify that the features occurred in the same places.

### Cost and limits

For $N$ samples, $d$ axes and $C$ admitted cells, the T construction visits each cell and each immediate face. The V construction tests pairs of opposing faces by deleting the lowest set bit. Each present face induces at most $d$ such tests. Ordered dictionaries give $O(dN+dC\log(C+2))$ construction time and $O(dC+d)$ auxiliary and output storage. Full boxes can already contain a factor exponential in $d$. The inclusion merge costs $O(C_A+C_B+d)$. The general persistence reduction takes at most cubic time and quadratic storage in $C$.

Large two-dimensional arrays often deserve specialized methods. The [CuPH preprint](https://arxiv.org/abs/2611.01078) studies parallel component tracking on integer images. [MMPersistence](https://arxiv.org/abs/2602.15502) explores structuring elements and morphological transformations before persistence. The first changes how a diagram is computed. The second may change the question the diagram answers. Compare masks, connectivity, ties and boundary treatment before using a faster method as a substitute.

## A distance with two witnesses

[`bottleneck`](include/morphe/topology/bottleneck.hpp) accepts unsorted diagrams and respects multiplicity. Finite bars match within degree at the maximum absolute difference of their two endpoints, or to the diagonal at half their lifetime. Essential bars match only essential bars of the same degree, at the absolute birth difference. The maximum over degrees is the joint distance. Endpoints determine costs. Creator and killer identifiers have no role in matching. A reversed finite interval throws.

The graph follows the diagonal construction in [Kerber, Morozov and Nigmetov](https://arxiv.org/abs/1606.03357). For $m$ bars in $A$ and $n$ in $B$ the left side lists $A$ followed by diagonal copies of $B$. The right side lists $B$ followed by diagonal copies of $A$. Each real point can use its own diagonal copy. All diagonal copies across the two sides can match each other at zero cost. After matching $k$ real pairs and discarding the other points there are exactly $k$ unused diagonal copies on each side, so the restriction to one's own copy loses no feasible solution.

The answer is always an integer, an integer plus one half, or infinity. `BottleneckRadius{r,true}` means $r+1/2$ and `nullopt` means infinity. The representation avoids overflowing at the largest finite endpoint. The algorithm tests zero and the largest endpoint, then binary searches integer thresholds and tests the intervening half step. At each threshold it applies [Hopcroft–Karp](https://doi.org/10.1137/0202019) with implicit adjacency and an explicit path stack.

1. `matching[i]` specifies a right vertex for each left vertex, without repetition, at cost at most the claimed distance.
2. `deficient` is a set of left vertices whose combined neighborhood at **strictly smaller** costs is smaller than the set itself. No injection can assign them distinct partners there. After a failed search, alternating reachability from all unmatched left vertices gives this set. Every reached right vertex is matched to a reached left vertex and the unmatched roots account for the deficit.

At zero only the first witness is necessary. At infinity the second witness uses all finite costs. `verify_bottleneck` checks the two bounds without rerunning the matching algorithm. For $s=m+n$ bars and maximum endpoint $U$ the search takes $O((s+1)^{5/2}\log(U+2))$ time and linear extra space. Verification is quadratic with linear extra space. These bounds are intended for moderate diagrams. No geometric index is constructed.

## Reproduction

From the Morphe root run

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --target check_morphe_cubical check_morphe_bottleneck
ctest --test-dir build -R 'check_morphe_(cubical|bottleneck)' --output-on-failure
python topology/tests/cubical_reference.py build/topology/check_morphe_cubical
```

The C++ tests run without external packages. They check integer boundary identities, periodic products, sublevel Euler characteristics, inclusions, stability, forged certificates and 1,200 comparisons with exhaustive partial assignments.

The optional [Python comparison](tests/cubical_reference.py) uses NumPy, SciPy and GUDHI 3.13.0. It checks 576 [cubical diagrams](https://gudhi.inria.fr/python/latest/cubical_complex_ref.html) with 3,210 intervals, then checks 384 distances including 53 infinite results. Absent samples receive a sentinel larger than every generated stage **only** in the reference. The script restricts the result to stages below that sentinel. For distances it uses [Hera through GUDHI](https://gudhi.inria.fr/python/latest/bottleneck_distance_user.html) and an independent SciPy assignment with fully interchangeable diagonal copies and sorted essential times.

One discrepancy explains the choice of checks. In the tested GUDHI 3.13.0 Python wheel, `gudhi.bottleneck_distance([(3,6),(4,5),(4,6)], [(0,1),(0,3),(0,3)], e=0)` returned 3. All six bars can be discarded at cost at most 1.5. The first bar cannot match any real bar at cost below 3 and costs 1.5 to discard, so 1.5 is optimal. The C++ test keeps that example, including the repeated point. Versions and backends can differ.
