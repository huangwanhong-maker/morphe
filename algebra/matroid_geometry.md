# Matroid geometry, hierarchical fits and intersection numbers

A triangle of pairwise dissimilarities admits a hierarchy only if the two largest values agree. What is the smallest change that makes a whole collection of dissimilarities compatible? Which measurements force that change? The same dependence structure that answers these questions gives a polyhedral fan, a graded ring and exact intersection pairings.

This C++20 toolkit uses `morphe::algebra` and the namespace `morphe::algebra::tropical`. It works with finite loopless matroids, including examples that have no representation over a field. All geometric coordinates and ring coefficients are rational.

## Try a triangle and a tetrahedron

```cpp
#include <morphe/algebra/matroid_duality.hpp>
#include <morphe/algebra/matroid_hodge.hpp>
#include <morphe/algebra/matroid_simplicial.hpp>
#include <iostream>

using namespace morphe::algebra::tropical;

int main() {
  auto m = Matroid::graphic(3, {{0,1}, {0,2}, {1,2}});
  Vector data{1,4,10}, speed{1,2,1};
  auto best = nearest(m, data, speed);
  if (!verify(m, data, speed, best) || !best.radius) return 1;
  std::cout << best.radius->str();
  for (auto& y : best.point) std::cout << ' ' << y.str();
  std::cout << '\n';

  auto k = Matroid::graphic(4, {{0,1}, {0,2}, {0,3}, {1,2}, {1,3}, {2,3}});
  Chow r(k);
  auto ell = r.divisor(ample(k));
  auto w = hodge(r, 1, ell);
  if (!verify(r, ell, w) || !w.relations()) return 2;
  auto cycle = intersect(k, fundamental(k), ample(k));
  if (class_of(r, cycle) != ell) return 3;
  for (auto& v : reduced_degrees(r)) std::cout << v.str() << ' ';
  std::cout << r.degree(r.power(ell, 2)).str() << '\n';

  Flag sets{3,5};
  auto proof = transversals(k, sets);
  if (!verify(k, sets, proof)) return 4;
  std::cout << proof.unit_degree() << '\n';
}
```

The first line is `2 3 8 8`. At radius 2 the second and third intervals just meet at 8. At any smaller radius the third measurement is still a unique maximum, so the fit is impossible. The first measurement can vary within its interval. The algorithm returns the greatest feasible value of each coordinate simultaneously.

The second line is `1 5 6 744`. The first three numbers come from the reduced characteristic polynomial of the complete graph on four vertices. The last is the self-intersection of the ample divisor used below. The final `1` reports that the product of the two specified simplex classes has degree one. Masks 3 and 5 encode the sets of edge indices $\{0,1\}$ and $\{0,2\}$.

| Header | Operations |
|---|---|
| [matroid.hpp](include/morphe/algebra/matroid.hpp) | `Matroid` from ranks, bases, a graph, a uniform family or an existing [Arrangement](arrangements.md). Closures, circuits, flats, minors and characteristic polynomials |
| [bergman.hpp](include/morphe/algebra/bergman.hpp) | `locate`, `coordinates`, `violation`, `initial`, `subdominant`, `intersect_box`, `nearest` and `verify` |
| [tropical_cycles.hpp](include/morphe/algebra/tropical_cycles.hpp) | `fundamental`, `walls`, `balanced`, `intersect` and `integral`. Heights, elementary submodularity and permutahedral support functions |
| [matroid_chow.hpp](include/morphe/algebra/matroid_chow.hpp) | `Chow` standard monomials, reduction, multiplication, pairing, degree and `reduced_degrees` |
| [matroid_duality.hpp](include/morphe/algebra/matroid_duality.hpp) | `cycle_of` and `class_of` for balanced weights |
| [matroid_hodge.hpp](include/morphe/algebra/matroid_hodge.hpp) | `hodge`, `verify` and `mixed` for Lefschetz maps, primitive forms and volume coefficients |
| [matroid_simplicial.hpp](include/morphe/algebra/matroid_simplicial.hpp) | `simplex`, `transversals`, `verify` and `polarization` |

## Ground sets and rank data

Labels run from 0 to $n-1$. Bit $i$ of a `Mask` denotes label $i$. A rank table is indexed by the subset mask, starting with rank zero at mask zero. The constructor checks every one-element rank increment and every elementary square of the Boolean lattice. Monotonicity, increments at most one and diminishing returns on the squares imply the rank axioms by telescoping. Singletons must have rank one.

`Matroid::from_bases(n,bases)` first generates independent subsets by downward closure, then computes the size of a largest independent subset inside every mask. Invalid families, including failures of exchange, are rejected by rank validation. `Matroid::graphic` orders edge labels as supplied and allows parallel edges. The graph may be disconnected. `Matroid(arrangement)` preserves labels and dependencies, dropping the orientation and any unused ambient dimensions. `minor(contract,keep)` contracts the first subset and keeps just the second, relabelled in increasing order. Discard any loops created by the contraction explicitly.

Write $E$ for the ground set, $r$ for the rank and $d=r-1$. `characteristic()` gives coefficients of $\chi_M(t)=\sum_{S\subseteq E}(-1)^{\#S}t^{r-r(S)}$ in increasing powers. `reduced_numbers()` gives $\mu^k$ in increasing $k$ for $\chi_M(t)/(t-1)=\sum_k(-1)^k\mu^k t^{d-k}$.

## The fine Bergman fan

Use the **maximum** convention of [Ardila](https://arxiv.org/abs/math/0404370). A weight vector belongs to the fan when every circuit attains its maximum at least twice. `violation` returns a circuit and the offending label. Equivalently all lower level sets are flats. Indeed, membership of $e$ in the closure of a lower set missing $e$ is witnessed by a circuit containing $e$ and otherwise contained in that set.

In the lattice $\mathbb Z^E/\mathbb Z\mathbf1$ use primitive rays $v_F=-\mathbf1_F$ for nonempty proper flats. The fine cones correspond to strictly increasing flags. `locate` gives the unique flag containing a point in its relative interior, together with the maximum height and positive gaps between consecutive levels. `coordinates` reconstructs the point as that constant plus the gaps times the rays. Negate data to use the minimum convention. For disconnected matroids there can be additional lineality in the support after removing the global constant.

`initial` keeps the minimum-weight bases. A basis minimizes cost precisely when it contains a full rank subset of each flat in the flag. Every label belongs to at least one minimizing basis for weights in the fan.

### Interval and weighted minimax problems

Given upper endpoints $u$, define

$$
p_e(u)=\min\{h:e\in\operatorname{cl}\{j:u_j\le h\}\}.
$$

`subdominant` computes this vector by a sorted threshold sweep. Its lower sets are flats, so it is an ultrametric. Any ultrametric below $u$ must also be below $p(u)$, since its level sets must contain those closures. A box $[l,u]$ intersects the fan exactly when $l\le p(u)$. On failure `intersect_box` supplies a circuit $C$ with $l_e>u_j$ for every $j\in C-\{e\}$.

For data $a$ and nonnegative scales $s$ use $[a_i-ts_i,a_i+ts_i]$. A scale of zero freezes that entry. A circuit with unique maximum $e$ at $t=0$ forces

$$
t\ \ge\ \min_{j\in C-\{e\}}\frac{a_e-a_j}{s_e+s_j}.
$$

Here a positive gap over zero costs infinity. Take the maximum of these bounds and zero. At this radius no circuit forces a strict maximum, so the box criterion proves sufficiency. For a frozen conflict `radius` is absent. Otherwise `nearest` returns the subdominant of the upper endpoints. `verify` works directly from the circuit condition, coordinate intervals and the lower witness. It accepts any certified optimal solution. [Bernstein](https://arxiv.org/abs/1702.05141) studies the set of closest ultrametrics. The method here returns one extremal point and allows nonuniform and frozen scales.

### Historical road-distance example

R's [`eurodist` documentation](https://search.r-project.org/R/refmans/datasets/html/eurodist.html) describes 21 European cities with tabulated road distances in kilometres. Select Brussels, Cologne, Geneva, Munich and Paris, in that order. The ten edges of the complete graph are in lexicographic pair order. This is a diagnostic of a historical dissimilarity table. It gives no estimate of current travel distances.

The source lists Cologne–Geneva as 1,662 km, while Cologne–Paris and Paris–Geneva are 465 and 513 km. This exceeds even the ordinary triangle bound. The calculation keeps the supplied values. A circuit with mask 281 takes the alternate path Cologne–Brussels–Paris–Geneva where the largest edge is 513 km. The direct edge has index 4. The absolute lower bound is $(1662-513)/2=574.5$ km. A hierarchy can attain this bound.

| Scales | Smallest radius | Optimal rooted binary trees out of 105 | Minimum spanning trees of the returned fit |
|---|---:|---:|---:|
| All one | $1149/2$ km | 21 | 24 |
| Equal to each observed distance | $383/725$ | 11 | 24 |

The proportional objective measures error relative to the original measurement. The counts in the third column include binary refinements of tied clusters. They need not count distinct fitted vectors. The fourth column refers to a different combinatorial object, the bases of the initial graphic matroid.

[The independent check](tests/matroid_reference.py) enumerates all 105 rooted binary trees. For any two edges whose common-ancestor clusters are nested, the lower endpoint for the smaller cluster cannot exceed the upper endpoint for the larger. These inequalities suffice by assigning each cluster the minimum upper endpoint over its ancestors, including itself. The script minimizes over trees with exact fractions and checks every coordinate of the greatest fit. It separately enumerates all 210 possible four-edge subsets for the spanning-tree comparison.

## Balanced weights and divisors

A `Cycle` stores one nonzero rational weight for each supported flag of a single dimension. Missing cones have weight zero. `fundamental` generates the weight-one maximal flags by descending through successive covers of the flat lattice. Each cover is obtained by taking the closure after adding one new label. Those covers partition the remaining labels at that step.

At a wall $\tau$ delete one flat from each incident flag. Write $w_F$ for the neighboring weight attached to the deleted flat $F$. The sum $\sum_F w_F\mathbf1_F$ must be constant within each layer of the wall flag. That test is equivalent to balancing since a flag of indicator vectors extends to an integral basis by selecting one representative per successive layer. In particular each extra ray is primitive modulo the wall. `walls` gives two labels witnessing different totals within one layer on failure. Otherwise it returns the coefficients in

$$
\sum_F w_F\mathbf1_F = c_E\mathbf1 + \sum_{G\in\tau}c_G\mathbf1_G.
$$

`Heights` assigns rational values $h_F$ to rays, defaulting to zero. Since every cone is simplicial these values define a piecewise linear function. `intersect` gives its divisor on the weighted cycle. The new wall weight is

$$ \sum_F w_F h_F - \sum_{G\in\tau} c_G h_G. $$

This convention makes a maximal squarefree flag have degree one. A global linear function contributes zero. Repeating the operation gives `integral`. For balancing and intersection with piecewise linear functions see [Adiprasito, Huh and Katz, `5](https://arxiv.org/pdf/1511.02888#page=18). This implementation works on the fixed fine fan. For more general products of tropical cycles see [Shaw](https://arxiv.org/abs/1010.3967).

## Exact Chow ring and duality

The ordinary matroid Chow ring has variables $x_F$ on nonempty proper flats. Products on incomparable flats vanish. For any label $i$ let

$$
\alpha_i=\sum_{i\in F} x_F,\qquad \beta_i=\sum_{i\notin F}x_F.
$$

The linear relations identify all $\alpha_i$, hence all $\beta_i$. `Chow` includes one more variable $x_E=-\alpha$. This choice enables reduction using [Feichtner and Yuzvinsky, Theorems 1 and 2 and Corollary 1](https://arxiv.org/pdf/math/0305142#page=5) with the maximal building set.

* A `Monomial` lists flat masks with multiplicity. `monomial` accepts any order. A standard monomial has support $\varnothing=F_0\subsetneq F_1\subsetneq\cdots\subsetneq F_p\subseteq E$ and each exponent is strictly below $r(F_i)-r(F_{i-1})$. `basis(q)` lists the degree-$q$ standard monomials.
* If $P$ is the preceding distinct flat, $a=r(F)-r(P)$ and at least $a$ copies of $F$ occur, use $x_P(\sum_{G\supseteq F}x_G)^a=0$, omitting $x_P$ for $P=\varnothing$. The expansion uses multinomial coefficients and skips incomparable factors. Every replacement strictly increases the total rank of factors at the same degree, so the recursion terminates. The ring caches normal forms using integer coefficients.
* `Element` stores a grade and coordinates in this basis. Use elements from the same labelled ring instance or an identical basis order. Coordinate lengths are checked. A zero vector above degree $d$ has empty coordinates. `degree` takes a top-degree element. The top standard monomial is $x_E^d$ of degree $(-1)^d$, with the unit in dimension zero.
* `cycle_of` intersects the fundamental cycle with the corresponding class. `class_of` evaluates complementary standard monomials on a balanced cycle, solves against the transpose of the perfect degree pairing and verifies a full round trip of all cone weights. Both directions include signed classes.

`reduced_degrees` computes $\deg(\alpha^{d-k}\beta^k)=\mu^k$ by products, independently of the alternating subset calculation. See [Adiprasito, Huh and Katz, Proposition 9.5](https://arxiv.org/pdf/1511.02888#page=58). For any two divisor classes $a,b$, `mixed` reports $\deg(a^{d-k}b^k)$, these degrees times $\binom dk$ for the volume polynomial $\deg((a+tb)^d)$, and the neighboring log-concavity margins. Its `log_concave()` predicate tests nonnegativity and the adjacent inequalities.

### Hodge forms

`ample` sets $h_F=\#F(n-\#F)$. `submodular` accepts a table on all subsets, normalized to vanish at both endpoints, and returns its minimum elementary square slack and a minimizing square if one exists. Positive slack implies strict submodularity on incomparable pairs and gives an ample class. `permutahedral` restricts the centered support function of the convex hull of all coordinate permutations of a supplied vector. With the negative ray convention the height on a size-$k$ flat is $k$ times the mean minus the sum of the smallest $k$ coordinates.

For $0\le q\le d/2$, `hodge(r,q,ell)` computes the pairing $P$ between degrees $q$ and $d-q$, the matrix $L$ of multiplication by $\ell^{d-2q}$ and a basis $K$ of the kernel of multiplication by $\ell^{d-2q+1}$. It reports the exact inertia of the two symmetric forms

$$G=(-1)^q PL,\qquad G_{\rm prim}=K^T G K.$$

`relations()` checks perfect pairing, invertibility of $L$, expected primitive dimension and positive primitive restriction. `verify` checks a witness even when those tests fail. For example a zero polarizer in positive dimension can give a valid report of failure. For mixed tests pass a chosen degree-$(d-2q)$ multiplier and a separate primitive polarizer. The calculation checks the supplied instance. Positivity for arbitrary signed divisors is not assumed.

### Simplicial products and recent polarizations

For a nonempty subset $S$, `simplex` represents $h_S=-\sum_{F\supseteq S}x_F$, including $E$. A point simplex vanishes. Given $d$ such subsets, [Backman, Eur and Simpson, Theorem 5.2.4](https://arxiv.org/pdf/1905.07114#page=27) gives degree one exactly when every nonempty subfamily indexed by $I$ satisfies

$$ r\left(\bigcup_{i\in I}S_i\right)>\#I. $$

`transversals` returns a violating subfamily of **factor positions** for degree zero. For degree one it reserves each ground label in turn and finds one representative from each set, forming a basis together with that reserved label. It searches bases and uses augmenting paths for the matching. These rows suffice to certify all the inequalities. For any nonempty subfamily, reserve a label in its union. The representatives for that subfamily together with the reserved label give the required extra unit of rank. `verify` therefore needs only the witness and the rank table.

`polarization(m,s,mode)` evaluates three rational families at a positive parameter $s$ from [Backman (2026 preprint), Definitions 2.14 and 2.23](https://arxiv.org/pdf/2612.07842#page=11).

* `Family::corank` sums $s^{r-r(F)}h_F$ over nonempty flats.
* `Family::complement` uses $s^{n-\#F}$ on the same flats. Both flat sums use a subset transform.
* `Family::all_subsets` includes nonflat subsets with $s^{n-\#S}$ as well. After reversing the fan convention this is the centered permutahedral class from entries $s^{n-1-j}(1+s)^j$ for $0\le j<n$. The sum of the smallest $k$ entries is $s^{n-k}((1+s)^k-s^k)$. This counts the terms contained in a size-$k$ flat.

The last two classes agree on Boolean matroids and can differ on graphic examples. These are finite parameter calculations. Asymptotic basis rescaling and the more general [algebraic cobordism of matroids](https://arxiv.org/abs/2606.12645) are outside this implementation.

## Checks and reproduction

[The worked examples](examples/matroid_models.hpp) include the Fano plane, the [Vámos matroid](https://doc.sagemath.org/html/en/reference/matroids/sage/matroids/database_matroids.html#sage.matroids.database_matroids.Vamos), a Boolean lattice and a uniform truncation. The Vámos case needs no realization over a field.

| Matroid | Hilbert vector | Reduced coefficients | $\deg(\ell^d)$ for `ample` |
|---|---|---|---:|
| Complete graph on four vertices | 1, 8, 1 | 1, 5, 6 | 744 |
| Fano | 1, 8, 1 | 1, 6, 8 | 1,512 |
| Vámos | 1, 70, 70, 1 | 1, 7, 21, 30 | 150,720 |
| Boolean on five elements | 1, 26, 66, 26, 1 | 1, 4, 6, 4, 1 | 48,000 |
| Uniform rank four on five | 1, 21, 21, 1 | 1, 4, 6, 4 | 5,280 |

The [executable](examples/matroid_geometry.cpp) compares Chow products with the fan divisor calculation, including mixed products with a signed rational divisor. The independent Python reference forms every homogeneous multiple of the proper-flat linear relations after removing incomparable terms. SymPy rational row reduction gives dimensions and a top functional normalized on a flag. Characteristic polynomial sign changes give the positive eigenvalue count because the Gram matrices are real symmetric. The primitive subspace is computed by complementary pairing. In the five-element Boolean example the middle form has 41 positive and 25 negative directions. Its primitive restriction has 40 positive directions and no others.

From the Morphe root, run the following commands. The final command uses SymPy, tested with 1.13.3. Omit the download and the `--eurodist` option for a fully offline calculation.

```sh
cmake -S . -B build/matroid -DMORPHE_CHECKS=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build/matroid --target example_morphe_matroid \
  check_morphe_matroid check_morphe_bergman check_morphe_tropical_cycles \
  check_morphe_matroid_chow check_morphe_matroid_duality \
  check_morphe_matroid_hodge check_morphe_matroid_simplicial
ctest --test-dir build/matroid -R '^check_morphe_(matroid|bergman|tropical_cycles)' --output-on-failure
build/matroid/algebra/example_morphe_matroid
curl -fsSL 'https://raw.githubusercontent.com/wch/r-source/f4a8abb8162a1cb010b11ec1562191b14433dcd3/src/library/datasets/data/eurodist.R' \
  -o build/matroid/eurodist.R
python algebra/tests/matroid_reference.py build/matroid/algebra/example_morphe_matroid \
  --eurodist build/matroid/eurodist.R
```

The reader checks the [pinned R source](https://raw.githubusercontent.com/wch/r-source/f4a8abb8162a1cb010b11ec1562191b14433dcd3/src/library/datasets/data/eurodist.R) against SHA-256 `2a38fac5505a8c215ddcd05343d2f63e0d7138e11f60630d04db046914533f39` and parses numeric and label literals without executing R code.

### Resource limits

Rank storage is exponential. The default budget of 65,536 subsets permits 16 labels. Checking all local squares takes $O(n^2 2^n)$ time. The number of maximal flags can grow factorially. `CycleLimits` bounds stored cones per cycle and incidences per wall pass. `RingLimits` separately bounds basis size, cached reductions, expansion summands, dense matrix sizes and visits to flat candidates. A ring retains its cache and cumulative work counters, so use separate instances for independent concurrent calculations. The budgets constrain counts, leaving rational numerator and denominator growth dependent on the input. The implementation targets small exact reference problems, unvaluated matroids and the ordinary Chow ring.
