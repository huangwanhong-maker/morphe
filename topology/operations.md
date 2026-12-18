# Cup products, lifting obstructions and triple Massey products

*Draft. Exact calculations for finite ordered simplicial complexes over a prime field.*

Two complexes can have identical Betti numbers and even isomorphic cohomology rings over a field. A product that vanishes in cohomology still has a cochain filling. The filling can detect attaching information in a triple Massey product. Lifting a cocycle to larger coefficients addresses a separate question about torsion. Across a filtration, it matters whether **the same class** accounts for the observation at both endpoints.

| Question | Entry point in `morphe::topology::operations` |
|---|---|
| Which class does a cocycle represent? What fills the difference from the chosen representative? | [`Ring::cocycle` and `Ring::split`](include/morphe/topology/cohomology_operations.hpp) |
| Can a mod-$m$ class lift to mod-$mp$? | `lift_obstruction`, `bockstein` |
| Can one choose primitives that make a triple product vanish? | `triple_massey`, `Massey::contains_zero` |
| How does a relator affect a marked loop or disc? | [`presentation_space`](include/morphe/topology/presentation_space.hpp) |
| Which products and Bockstein images persist? How many factors? Which degrees? | [`Pullback`, `cup_profile`, `partition_profile`](include/morphe/topology/cup_persistence.hpp) |
| Where is a specified triple defined and where does it exclude zero? | `massey_profile` |

All examples are self-contained C++20 programs. Link the interface target `morphe::topology`. The test suite and the optional independent Python calculation run without external libraries.

## A small torsion experiment

Let $M_m=S^1\cup_m D^2$, with the disc attached by winding $m$ times. The cellular coboundary $C^1\to C^2$ is multiplication by $m$. Over $\mathbf F_3$, $M_3$ and $M_9$ each have a single class in degrees zero, one and two. All positive-degree products vanish by dimension and graded commutativity. For a degree-one class of period one, the Bockstein evaluates to $m/3\bmod 3$ on the disc. Thus the rings agree while the primary operations differ. This follows immediately from [Hatcher, *Algebraic Topology*, sections 2.2, 3.2 and 3.E](https://pi.math.cornell.edu/~hatcher/AT/AT-doublepage.pdf).

```cpp
#include <morphe/topology/presentation_space.hpp>
#include <cassert>
#include <iostream>

int main() {
  using namespace morphe::topology;
  using namespace morphe::topology::operations;
  for (unsigned m : {3, 9}) {
    const auto space = presentation_space({1, {morphe::algebra::Word(m, 1)}, {}});
    const Ring r(space.complex, 3);
    const auto& x = space.duals[0];
    const auto beta = bockstein(r, 1, x);
    const auto triple = triple_massey(r, 1, x, 1, x, 1, x);
    assert(triple && triple->indeterminacy.rank() == 0);
    assert(triple->contains_zero() == (m == 9));
    assert(bool(beta.lift) == (m == 9));
    if (beta.lift) {
      assert(is_cocycle(space.complex, 1, *beta.lift, 9));
      assert(!lift_obstruction(r, 1, *beta.lift, 9).lift);
    }
    const auto evaluation = [&](const Cochain& z) {
      return morphe::arithmetic::residue(cochain_eval(z, space.discs[0]), 3);
    };
    std::cout << m << ' ' << evaluation(beta.integral_cocycle)
              << ' ' << evaluation(triple->representative) << '\n';
  }
}
```

The rows are `3 1 2` and `9 0 0`. [Porter and Suciu, Proposition 9.3](https://arxiv.org/abs/2105.10753) show that for a mod-three degree-one class $x$, the triple self-product contains $-\beta x$. Its indeterminacy vanishes here. A zero Bockstein at the first step on $M_9$ allows a lift modulo nine. The next obstruction rules out a lift of that cocycle modulo 27.

## Exact cochain contraction

`Ring(K,p)` accepts a finite [`SimplicialComplex`](include/morphe/topology/simplicial.hpp) and a prime $2\le p<2^{63}$, default 2. Use `from_facets` for canonical lexicographic simplex order. Orient simplices by increasing labels. The constructor checks the closed face tables and vertex labels. The empty complex and isolated vertices are permitted. Cohomology is absolute and unreduced. Degrees outside the complex have empty bases.

`Cochain` holds arbitrary-precision integers in simplex order. `Coordinates` holds residues in $[0,p)$ in the order of `ring.basis(d)`. Integers are reduced on entry to the field. Public coordinate operations require canonical residues. Use `betti(d)` for the dimension and `representative(d,coordinates)` for a chosen inverse on classes. Identical coordinate arrays on different complexes have no intrinsic correspondence. Use an induced map to compare them.

The construction follows the contraction approach of [González-Díaz and Real](https://arxiv.org/abs/math/0110332). It uses the signed coboundary of [`cohomology.hpp`](include/morphe/topology/cohomology.hpp) and exact elimination over the field.

1. Process degrees upwards. Alongside every column $\delta e_j$ carry its preimage $e_j$. Normalize each independent column at its highest nonzero row. The resulting pivots span $B^{d+1}$, each with a chosen primitive.
2. Every dependency gives a cocycle in degree $d$ from the transformed preimage. These dependencies form a basis of $Z^d$, since each has a distinct last input column. Reduce them through the completed $B^d$ pivots and previous cohomology pivots. The survivors provide $i:H^d\to Z^d$.
3. Decode a cocycle $x$ by the same triangular reduction. The coefficients of cohomology pivots give $\pi x$. The combination of preimages for coboundary pivots gives $hx$. Thus $x=i\pi x+\delta hx$. An unpivoted nonzero row means the input is not closed.
4. For arbitrary $x$, decode $\delta x$ first and remove its primitive $h\delta x$. Decode the remaining cocycle. This is `split(d,x)`, returning `coordinates`, `primitive` and `remainder`, respectively $\pi x,hx,h\delta x$.

The chosen preimages span a complement to $Z^d$ on which $\delta$ is an isomorphism onto $B^{d+1}$. Consequently
$$
 \pi i=1,\qquad \delta h+h\delta=1-i\pi,\qquad
 h^2=0,\quad hi=0,\quad\pi h=0 .
$$
The tests check these identities on cochains with large signed integer coefficients, including the prime $2^{61}-1$.

For cocycles $a,b$ of degrees $i,j$, the Alexander–Whitney product on a simplex uses the front $i$-face and the back $j$-face meeting at vertex $i$. `Ring::product` applies it to the chosen representatives and projects the answer. The product is associative at cochain level and graded commutative on cohomology. See [Hatcher, section 3.2](https://pi.math.cornell.edu/~hatcher/AT/AT-doublepage.pdf). Retain the original ordered simplices when using a [filtered Morse reduction](filtered_morse.md). The reduced incidence matrix alone does not supply this diagonal.

## Lift certificates

For $m\ge2$ and an integral cochain $x$ closed modulo $m$, the short exact sequence
$$
 0\to\mathbf F_p\xrightarrow{\times m}\mathbf Z/(mp)
 \to\mathbf Z/m\to0
$$
gives the connecting homomorphism represented by $y=\delta x/m$. The numerator is checked for exact divisibility. Since $\delta^2=0$ and integral cochain groups are free, $y$ is an integral cocycle. Changing $x$ by $mz$ changes $y$ by $\delta z$. [Hatcher, section 3.E](https://pi.math.cornell.edu/~hatcher/AT/AT-doublepage.pdf#page=158) explains the coefficient sequence and Bockstein calculus.

`lift_obstruction(r,d,x,m)` returns `integral_cocycle` $y$, `value` $\pi(y\bmod p)$ and an optional `lift`. If the value vanishes, $\delta hy=y\bmod p$ and $x-mhy$ is closed modulo $mp$ with the requested reduction. Conversely any such lift implies $y\bmod p$ is exact. Neither modulus nor their product needs to fit in a native integer. `bockstein` takes $m=p$. Iterating a returned lift answers a question about that chosen lift. A higher differential on a Bockstein spectral sequence would require additional quotients for the choices made at earlier steps.

The primary operation commutes with pullback, squares to zero and obeys the signed derivation rule. Tests use the product $M_3\times S^1$ to see the sign in degree three. At $p=2$ they compare against the independent [Steenrod square](steenrod.md) $\mathrm{Sq}^1$ on $\mathbf{RP}^2$ and its suspension, where products of positive-degree classes vanish.

## Triple products as affine subspaces

For closed inputs $a,b,c$ of positive degrees $i,j,k$, a triple product is defined exactly when $[ab]=[bc]=0$, writing juxtaposition for the cup product. `triple_massey` returns `std::nullopt` when either condition fails. Invalid inputs throw. For a defined product it computes primitives $u,v$ and a representative $w$ with
$$
 \delta u=ab,\qquad \delta v=bc,\qquad
 w=av+(-1)^{i+1}uc,\qquad d=i+j+k-1 .
$$
The two terms of $\delta w$ are opposite multiples of $abc$ by associativity and the Leibniz rule. Any two choices of each primitive differ by a cocycle. Every such change is allowed. The **entire set** of resulting classes is therefore
$$
 [w]+I,\qquad I=[a]H^{j+k-1}+H^{i+j-1}[c]\subseteq H^d .
$$
This is the triple case of the defining-system construction reviewed by [Limonchenko and Millionshchikov](https://arxiv.org/abs/2002.10050). Signs vary in the literature. Here the two summands enter with the same sign for $i=1$.

* `left_primitive`, `right_primitive` and `representative` return checkable cochains. `value` gives the coordinates of that particular representative.
* `indeterminacy` is a `Span` in the chosen coordinates, generated by multiplying each indicated basis with the fixed outer input. Its `reduce` eliminates pivots from last to first, giving one normal form per coset.
* `contains(y)` decides membership by comparing quotient normal forms. `contains_zero()` says some choice gives zero. This can happen even when other choices give every class in the target, as on the torus for a degree-one triple self-product. `normal_form()` is a vector in the chosen complement and depends on the basis.

### A marked simplicial presentation complex

The standard presentation two-complex has a loop for each generator and an attached disc for each relator ([Hatcher, Proposition 1.26 and Corollary 1.28](https://pi.math.cornell.edu/~hatcher/AT/AT-doublepage.pdf)). `presentation_space` takes an [`algebra::Presentation`](../algebra/include/morphe/algebra/presentation.hpp) with signed one-based letters. It retains all relators including repetitions. It performs no group simplification, recognition or word-problem search. Calculations concern the space itself. Identifying all its cohomology with group cohomology would require extra justification, for example asphericity.

Realize loop $g$, numbered from zero internally, by the directed triangle boundary $0\to 2g+1\to2g+2\to0$. Reverse it for an inverse letter. For the resulting cyclic path $(b_i)$, take new rim vertices $u_i$ and a distinct center $t$. For each successor $j=i+1$ modulo the rim length add the oriented triangles
$$
 (b_i,b_j,u_i),\qquad (u_i,b_j,u_j),\qquad (u_i,u_j,t).
$$
The first two form a mapping cylinder and the third caps the rim. This realizes the attachment even on backtracking paths. An empty word adds the boundary of a tetrahedron at the basepoint. The oriented sum $D_r$ has $\partial D_r=\sum_g e_g(r)L_g$, with $e_g(r)$ the exponent sum and $L_g$ the marked loop. Test this identity against `discs` and `loops` over the integers. A disc is a cycle modulo $p$ exactly when all its exponent sums vanish modulo $p$.

The dual cochain has value one on the first directed edge of its generator, zero on all other graph edges. Extend over the cylinder by projection to the graph. On the spokes directed into the cap take negative running sums of the periods around the rim. Then only the last cap triangle can carry a nonzero coboundary, equal to $e_g(r)$ in its marked orientation. `duals[g]` is a mod-$m$ cocycle when this exponent sum vanishes modulo $m$ on every relator. These markings allow disc evaluations independent of the internal elimination basis.

### An independent noncommutative calculation

For the two Heisenberg relators $[x,[x,y]]$ and $[y,[x,y]]$, use $[x,y]=xyx^{-1}y^{-1}$. Under the Magnus substitutions $x\mapsto1+X,\ y\mapsto1+Y$, terms of lengths one and two vanish. The cubic parts are
$$
 X^2Y-2XYX+YX^2,\qquad 2YXY-Y^2X-XY^2 .
$$
The relation between Magnus coefficients and degree-one Massey products is given by [Fenn and Sjerve, sections 2 and 4](https://doi.org/10.4153/CJM-1987-015-5). The sign here can be checked directly with upper unitriangular $4\times4$ matrices. Assign first superdiagonal entries $a,b,c$ and second superdiagonal entries $-u,-v$. On a triangle the matrix multiplication laws off the center are exactly the cocycle and primitive equations. In the central entry the cross term is $-av-uc$. Accumulating it on the marked disc gives **minus** the value of $w$. With zero initial higher entries on the generators, each central relator entry selects the corresponding cubic Magnus coefficient.

[The independent script](tests/reference_cohomology.py) computes these coefficients using integer matrices and word inverses. The C++ check evaluates all eight triples against both simplicial discs over $\mathbf F_5$. The script also takes a third generator $z$ and replaces the second relator by $[x,z]$. For $\langle x,x,y\rangle$ it varies both second-superdiagonal entries on all three generators. Central assignments cancel because all exponent sums vanish. The $5^6=15625$ choices give exactly the five pairs $(4,t)$ of disc evaluations. The C++ test independently checks membership among all 25 possible classes and verifies the same affine line.

## Persistence of products and Bockstein images

Use a finite forward diagram $K_0\to\cdots\to K_{n-1}$ with one `Ring` per stage, all over the same field. A `VertexMap` assigns one target label per source vertex. `Pullback(X,Y,f)` validates every simplex. Repeated image vertices send a positive-dimensional simplex with such a repetition to zero in normalized chains. Otherwise the sign is the sorting parity. `cochain` is the corresponding integral pullback. `columns(d)`, `rows(d)` and `apply(d,v)` expose the matrix of $H^d(Y)\to H^d(X)$. This reversal matters for the rank calculation. `inclusions(stages)` constructs identity assignments for stable labels. The profiles check that these assignments actually give maps.

Let $P_\ell^d$ be the span of products of $\ell$ positive-degree classes with total degree $d$. Start with $P_1^d=H^d$ in positive degree and form
$$
 P_\ell^d=\sum_{e=1}^{d-\ell+1} H^e P_{\ell-1}^{d-e}.
$$
Bilinearity allows replacing each intermediate span by a basis. These spans are preserved by pullback because the product is natural on cohomology, even for simplicial maps that permute vertices. The same holds for the image of the primary Bockstein. See [persistent cup product structures](https://arxiv.org/abs/2211.16642) and the [image persistence formulation](https://link.springer.com/article/10.1007/s00454-025-00769-8).

For $i\le j$, start with the stage $j$ basis of the selected subspace, pull it back one arrow at a time and reduce to a basis at each step. `rank[i][j]` records the resulting dimension at $i$. The unused lower triangle is zero. If $R(i,j)$ denotes these ranks, the multiplicity of the half-open interval $[i,j+1)$ is
$$
 R(i,j)-R(i-1,j)-R(i,j+1)+R(i-1,j+1)
$$
with out-of-range entries zero. Indeed, the first difference selects bars starting at $i$, and the second selects those ending at $j+1$. This uses the finite [interval decomposition theorem](https://doi.org/10.1007/s00454-004-1146-y). Each `Interval` stores `begin`, `end` and `multiplicity`. An end of $n$ means the feature is still present at the last observation.

`cup_profile` and its inclusion variant `inclusion_profile` return the nonzero families in `powers` keyed by $(\ell,d)$, and `bockstein` keyed by **output** degree. The rank accessors return zero for absent families. `length[i][j]` is the greatest $\ell$ with any surviving product, or zero. This agrees with [persistent cup-length](https://arxiv.org/abs/2107.01553) because the image of the product span is generated by products of classes in the image.

`partition_profile` implements the finer [Dey–Rathod degree partition modules, section 5](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.SoCG.2024.50). Supply selected nonempty nondecreasing lists of positive degrees. For each list multiply only factors of those successive degrees, reducing after each multiplication. Graded commutativity makes the span independent of order. Repeated requests produce one table, and an empty image still gets a table. Distinct partition subspaces can intersect, so compute an unrestricted rank from their span.

For example, $\mathbf{CP}^2\vee S^1\vee S^3$ and $(S^3\times S^1)\vee S^2$ each have Betti numbers $(1,1,1,1,1)$. Both have a single two-factor product direction in degree four and no longer products. By the projective-space ring and Künneth formula ([Hatcher, section 3.2](https://pi.math.cornell.edu/~hatcher/AT/AT-doublepage.pdf)), the former supports partition $(2,2)$ and the latter $(1,3)$. The tests construct both and compare every power rank as well as the selected partitions.

### Why compare the full interval?

```cpp
#include <morphe/topology/cup_persistence.hpp>
#include <morphe/topology/presentation_space.hpp>
#include <cassert>
#include <iostream>

int main() {
  using namespace morphe::topology::operations;
  const morphe::algebra::Word xy{1, 2, -1, -2}, zw{3, 4, -3, -4};
  const std::vector<Ring> stages{
    Ring(presentation_space({4, {xy}, {}}).complex, 5),
    Ring(presentation_space({4, {xy, zw}, {}}).complex, 5),
    Ring(presentation_space({4, {xy, zw, {1}}, {}}).complex, 5)};
  const auto p = inclusion_profile(stages);
  const auto shapes = partition_profile(stages, inclusions(stages), {{1, 1}, {2}});
  assert(shapes.at({1, 1}).rank == p.powers.at({2, 2}).rank);
  assert(p.product_rank(2, 2, 0, 2) == 0);
  assert(p.product_rank(1, 2, 0, 2) == 1);
  for (const auto& bar : shapes.at({1, 1}).intervals)
    std::cout << bar.begin << ' ' << bar.end << ' ' << bar.multiplicity << '\n';
}
```

The product $xy$ survives on stages zero and one. Attaching a disc along $x$ kills its source. The other product $zw$ survives on stages one and two. The two bars are $[0,2)$ and $[1,3)$, each with multiplicity one. Both adjacent ranks are one. No product spans all three stages, even though an ordinary degree-two class does.

## Following one Massey triple across a diagram

Supply the three marked cocycles on the **last** stage. `massey_profile` requires vertex images nondecreasing on each simplex. Then pullback preserves the Alexander–Whitney product already on normalized cochains. In the degenerate case a repeated adjacent pair lies on at least one of the two faces of the product. This strict compatibility permits the following construction.

1. Pull back the three cocycles through the diagram. If the product is defined at $j$, pulling back its primitives gives a defining system at every earlier stage. Definition therefore holds on a prefix, possibly empty. `values` keeps a separate optional result for each stage.
2. On that prefix, pullback sends $I_j$ into $I_i$ for $i\le j$ by naturality of the two ordinary product subspaces. It sends $[w_j]$ into $[w_i]+I_i$, since pulled-back primitives are a valid choice. The implementation checks both statements on each arrow.
3. Transport a basis of $H^d/I$ by pullback followed by quotient reduction at every step. `quotient` gives its ranks and intervals. The image of the distinguished element $\overline{[w_j]}$ is exactly $\overline{[w_i]}$. Thus its span has rank one from $j$ to $i$ precisely when the earlier coset excludes zero. `distinguished` stores that barcode.

```cpp
#include <morphe/topology/cup_persistence.hpp>
#include <morphe/topology/presentation_space.hpp>
#include <cassert>
#include <iostream>

int main() {
  using namespace morphe::topology::operations;
  const morphe::algebra::Word r{1, 1, 2, -1, -2, -1, 2, 1, -2, -1},
                             xz{1, 3, -1, -3}, xy{1, 2, -1, -2};
  const auto last = presentation_space({3, {r, xz, xy}, {}});
  const std::vector<Ring> stages{
    Ring(presentation_space({3, {}, {}}).complex, 5),
    Ring(presentation_space({3, {r}, {}}).complex, 5),
    Ring(presentation_space({3, {r, xz}, {}}).complex, 5),
    Ring(last.complex, 5)};
  const auto& x = last.duals[0];
  const auto& y = last.duals[1];
  const auto path = massey_profile(stages, inclusions(stages), 1, x, 1, x, 1, y);
  assert(path.defined_stages() == 3);
  for (const auto& t : path.values) {
    if (!t) std::cout << "undefined\n";
    else std::cout << (t->contains_zero() ? "contains zero" : "excludes zero")
                   << " with indeterminacy dimension " << t->indeterminacy.rank() << '\n';
  }
}
```

| Stage | New attachment | Result for the marked triple | Dimension of $I$ |
|---|---|---|---|
| 0 | Graph only | Contains zero | 0 |
| 1 | $[x,[x,y]]$ | Excludes zero | 0 |
| 2 | $[x,z]$ | Excludes zero | 1 |
| 3 | $[x,y]$ | Undefined because $xy\ne0$ | Undefined |

The distinguished bar $[1,3)$ reaches the end of the *defined prefix*. At stage three the question ceases to apply. There is no observed return to zero. The calculation depends on the marked triple. It does not summarize all choices of three inputs, higher Massey products or an entire transferred $A_\infty$ structure.

## Choosing a method and estimating cost

* For plain interval endpoints over $\mathbf F_2$ use [cellular persistence](include/morphe/topology/persistence.hpp). For reversals of arrows use [zigzag homology](zigzag.md). The operations here accept a finite line of forward simplicial maps including relabellings and collapses, with the ordering restriction above for Massey tracking.
* For repeated product queries, build a `Ring` once. For a large simplexwise filtration, [Dey and Rathod](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.SoCG.2024.50) develop more efficient incremental algorithms for product and partition barcodes. Our independent dense implementation favors inspectable representatives, any supported prime and explicit maps. [Ivshina, Anikeeva and Zhou](https://arxiv.org/abs/2507.11151) use persistent cup-length to study toroidal structure in data. A nonzero product alone cannot identify a space up to homeomorphism.
* For geometric comparison, [Medina-Mardones and Zhou, revised September 2026](https://arxiv.org/abs/2503.17130) study Gromov–Hausdorff stability of persistent cohomology operations and cases where their estimates sharpen ordinary persistence. Here the input is a diagram with no metric. Interpreting a bar geometrically requires a filtration construction and the hypotheses of an appropriate stability result.
* When the behavior of a chosen basis matters, [Manzanares and Senge, preprint revised December 2026](https://arxiv.org/abs/2608.29719) record how selected classes are expressed in other classes at interval ends. Our basis and primitives depend on the simplex order and pivots. The product ranks and coset membership tests survive a change of basis when all inputs and maps are transformed consistently.
* For richer higher structure compare [Belchí's work on transferred operations](https://arxiv.org/abs/1706.06019) and [Herscovich's homotopic extension](https://arxiv.org/abs/1412.1871). Higher operations introduce coherence and choice issues. The direct restriction argument here justifies the specified triple only. No stability bound for arbitrary perturbations of marked inputs is asserted.

All algorithms terminate on finite valid inputs with representable sizes and sufficient memory. The following bounds count field operations at fixed $p$ and fixed simplicial dimension. Integer arithmetic also depends on operand bit lengths. Let $N$ bound the number of simplices per stage, $B$ the largest individual Betti number, $n$ the stage count and $F$ the number of output families.

| Calculation | Work | Storage |
|---|---|---|
| `Ring` | $O(N^3)$ for all dense reductions | $O(N^2)$ |
| Class, representative, product, split or lift | $O(N^2)$ after setup, including face lookup | $O(N)$ temporary |
| `Span` insertion or quotient reduction | $O(B^2)$ | $O(B^2)$ for the subspace |
| Triple | $O((1+b_{j+k-1}+b_{i+j-1})N^2)$ for products and reductions | $O(N+B^2)$ additional |
| Marked space with $g$ generators, $r$ relators, $L$ letters | $N=O(1+g+r+L)$, construction $O((1+g+r)N\log(2+N))$ | $O((1+g+r)N)$ with dense markings |
| Pullbacks | $O(nN^3)$ to decode the basis images | $O(nN^2)$ including rings |
| Product span construction | $O(N^2)$ per candidate basis pair and per Bockstein, with at most $B^2$ pairs per binary multiplication of subspaces | $O(B^2)$ per retained subspace |
| Rank tables and intervals | $O(Fn^2(1+B^3))$ after basis and map construction | $O(Fn^2)$ for ranks and intervals, $O(B^2)$ per transported basis |

For tracked triples add the per-stage triple cost to the two rank tables. Partition requests compute successive partial products separately, with one requested family per distinct partition. Growing the dimension increases the number of partitions rapidly. Explicit closure of a facet with $q$ vertices may already require $2^q-1$ simplices. The existing `from_facets` builder accepts at most 20 vertices per facet. Dense contraction can consume substantial memory well before that limit.

Malformed complexes, inconsistent maps or fields, invalid cochain or coordinate lengths, noncanonical residues, unsuitable moduli and nonclosed input for class operations raise `std::invalid_argument`. Checked degree sums raise `std::overflow_error` on overflow. An unrepresentable presentation size raises `std::length_error`. Undefined triples and obstructed lifts are mathematical outcomes returned by the optionals. An inconsistent internal transport or rank certificate raises `std::logic_error`.

## Reproduction

From the morphe root, choose a scratch build directory and run

```sh
cmake -S . -B build/operations -DMORPHE_CHECKS=ON
cmake --build build/operations --target check_morphe_cohomology_operations
ctest --test-dir build/operations -R '^check_morphe_cohomology_operations$' --output-on-failure
python3 topology/tests/reference_cohomology.py
```

[The C++ suite](tests/check_cohomology_operations.cpp) compares the earlier prime-field cohomology bases, checks contraction identities, primitive and disc equations, relabellings, collapses, torsion, cup partitions and all rank reconstructions. The optional [Python check](tests/reference_cohomology.py) uses only integer arithmetic on words and triangular matrices. It imports no simplicial or persistence implementation.
