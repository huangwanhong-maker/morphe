# Derived functors of graded polynomial modules

*Draft.* Work over $R=\mathbb Q[x_1,\ldots,x_n]$ with the standard grading. Starting from finite homogeneous presentations, compute Tor and internal Ext as finitely presented graded $R$-modules. Keep representatives in the original complex, convert cycles to class coordinates, compare maps modulo relations and recover explicit splittings of short exact sequences. The calculations use [polynomial module division and minimal resolutions](resolutions.md). No external computer algebra system is linked.

## An intersection with an extra relation

In affine three-space the two lines cut out by $I=(x,y)$ and $J=(x,z)$ meet at the origin. Their ordinary tensor product is $R/(x,y,z)$, of length one. Both ideals contain $x$. First Tor measures this shared relation.

```cpp
#include <morphe/algebra/derived_intersection.hpp>
#include <iostream>

int main() {
  using namespace morphe::algebra::ideals;
  Ring r{3};
  auto x = Polynomial::variable(r, 0), y = Polynomial::variable(r, 1),
       z = Polynomial::variable(r, 2);
  auto h = first_tor_intersection(r, {x, y}, {x, z});
  auto cls = h.intersection_mod_product.class_of({x});
  auto cycle = module_image(h.first_tor.representatives(),
                            module_image(h.inverse, cls));
  std::cout << h.first_tor.dimension_at(1).str() << ' '
            << h.first_tor.filling(cycle).has_value() << '\n';

  auto chi = intersection_euler(graded_quotient(r, {x, y}),
                                graded_quotient(r, {x, z}));
  for (const auto& length : chi.lengths)
    std::cout << length.str() << ' ';
  std::cout << chi.alternating_sum.str() << '\n';
}
```

The first line prints `1 0`. There is one class in internal degree one and it has no filling. The second line prints `1 1 0 0`. The lengths of the first three homology modules are 1, 1 and 0. Their alternating sum vanishes.

The exact sequence for $0\to I\to R\to R/I\to0$ identifies $\operatorname{Tor}_1^R(R/I,R/J)$ with the kernel of $I/IJ\to R/J$, namely $(I\cap J)/IJ$. Here $I\cap J=(x,yz)$ and $IJ=(x^2,xy,xz,yz)$. Only the class of $x$ survives. [`first_tor_intersection`](include/morphe/algebra/derived_intersection.hpp) constructs both presentations. The forward map applies the first differential and the augmentation to a cycle. The inverse lifts generators of the intersection along that map of free modules. Both composites are checked against the identities modulo the output relations.

`intersection_euler` computes $\sum_i(-1)^i\ell_R(\operatorname{Tor}_i^R(M,N))$ when all the homology has finite length. Finite-dimensional graded modules here are supported at the homogeneous origin and have length equal to their $\mathbb Q$-dimension. For a proper isolated intersection in a smooth ambient space this recovers the local multiplicity under the hypotheses of [Serre's Tor formula, Stacks Project §43.14](https://stacks.math.columbia.edu/tag/0AZR). The two lines above have dimensions summing to less than three. Their example explains why the alternating sum can differ from the length of the ordinary intersection. A transverse line and plane give one. The inputs $(x^2,y^3)$ and $(z^2)$ give twelve. Positive-dimensional support raises `std::domain_error`. Localizing at a general component or computing a projective intersection product requires additional machinery.

## Presentations and internal degrees

[`graded_modules.hpp`](include/morphe/algebra/graded_modules.hpp) uses the following conventions.

- `GradedModule(A, degrees)` means the cokernel of the polynomial matrix $A$. A column is one relation. A row identifies one generator with a signed internal degree, default zero. `graded_quotient(r, generators, d)` is a cyclic quotient with generator in degree $d$. `graded_free(r, degrees)` has no relations. In the usual notation $R(-d)$ has its generator in degree $d$.
- A `ModuleMap` acts on columns in the stated presentations. `check_morphism(A, B, f)` requires degree zero and reduction of all images of relations to zero in $B$. `same_morphism` compares two valid maps modulo the target relations. Equality of `GradedModule` compares presentations literally. A generator change needs an explicit map.
- `exact_at(A, B, C, f, g)` tests both inclusions of $\operatorname{im} f$ and $\ker g$ in $B$. It checks $gf=0$ modulo the relations of $C$, then computes a pullback of $g$ against those relations. The pullback's source projection must reduce to zero against the columns of $f$ together with the relations of $B$.
- `GradedResolution` subtracts the smallest input generator degree before calling `minimal_resolution`. `normalized()` uses those translated degrees. `degrees(i)`, `minimal()` and `dimension_at(j)` restore the offset. `rank(i)` is zero beyond the last term, and `differential(i)` maps $F_i$ to $F_{i-1}$, with the outgoing map of $F_0$ going to zero.

## How to compute a derived module

Let $F_\bullet\to M$ be the minimal resolution. In [`derived.hpp`](include/morphe/algebra/derived.hpp), `DerivedComplex(Derived::tor, M, N)` forms $F_\bullet\otimes_R N$. `DerivedComplex(Derived::ext, M, N)` forms $\underline{\operatorname{Hom}}_R(F_\bullet,N)$. Pass a precomputed `GradedResolution` in place of $M$ to reuse a resolution. See the [Stacks Project on Tor](https://stacks.math.columbia.edu/tag/00LY) and [Ext](https://stacks.math.columbia.edu/tag/00LO). The graded construction retains all internal degrees.

| Operation | Degree-$i$ term, one block per generator of $F_i$ | Outgoing differential | Internal degree for a pair of generators of degrees $d,e$ |
| --- | --- | --- | --- |
| Tor | Copies of $N$ | $d_i\otimes 1$ | $d+e$ |
| Ext | Copies of $N$ | $d_{i+1}^{\mathsf T}\otimes 1$ | $e-d$ |

`term(i)` and `differential(i)` expose those matrices and presentations. `at(i)` returns a `GradedSubquotient`. The convenience calls `tor(i, M, N)` and `ext(i, M, N)` compute one index. For the residue field $k=R/(x_1,\dots,x_n)$ the two outputs on $(k,k)$ have $\binom ni$ generators concentrated in internal degrees $i$ and $-i$, respectively. Internal Ext includes elements of nonzero internal degree, while degree-preserving morphisms correspond to degree zero in internal $\operatorname{Ext}^0$.

The homology algorithm takes place in the free coordinates of a presented middle module. Suppose $A$ is the outgoing matrix, $L$ the target relation matrix, $D$ the incoming matrix and $K$ the middle relations.

1. Compute generators of $Z=\{v:Av\in\operatorname{im}L\}$ by projecting the syzygies of $[A,-L]$. Take a reduced module Gröbner basis $U$ for $Z$.
2. Compute the syzygies of $U$ and adjoin the coordinates of the columns of $[D,K]$ under division by $U$. A nonzero remainder indicates a boundary outside the cycles. These columns present the homology since the kernel of the map from the free module on $U$ to $Z/\operatorname{im}[D,K]$ is precisely the sum of these two relation submodules.
3. Resolve that presentation and keep both generator changes from unit elimination. `module()` is the resulting minimal presentation. `representatives()` maps its free generators to cycles. `class_of(v)` checks cycle membership, projects to minimal coordinates and reduces modulo the output relations. `filling(v)` returns coefficients in the columns of $[D,K]$ exactly when $v$ is zero in homology. It returns an empty optional for a nonboundary.
4. `resolution()` exposes the signed resolution of the pre-minimization presentation. `dimension_at(j)` evaluates its Hilbert series at internal degree $j$. Thus a positive-dimensional module need never be truncated to a prescribed range of strands. Representatives depend on bases and term order. Compare morphisms after the appropriate generator changes.

A standalone `GradedSubquotient(ambient, cycles, boundaries)` uses the same algorithm. Supply generators of the full preimage of the cycles in the free module, including the ambient relations. The constructor appends ambient relations to the boundary list.

## Maps and comparison homotopies

For $f:M\to M'$ write $p,p'$ for projections from the input generators to minimal generators and $s,s'$ for sections back to the input. [`lift_morphism`](include/morphe/algebra/comparison.hpp) starts with $u_0=p' f s$ and solves $d_i' u_i=u_{i-1}d_i$ by module division with original-generator witnesses. Exactness places each right side in the required image. `verify_comparison` checks all degrees, squares and the augmentation $s'u_0p=f$ modulo relations.

Two comparisons $u,v$ for the same morphism satisfy

$$
u_i-v_i=d'_{i+1}h_i+h_{i-1}d_i,\qquad h_{-1}=0.
$$

`comparison_homotopy` solves for $h_i$ in increasing order. `verify_comparison_homotopy` checks the identity entry by entry. This is the constructive comparison theorem for [projective resolutions](https://stacks.math.columbia.edu/tag/0643).

Given source and target complexes, `derived_map(source, target, i, f, g)` constructs an `InducedMap` with source and target presentations, a matrix and `apply` for reduced coordinates. For Tor supply $f:M\to M'$ and $g:N\to N'$. For Ext supply **$f:M'\to M$** and $g:N\to N'$. The algorithm applies $u_i\otimes g$ or $u_i^{\mathsf T}\otimes g$ to the source representatives and converts the resulting cycles to target classes. `induced_from_lift` accepts an explicit comparison after validation. Homotopic comparisons induce equal maps. See [functoriality of Tor](https://stacks.math.columbia.edu/tag/00M7) and [Macaulay2's examples for Ext](https://macaulay2.com/doc/Macaulay2/share/doc/Macaulay2/Complexes/html/___Working_spwith_sp__Ext.html).

## Connecting maps, products and splittings

A `ShortExact` object represents $0\to A\xrightarrow{j}B\xrightarrow{\pi}C\to0$. `check_short_exact` tests injectivity and surjectivity as well as exactness in the middle. Given a resolution of $M$, [`connecting_map`](include/morphe/algebra/extensions.hpp) constructs

$$
\operatorname{Tor}_i(M,C)\longrightarrow\operatorname{Tor}_{i-1}(M,A)
\quad\text{or}\quad
\underline{\operatorname{Ext}}^i(M,C)\longrightarrow\underline{\operatorname{Ext}}^{i+1}(M,A).
$$

Lift each representative under the projection, take its differential and solve for the result under the inclusion. At both lifting steps, target relations are allowed. A change of lift changes the answer by a boundary. These are the connecting maps in the **second variable**. The first Tor connecting map starts at $i=1$. See [Stacks Project Lemma 10.75.2](https://stacks.math.columbia.edu/tag/00M0) and the [Macaulay2 connecting-map examples](https://macaulay2.com/doc/Macaulay2-1.23/share/doc/Macaulay2/Complexes/html/_connecting__Tor__Map_lp__Module_cm__Matrix_cm__Matrix_rp.html).

`hom_class` and `hom_morphism` convert between an actual degree-preserving map and its class in internal Ext at cohomological and internal degree zero. A related construction turns an extension into an element of $\underline{\operatorname{Ext}}^1(C,A)_0$.

```cpp
#include <morphe/algebra/extensions.hpp>
#include <iostream>

int main() {
  using namespace morphe::algebra::ideals;
  Ring r{2};
  auto x = Polynomial::variable(r, 0), y = Polynomial::variable(r, 1);
  auto k = graded_quotient(r, {x, y});
  auto a = graded_quotient(r, {x, y}, 1);
  auto b = graded_quotient(r, {x*x, y});
  ShortExact e{a, b, k, {r, 1, {{x}}}, k.identity()};
  auto cls = extension_class(e);
  auto end = DerivedComplex(Derived::ext, k, k);
  auto id = hom_class(end, k.identity());
  auto delta = connecting_map(Derived::ext, end.first(), e, 0);
  std::cout << (delta.apply(id) == cls.coordinates) << ' '
            << cls.splitting.has_value() << '\n';

  DerivedComplex group(Derived::ext, k, a);
  auto rebuilt = make_extension(group, cls.coordinates);
  auto trivial = make_extension(group, Polys(2, Polynomial(r)));
  std::cout << (extension_class(rebuilt).coordinates == cls.coordinates) << ' '
            << extension_class(trivial).splitting.has_value() << '\n';
}
```

The first line prints `1 0`. The connecting map sends the identity to the class of the sequence, and the double point has no splitting. Any lift of its quotient generator has nonzero product with $x$. The second line prints `1 1`. Reconstruction preserves the extension class. A zero class gives a section of the projection.

Here is the convention for the [classification of extensions](https://stacks.math.columbia.edu/tag/010I) and [Yoneda composition](https://stacks.math.columbia.edu/tag/06XP).

- `extension_class` lifts $F_0(C)\to C$ to $b:F_0(C)\to B$. The defect $bd_1$ factors through $j$, defining a cocycle $\phi:F_1(C)\to A$. If $\phi=q d_1$ in $A$, the corrected lift $b-jq$ descends to a map $C\to B$. The library checks this descended map and verifies its composite with $\pi$. The optional splitting is empty for a nonzero class.
- `make_extension` takes a degree-zero Ext¹ class with representative $\phi$ and forms the middle module $(A\oplus F_0(C))/\langle(-\phi(u),d_1u)\rangle$, using the original presentation of $A$. This sign convention ensures $\delta(\mathrm{id}_C)=[\phi]$. Equivalent sequences can have different middle presentations.
- `yoneda_product(after, p, v, before, q, u)` composes $v\in\underline{\operatorname{Ext}}^p(B,C)$ after $u\in\underline{\operatorname{Ext}}^q(A,B)$. It accepts arbitrary internal degrees. The two presentations of $B$ must agree literally. Lift the cocycle for $u$ to $U_0:F_q(A)\to F_0(B)$, then solve $d_i^B U_i=U_{i-1}d_{q+i}^A$. Apply the cocycle for $v$ to $U_p$ and take the class. This uses the unsigned resolution-tail convention for splicing. Output coordinates use `DerivedComplex(Derived::ext, before.first(), after.second(), before.options()).at(p+q)`. See [Witherspoon, *Hochschild Cohomology for Algebras*, §2.2](https://people.tamu.edu/~sjw/pub/gsm204.pdf).

## Scope and cost

These methods work for finite homogeneous presentations over a standard graded polynomial ring with rational coefficients. Maps between presented modules preserve the internal degree. Signed degrees make translation, dual shifts and degree-zero extension classification explicit. A module over a quotient ring would require resolving over that ring to obtain its relative derived functors. For another distinction, computing global Ext on projective varieties involves sheaf cohomology and truncation choices. [Brown et al., *Computing global Ext for complexes* (2025 preprint)](https://arxiv.org/abs/2509.25103) treats bounded complexes of coherent sheaves. This library computes the algebraic module groups over the ambient polynomial ring.

Finite termination follows from module Gröbner completion and the Hilbert syzygy bound of $n$ differentials per minimal resolution. Each requested homology involves a pullback, completion, kernel computation, representative reductions and a further resolution of the answer. A comparison needs at most $n$ free lifting problems. A Yoneda product needs at most $p$ further lifts. Each lift requires a basis completion and one reduction per right-hand column. The free terms are stored densely in module coordinates with sparse polynomials. A block of $r$ copies of a presentation of size $a\times b$ occupies $r^2ab$ polynomial slots. Gröbner work and coefficient growth can dominate these costs and grow doubly exponentially with the number of variables. The [resolution guide](resolutions.md) gives the basis conventions and limits.

`ModuleOptions` enforces per-completion budgets. A budget failure raises `std::length_error`. Invalid presentations and non-descending maps raise `std::invalid_argument`. Invalid comparisons give false in the verification functions. Arithmetic degree overflow raises `std::overflow_error`. Degree spans and translated shifts must fit the checked integer ranges. Hilbert-series queries have a configurable maximum normalized numerator degree, default 100,000. No partial answer is returned after a limit failure.

## Verification

From the morphe root, build the five offline checks.

```sh
cmake -S . -B build/derived -DCMAKE_BUILD_TYPE=Release -DMORPHE_CHECKS=ON
cmake --build build/derived --parallel 2 --target \
  check_morphe_graded_modules check_morphe_derived check_morphe_derived_reference \
  check_morphe_derived_intersection check_morphe_extensions
ctest --test-dir build/derived --output-on-failure \
  -R '^check_morphe_(graded_modules|derived|derived_reference|derived_intersection|extensions)$'
```

The tests include Koszul exterior powers, shifted principal annihilators, exactness of both long sequences, a nontrivial correction producing a splitting, 25 round trips of extension classes, products of distinct exterior generators, noncommuting endomorphisms, and tampering with comparisons and homotopies.

[`derived_reference.sing`](tests/derived_reference.sing) is an optional independent calculation with [Singular's `homolog.lib`](https://www.singular.uni-kl.de/web/lib/homolog.html). Run `Singular -q algebra/tests/derived_reference.sing`. The reference was checked with Singular 4.4.1. Over $\mathbb Q[x,y,z,w]$ it compares the twisted cubic cone $A$, the Artinian quotient $B=R/(x^2,xy,y^2,z^2,w^2)$ and the cokernel $C$ of the matrix with columns $(x,0),(y,x),(z,y),(w,z),(0,w)$. Each row gives a homological index and two triples for Tor and Ext. Each triple measures the dimension of $H$, of $H/(x,y,z,w)H$ and of $H/(x+y)H$.

| Pair | Tor lengths in degrees 0–4 | Ext lengths in degrees 0–4 |
| --- | --- | --- |
| $A,B$ | 7, 15, 8, 0, 0 | 9, 16, 7, 0, 0 |
| $C,B$ | 5, 21, 33, 23, 6 | 6, 23, 33, 21, 5 |
| $B,C$ | 5, 21, 33, 23, 6 | 5, 21, 33, 23, 6 |

[The offline comparison](tests/check_derived_reference.cpp) checks all three invariants of every group. It also enumerates standard module terms separately to check the signed Hilbert strands, and compares Tor with the two arguments reversed using different module orders. Equality of these numbers alone would not certify arbitrary maps. Separate tests check the map identities in the presented modules.
