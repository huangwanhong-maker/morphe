# Polynomial modules and minimal graded free resolutions

Three quadratic equations define the affine cone over the twisted cubic in four-space. Why do they cut the dimension down by two? How much information do higher-degree equations add? The first question concerns codimension. The second asks for the relations among equations and the relations among those relations. A graded free resolution records all these dependencies and gives a second way to calculate the Hilbert series.

Link the C++20 target `morphe::algebra`. All three headers extend `morphe::algebra::ideals` over the exact rational field. They reuse [sparse polynomial arithmetic](ideals.md), the [graded quotient interface](graded.md) and [field matrix ranks](include/morphe/algebra/field_matrix.hpp).

| Header | Computation | Evidence returned |
| --- | --- | --- |
| [polynomial_modules.hpp](include/morphe/algebra/polynomial_modules.hpp) | Free-module division, reduced Gröbner bases, syzygies, pullbacks and intersections | Original-generator coefficients and maps into both sources |
| [resolutions.hpp](include/morphe/algebra/resolutions.hpp) | Minimal graded resolutions of finitely presented modules and quotient rings | Polynomial differentials, degree shifts, maps comparing cokernels, exactness checks and numerical invariants |
| [monomial_betti.hpp](include/morphe/algebra/monomial_betti.hpp) | Multigraded Betti numbers of monomial quotients via Taylor strands | Multiplicities in each exponent vector and the resulting ordinary graded table |

## Worked example 1 · The twisted cubic

```cpp
#include <morphe/algebra/resolutions.hpp>
#include <iostream>

int main() {
  using namespace morphe::algebra::ideals;
  Ring r{4};
  auto a = Polynomial::variable(r, 0), b = Polynomial::variable(r, 1);
  auto c = Polynomial::variable(r, 2), d = Polynomial::variable(r, 3);
  Polys f{a*c - b*b, a*d - b*c, b*d - c*c};
  auto resolution = quotient_resolution(r, f);
  if (!verify_resolution(resolution, ideal_presentation(r, f))) return 1;
  auto v = graded_invariants(resolution);
  std::cout << v.betti.at(1,2) << ' ' << v.betti.at(2,3) << '\n'
            << *v.projective_dimension << ' ' << *v.regularity << ' ' << *v.depth << '\n'
            << *v.hilbert.dimension << ' ' << v.hilbert.multiplicity().str()
            << ' ' << v.hilbert.at(10).str() << '\n';
}
```

The output is

```text
3 2
2 1 2
2 3 31
```

For R = ℚ[a,b,c,d] the resolution is

```text
0 → R(−3)² → R(−2)³ → R → R/I → 0.
```

There are three quadratic equations and two independent cubic relations. For the equations in the displayed order the coefficient vectors (c,−b,a) and (d,−c,b) are such relations. Multiplying their entries by the respective equations and adding gives zero. The solver may choose a different basis of the same syzygy module.

The Hilbert series is (1−3t²+2t³)/(1−t)⁴ = (1+2t)/(1−t)². Thus the cone has dimension two, its projective curve has degree three, and the degree-ten component has dimension 31. In general, codimension alone does not count defining equations.

## Matrices and membership

`ModuleMap{ring, rows, columns}` acts on columns. Each entry of `columns` is a `Polys` vector of length `rows`. The source rank is `columns.size()`. Keeping both sizes allows zero maps with empty sources or targets. `module_image(A,x)` evaluates Ax and `module_compose(A,B)` forms AB.

`module_divide(x,A)` divides by the ordered columns of A. For arbitrary nonzero divisors the remainder depends on their order. `module_groebner(A)` computes a reduced basis G and a matrix U with AU = G. Then `basis.reduce(x)` returns coefficients c and remainder r satisfying x = Ac + r. The remainder vanishes exactly for membership in the image. `verify_module_basis(basis,A)` checks both inclusions, the lift identity, monicity, reducedness and all required critical pairs.

Two module orders are available. In `term_first`, the given lexicographic or graded reverse lexicographic order compares monomials first and lower component indices break ties. In `position_first`, lower indices come first and the ring order acts inside each component.

A multiple can cancel a leading term only in the same component. Thus critical pairs are formed between columns with the same leading position. For example, consider the two columns (x,1) and (y,0) of ℚ[x,y]². Their leading monomials are coprime. The critical combination y(x,1)−x(y,0) = (0,y) exposes a new leading position. Skipping it would give a false nonmembership result. Each nonzero remainder strictly enlarges the leading monomial submodule, so this completion terminates by Noetherianity.

## Kernels, inverse images and intersections

For arbitrary polynomial columns F, `module_syzygies(F)` returns generators of the kernel in the **original source coordinates**. The map can be rectangular, redundant and inhomogeneous.

Write G = FU for the module Gröbner basis and F = GV for reductions of the original columns. Standard representations of the same-position pairs give the relations of G by Schreyer's theorem. Their images under U belong to ker F. Include the columns of I−UV as well. Indeed, for any z in ker F,

```text
z = (I − UV)z + U(Vz),     G(Vz) = 0.
```

This proves generation and explains why deleting a redundant or zero input without recording its relation would lose part of the kernel. The algorithm uses full reductions. [Eröcal, Motsak, Schreyer and Steenpaß](https://arxiv.org/abs/1502.01654) discuss more efficient ways of lifting syzygies.

`module_pullback(A,B)` computes generators (u,v) of the kernel of [A −B], so Au = Bv. The left projection generates the inverse image of im B under A. Their common image generates the intersection. `module_intersection(A,B)` completes that image and lifts the reduced basis to both sources.

```cpp
#include <morphe/algebra/polynomial_modules.hpp>
#include <iostream>

int main() {
  using namespace morphe::algebra::ideals;
  Ring r{3};
  auto x = Polynomial::variable(r,0), y = Polynomial::variable(r,1);
  auto z = Polynomial::variable(r,2);
  ModuleMap a{r,1,{{x},{y}}}, b{r,1,{{y},{z}}};
  auto common = module_intersection(a,b);
  if (module_compose(a,common.left) != common.elements ||
      module_compose(b,common.right) != common.elements) return 1;
  auto expected = module_groebner({r,1,{{y},{x*z}}});
  std::cout << (common.elements == expected.elements) << '\n';
}
```

This prints `1`, checking (x,y) ∩ (y,z) = (y,xz) with witnesses in both presentations.

## From a presentation to a minimal resolution

The general call `minimal_resolution(A, target_shifts, options)` resolves the cokernel of A. Each target summand R(−s) has its generator in internal degree s ≥ 0. Empty shifts mean every target generator has degree zero. Every variable has degree one. Each nonzero term of each column must have the same **shifted** degree within that column. For a monomial m in component i this is deg(m)+sᵢ. Zero columns are allowed. `quotient_resolution(r, f)` is the specialization to the one-row presentation of R/(f).

1. **Eliminate units.** A homogeneous column containing a nonzero scalar in component i expresses that generator in terms of the others. Substitute the expression in all remaining relations and in the images of the original generators. Record the projection to the surviving generators and the section choosing their original representatives. For example, with shifts (0,1), the columns (x,1) and (0,y) present R/(xy). The second generator maps to −x times the first.
2. **Select minimal generators.** Sort candidate columns by increasing shifted degree. Keep a column precisely when its normal form modulo the previously selected columns is nonzero. Complete the new critical pairs before testing the next column. At each degree this picks independent generators modulo lower-degree multiples and earlier choices of that degree. Equivalently, the survivors give a basis after quotienting the generated submodule by its homogeneous maximal ideal multiple.
3. **Resolve the kernel.** Use those columns as a differential. Generate its full kernel as above, assign the preceding source shifts to the new target and repeat. A scalar entry in a higher differential would express a chosen generator in terms of the others, contradicting minimality. Hilbert's syzygy theorem bounds the length by the number of variables. The implementation treats a violation as an error and never returns a truncated resolution.

The result stores the shifts of Fᵢ in `shifts[i]` and the matrix Fᵢ₊₁ → Fᵢ in `differentials[i]`. `verify_resolution` checks the projection and section descend to mutually inverse maps on cokernels. It checks all dimensions, homogeneous degrees, positive-degree entries and zero compositions. It also regenerates every kernel and tests containment in the next image, including injectivity at the last term. A complex with its top syzygy omitted may still have zero compositions. [The tests](tests/check_resolutions.cpp) include exactly that counterexample.

### Reading the invariants

Use `graded_invariants` on a minimal resolution. Verify externally supplied data first. The function checks degrees and shape, and uses exact polynomial-module identities already certified by `verify_resolution`.

| Quantity | Convention |
| --- | --- |
| `betti.at(i,j)` | Number of summands R(−j) in Fᵢ. Some [Macaulay2 displays](https://macaulay2.com/doc/Macaulay2/share/doc/Macaulay2/Macaulay2Doc/html/___Hilbert_spfunctions_spand_spfree_spresolutions.html) use row j−i. This API takes internal degree j. |
| `projective_dimension` | Largest i with Fᵢ nonzero |
| `regularity` | Castelnuovo–Mumford regularity max(j−i) over nonzero Betti entries |
| `depth` | n minus projective dimension at the homogeneous maximal ideal by [Auslander–Buchsbaum](https://stacks.math.columbia.edu/tag/090U) |
| `hilbert` | The alternating sum of the shifts divided by (1−t)ⁿ, with all common factors of 1−t cancelled |

All values refer to the presented module. For an ideal presentation they refer to **R/I**. For the zero module the Betti table and numerator are empty. Dimension, projective dimension, regularity and depth are absent. A free module can have nonzero regularity due to its declared shifts.

## Worked example 2 · A five-cycle of incompatible pairs

Suppose five options are arranged in a cycle and adjacent options cannot occur together. Give each option a variable and impose a monomial relation xᵢxᵢ₊₁ = 0 for each edge, with indices modulo five. Surviving monomials record multisets whose support contains no conflicting pair. For positive total degree d there are five pure powers and five allowed pairs with d−1 positive splits each, giving 5d possibilities.

```cpp
#include <morphe/algebra/monomial_betti.hpp>
#include <iostream>

int main() {
  using namespace morphe::algebra::ideals;
  Ring ring{5};
  Polys edges;
  for (std::size_t i=0; i<5; ++i)
    edges.push_back(Polynomial::variable(ring,i) * Polynomial::variable(ring,(i+1)%5));
  auto t = monomial_betti(ring,edges);
  auto r = quotient_resolution(ring,edges);
  auto v = graded_invariants(r);
  if (t.graded != v.betti || !verify_resolution(r,ideal_presentation(ring,edges))) return 1;
  std::cout << t.graded.at(1,2) << ' ' << t.graded.at(2,3) << ' '
            << t.by_multidegree.at({1,1,1,1,1}).at(3) << ' '
            << v.hilbert.at(6).str() << '\n';
}
```

The output `5 5 1 30` records five quadratic generators, five linear dependencies among them in internal degree three, one higher relation in degree five and 30 surviving monomials in degree six.

### How the second computation works

For a monomial ideal the Taylor resolution indexes summands by subsets S of its minimal monomial generators, including the empty subset in degree zero. A subset has homological degree |S| and multidegree given by the exponent vector of its least common multiple. The boundary deletes one generator with alternating sign and coefficient lcm(S)/lcm(face).

Tensor with the residue field by setting all variables to zero. A boundary entry survives exactly when deletion preserves the lcm. Group the resulting rational matrices by exponent vector. In each degree i subtract the outgoing and incoming ranks from the number of subsets. The resulting homology dimension is the multigraded Betti number. This explains why the three edges of a triangle give two independent syzygies at multidegree (1,1,1). Three pairs share the same lcm and the full triple contributes a rank-one incoming boundary.

The calculation is independent of polynomial-module division. For the relationship of multidegrees to the lcm lattice see [Gasharov, Peeva and Welker](https://www.intlpress.com/site/pub/files/_fulltext/journals/mrl/1999/0006/0005/MRL-1999-0006-0005-a005.pdf). Ranks here are over ℚ. Changing the characteristic can change Betti numbers.

## Method selection and current research

* For a single membership query or a quotient Hilbert series, [ideal certificates](ideals.md) and [initial-ideal counting](graded.md) already suffice. For explicit higher relations, use the module resolution. [Berkesch and Schreyer](https://library2.msri.org/books/Book67/files/150122-Berkesch.pdf) develop the role of syzygies in computations with curves.
* For small monomial generating sets, Taylor strands retain the full multigrading. [Barile–Macchia resolutions](https://arxiv.org/abs/2211.04640) use discrete Morse methods to reduce cellular resolutions. [A December 2026 preprint](https://arxiv.org/abs/2612.00634) studies when Morse resolutions carry compatible differential graded multiplication. The present routines compute maps and homology ranks without constructing a multiplication.
* [Computational Aspects of the Short Resolution](https://arxiv.org/abs/2504.12019) studies resolutions over a Noether normalization, including weighted gradings and examples of characteristic dependence. The present minimal resolution works over the original standard-graded ring. A resolution over a different base ring can have different length and ranks.

The routines are intended for explicit small systems. Coefficients, term counts and intermediate bases can grow rapidly. `ModuleOptions` defaults to at most 2,048 basis columns before interreduction and 100,000 eligible pairs per completion, with at most 10,000 candidate relations per kernel. These counts do not bound the size of one polynomial. `graded_invariants` limits the internal degree for the dense Hilbert numerator to 100,000 by default. `TaylorLimits` defaults to 65,536 subsets and 1,000,000 entries per dense strand matrix. The number of subsets grows as 2ᵐ in the number m of minimal generators. Limit failures raise `std::length_error`. Polynomial exponent and shifted-degree overflow are also checked.

## Independent checks and reproduction

[The SymPy reference](tests/resolutions_reference.py) computes homology of the Koszul complex on the variables with coefficients in the quotient. It builds multiplication on standard monomials, then uses exact matrix ranks in each tested internal degree. This independently checks the displayed Betti tables through the stated finite cutoffs. The same script obtains reference polynomial syzygies for two rectangular presentations. The C++ checks compare submodules, allowing different choices of basis.

From the Morphe root, run

```sh
cmake -S . -B build/resolutions -G Ninja -DMORPHE_CHECKS=ON
cmake --build build/resolutions --target check_morphe_polynomial_modules check_morphe_resolutions check_morphe_monomial_betti
ctest --test-dir build/resolutions -R '^check_morphe_(polynomial_modules|resolutions|monomial_betti)$' --output-on-failure
python3 algebra/tests/resolutions_reference.py
```

The Python reference is optional. The C++ library and its checks retain the existing Morphe arithmetic dependency.
