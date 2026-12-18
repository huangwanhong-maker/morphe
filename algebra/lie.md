# Rational Lie algebras and their cohomology

`<morphe/algebra/lie.hpp>` adds exact, finite-dimensional calculations to
`morphe::algebra`. All scalars are `morphe::arithmetic::Rational` and all
matrices are `FieldMatrix<Q>`. The interface resides in
`morphe::algebra::lie`.

## An example with a nontrivial central extension

```cpp
#include <morphe/algebra/lie.hpp>
#include <iostream>

int main() {
  using namespace morphe::algebra::lie;
  const auto h = Algebra(2).central_extension({1});
  const ChevalleyEilenberg ce(h);
  for (auto b : ce.betti_numbers()) std::cout << b << ' ';
  std::cout << '\n';                       // 1 2 2 1
  const Vector x{1,0,0}, y{0,1,0}, z{0,0,1};
  const auto xy = ce.wedge(1,x,1,y);
  const auto xz = ce.wedge(1,x,1,z);
  for (auto a : ce.cohomology(2).coordinates(xy))
    std::cout << a.str() << ' ';           // 0 0
  std::cout << '\n';
  for (const auto& term : h.central_extension(xz).lower_central_series())
    std::cout << term.cols << ' ';         // 4 2 1 0
}
```

The abelian plane extended by the area form gives the Heisenberg algebra
$[X,Y]=Z$. On its dual $dz=-x\wedge y$. The area form pulled back from
the plane is now exact. The two-form $x\wedge z$ gives another extension
whose nilpotency class rises to three.

## Input and structure

* `Algebra(n, {{i,j,k,c}, ...})` sets the coefficient of $e_k$ in
  $[e_i,e_j]$. Use distinct triples with $0\le i<j<n$, $0\le k<n$,
  and nonzero coefficients. Other entries follow by antisymmetry or are
  zero. The constructor checks Jacobi on every basis pair by comparing
  $[\mathrm{ad}_i,\mathrm{ad}_j]$ with $\mathrm{ad}_{[e_i,e_j]}$.
  `constant(i,j,k)` accepts either orientation. `bracket(x,y)` takes
  coordinate vectors.
* `Algebra::from_matrices` accepts independent, equally sized square
  matrices. It solves for every commutator in this basis and rejects a
  span that is not closed. The `adjoint(i)` matrix acts on columns.
* `center()` solves the common kernel of the adjoints.
  `killing()` computes $K_{ij}=\mathrm{tr}(\mathrm{ad}_i\mathrm{ad}_j)$.
  In characteristic zero, `semisimple()` tests nondegeneracy and
  `radical()` gives the solvable radical
  $[\mathfrak g,\mathfrak g]^{\perp_K}$. For the two-dimensional affine
  algebra the radical is the whole algebra and $\ker K$ has dimension
  one. See [Etingof, §16, Cartan's criteria](https://ocw.mit.edu/courses/18-755-lie-groups-and-lie-algebras-ii-spring-2024/mit18_755_s24_lec_full.pdf#page=90)
  and [Miličić on the radical](https://eclass.upatras.gr/modules/document/file.php/PHY1907/%CE%94%CE%99%CE%94%CE%91%CE%9A%CE%A4%CE%99%CE%9A%CE%9F%20%CE%A5%CE%9B%CE%99%CE%9A%CE%9F/Lie%20Groups%20Milicic.pdf#page=123).
* Subspaces are returned as independent matrix columns in the original
  coordinates. `derived_series()` starts at $S=\mathfrak g$ and replaces
  $S$ by $[S,S]$. `lower_central_series()` replaces it by
  $[\mathfrak g,S]$. Each list includes zero if reached and otherwise
  ends at the first stable ideal, included once. `solvable()` and
  `nilpotent()` test for a zero final term in the respective lists.

## Cohomology

The [Chevalley–Eilenberg construction](https://doi.org/10.1090/S0002-9947-1948-0024908-8)
evaluates alternating maps on increasing tuples of basis elements.
`ChevalleyEilenberg(g)` uses trivial scalar coefficients.
`ChevalleyEilenberg(g, g.adjoint_module())` computes adjoint cohomology,
whose degree one measures outer derivations. A general `Module{m,action}`
supplies one $m\times m$ matrix $\rho_i$ per basis element. The constructor
verifies $[\rho_i,\rho_j]=\rho([e_i,e_j])$. For zero-based indices,

$$
\begin{aligned}
(d\omega)(x_0,\ldots,x_k)
={}&\sum_i(-1)^i\rho(x_i)\omega(x_0,\ldots,\widehat{x_i},\ldots,x_k)\\
 &+\sum_{i<j}(-1)^{i+j}\omega([x_i,x_j],x_0,\ldots,
 \widehat{x_i},\ldots,\widehat{x_j},\ldots,x_k).
\end{aligned}
$$

`tuples(k)` lists the lexicographic order. For each tuple the $m$ output
coordinates are contiguous. `differential(k)` maps degree $k$ to $k+1$,
including the zero-row terminal map. `apply(k,x)` multiplies by this matrix.
`betti_numbers()` computes the dimensions by adjacent ranks.
`cohomology(k)` returns the cocycles, coboundaries and one independent
representative per class. Exact elimination first retains a basis of
the image, then extends it within the kernel. `coordinates(z)` gives
coordinates modulo coboundaries and rejects a nonclosed cochain.
Representatives depend on the input basis and the order of pivots.

`wedge(p,x,q,y)` uses the signed shuffle product for scalar trivial
coefficients. `central_extension(omega)` takes any scalar two-form in
the same lexicographic order and adds a final central basis vector $u$
with $[x,y]'=[x,y]+\omega(x,y)u$. Jacobi rejects a nonclosed form.
Cohomologous forms yield equivalent extensions.

## Independent checks and limits

`tests/check_lie.cpp` compares the three-, five- and seven-dimensional
Heisenberg algebras with the characteristic-zero dimensions
$\binom{2r}{k}-\binom{2r}{k-2}$ for $k\le r$, completed by duality
for dimension $2r+1$ ([formula and references](https://www.math.auckland.ac.nz/~jambor/papers/cohomology_heisenberg.pdf#page=1)).
The adjoint checks at ranks one and two use
[Fialowski and Mandal, §3 (2025)](https://viam.science.tsu.ge/publishing/proceedings/vol75/Cohomology-Heisenberg-Lie-algebra-10-31-2025.pdf#page=6).
Other tests recover $\mathfrak{sl}_2$ from two-by-two matrices, compare
its Killing form with $4\,\mathrm{tr}(XY)$, check a perfect semidirect
product with a two-dimensional radical and verify $d^2=0$ and quotient
coordinates for every tested complex. In an affine-line character a
shift of $2^{-160}$ away from resonance changes both positive-degree
cohomology groups, exercising exact pivots.

A degree-$k$ space has dimension $m\binom{n}{k}$. The implementation is
dense and intended for small examples. The third constructor argument
`max_entries` defaults to one million, bounding total differential entries
and each potential square kernel workspace separately. This is a growth
guard. Memory also depends on the exact integers, tuple indices and
elimination temporaries. Field extensions, integral torsion, infinite
algebras, isomorphism classification and integration to Lie groups are
outside the interface.
