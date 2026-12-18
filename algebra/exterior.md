# Exterior and Clifford algebra over the rationals

Include `<morphe/algebra/exterior.hpp>` and link `morphe::algebra`.
Basis vectors have indices starting at zero. A `Multivector` stores
coefficients of increasing **exterior** basis blades, including the
scalar at mask zero. The bit mask allows dimensions 0 through 64.

```cpp
using namespace morphe::algebra::exterior;
Matrix metric(3,3);
metric(0,1) = metric(1,0) = 1;
metric(2,2) = 1;
Clifford space(metric);
auto u = Multivector::basis(3,0), v = Multivector::basis(3,1);
auto area = wedge(u,v);
auto uv = space.product(u,v);    // 1 + u wedge v
auto image = space.reflect(u+v,u);  // -v
auto factors = factor(area);
bool exact = factors && factors->recompose() == area;
```

Both $u$ and $v$ are null, yet $u+v$ is a valid reflection normal.
The matrix can be indefinite or singular. All calculations use the
supplied coordinate order and orientation.

## Subspaces and linear maps

- `wedge` uses the parity of the permutation sorting two disjoint sets.
  For a linear map $F:V\to W$, `exterior_power(F,a)` replaces each
  generator with its image and wedges in order. On a basis blade the
  coefficients are the corresponding minors. The top exterior power of
  a square matrix therefore multiplies the volume blade by its determinant.
- `factor(a)` chooses a nonzero Plücker coordinate $p_I$, sets rows $I$
  of a candidate column basis to the identity and fills the other rows
  from signed single-row replacement minors divided by $p_I$. Any
  representing frame can be put into this chart. Recomposition tests
  **all** its minors against the input, so success proves decomposability.
  Zero, mixed-grade elements and nonsimple homogeneous elements give an
  empty optional. The columns span the subspace and the scale restores
  the original orientation and magnitude.
- `complement` maps each basis blade $e_I$ to the signed complementary
  blade satisfying $e_I\wedge C(e_I)=e_1\wedge\cdots\wedge e_n$ with
  indices written here in mathematical order. The regressive product is
  $C^{-1}(C(a)\wedge C(b))$. For two subspaces spanning the ambient
  space it represents their intersection. A zero result does not by
  itself determine the intersection dimension.

## Metric conventions

The relation is $uv+vu=2g(u,v)$. Left multiplication by a vector is
exterior multiplication plus metric contraction. Recursing via
$(u\wedge A)B=u(AB)-(\iota_u A)B$ handles cross terms in a nonorthogonal
basis. Each product memoizes the action of sub-blades on its right input.
The recursion ends because the left grade decreases. Dense inputs or
frames can have exponentially many terms even when the answer is sparse.

`reverse` reverses basis factors and `involute` changes the sign of odd
grades. `pairing(a,b)` takes the scalar part of $\widetilde a b$.
For equal grades the rational Hodge operator satisfies

$$
a\wedge \star b=\langle a,b\rangle\,e_{\rm vol},
\qquad
\star^2|_{\Lambda^k}=(-1)^{k(n-k)}\det(g)\,\mathrm{id}.
$$

The volume here is the ordered coordinate blade. A metric-normalized
volume can require a square root outside ℚ. The formula remains a linear
map for singular metrics, where inversion is generally impossible.
`reflect(v,a)` implements the twisted adjoint action of a nonisotropic
normal on every grade. Multiply reflections to construct orthogonal maps.

## Checks and related work

The tests compare induced maps with pullbacks of the metric, check the
volume square and exhaust all basis triples in four distinct metrics in
dimension three. They include a null frame, two singular forms, the
Grassmann quadric in dimension four and the highest permitted mask bit.

[Meinrenken's Clifford algebra notes](https://www.math.toronto.edu/mein/teaching/LieClifford/cl2.pdf)
give the exterior representation. The 2026 [geometric algebra survey](https://arxiv.org/abs/2610.30121)
and [Clifford sheaf preprint](https://arxiv.org/abs/2610.01322) explore
learned maps and local geometric representations. This implementation
can check exact covariance identities for small rational examples.
Training and approximate floating-point solvers are outside this library.
