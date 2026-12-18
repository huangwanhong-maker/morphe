# Finite arithmetic tensor geometry

[OpenAI, *Arithmetic tensor geometry*](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/README.md) is a December 2026 preprint. This implementation follows sections 1.1–1.2 and uses Theorem 1.1 as an explicit mathematical assumption for the spectral bounds. The exact arithmetic checks stand separately. The [companion preprint on adelic comparison](https://github.com/openai/math/blob/main/preprints/Adelic-comparison-for-tensors-and-Hodge-filtrations-December-11-2026/README.md) deals with more general data.

## Compute with labels before allocating

```cpp
#include <morphe/algebra/arithmetic_tensor.hpp>
using namespace morphe::algebra::tensor;
Placement p{{0,0},{3,0},{0,4}};
SharedIndices y(p,{{{0,1,2},2}});
auto cost = y.cost();                  // [6,6]
auto rank = y.cut_rank({1});           // 2
auto dense = y.expand();               // shape (2,2,2)
auto cross = dense.flatten({1,0});     // rows (i1,i0), columns i2
auto scalar = contract(dense,dense,{0,1,2},{0,1,2});
```

A label on I ranges independently over d values with the same value used at every site in I. At each site the labels are grouped in input order, last coordinate fastest. A cut has exact rank equal to the product of dimensions of labels that cross it. Each such label contributes an identity matrix embedded by independent vectors on either side. Other labels contribute nonzero rank-one factors. Dimensions and ranks use arbitrary precision. Dense expansion defaults to a million entries and rejects overflow. `Tensor` itself accepts arbitrary positive sizes subject to addressable memory. A rank-zero tensor (empty shape) is a scalar.

A rational point is needed per site. Group coincident sites first. Cost sums half-hull perimeter times log₂ d. A segment contributes its length, a singleton zero. Hull orientation is exact. Square roots are bounded by integer comparisons, binary logarithms by interval squaring with an early stop on an undecidable bit. Bounds are closed rational intervals. Powers of two and integral lengths are exact. For the triangle above, the wire from 1 to 2 costs five bits of weighted length. Extending it to 0 costs one more.

## What cut ranks miss

For dimension d, form U by adding the three tensors that fix one index to zero and equate the other two in 1,…,d−1. For every one-site cut, the rows have disjoint nonempty supports. U and the full three-site diagonal both have rank d across every cut. U is a sum of restrictions of three dimension d−1 wires. By the direct-sum argument of section 1.2, `sum_upper` bounds P(U) above by the maximum wire cost plus Δ(S) log₂ 3. On the 3–4–5 triangle at d = 1024 this is below 60, the diagonal cost. Under the preprint’s monotonicity result, U cannot restrict to that diagonal. Equality or overlapping enclosures gives no decision. A proposed map can be verified directly with `restrict_by` on small instances.

## Finite two-error calculation

`two_errors(y,z,g,b,q)` checks the shape, b ≥ 0, q ≥ 1, 2ᵇZ integral and G divisible by 2ᑫ. It derives L = Y − Z − G and returns the exact squared relative Frobenius norm r, bounds on α = log₂(1 + 3√r), and β = b/(b+q). When there are at least two sites and the upper bound on α + β is below one, `spectral_lower` is the conservative right side of the rearranged estimate (1.1)

> P(Z) ≥ (1 − α − β) w(Y) − (α + β) diam(S) log₂ Dᵧ − Δ(S) log₂ 3.

Dᵧ counts **all** dense entries. A large divisible G does not enter the norm of L. A missing bound indicates an unmet or unresolved hypothesis. This computes neither the spectral supremum for general tensors nor an asymptotic rate from finite samples. The precision and dyadic exponents are limited to 4096 bits. Run `check_morphe_arithmetic_tensor` for independent checks of the enclosures by integer powering, rectangular restrictions, grouped products, disjoint sums, and both failure modes of the grid test.
