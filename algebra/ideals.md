# Exact polynomial systems

Use `<morphe/algebra/ideals.hpp>` with `morphe::algebra`. A monomial lists nonnegative exponents in variable order. The ground field is ℚ. Orders belong to the ring, so multiplying across orders fails.

```cpp
using namespace morphe::algebra::ideals;
Ring r{2, Order::lex};
auto x = Polynomial::variable(r,0), y = Polynomial::variable(r,1);
Polynomial one(r,1);
Polys equations{x*y-one, y*y-x};
auto b = groebner(r,equations);
auto proof = b.reduce(x*x*x-one);
auto q = quotient(b);
```

Here `verify(b,equations)` checks both ideal inclusions, monicity, interreduction and **all** critical pairs. Buchberger construction skips only pairs of relatively prime initials. Every division satisfies `f = combine(coefficients, inputs, r) + remainder`. For `divide` the inputs are the divisors supplied, and for `b.reduce` they are the original generators, preserving duplicates and zero slots. A zero remainder proves membership. A nonzero remainder proves nonmembership when the divisors form a Gröbner basis. Certificates use exact polynomials, so the identity can be checked separately from the search.

In this example the basis is x − y², y³ − 1. The quotient is three dimensional. Each matrix column is multiplication of one standard monomial by a coordinate modulo the ideal. The matrices commute and obey the input equations. Nilpotents retain multiplicity. `quotient` rejects positive dimension and limits the dense matrix dimension to 512 by default.

`eliminate_prefix` projects away the first variables using lex. The resulting ideal describes the Zariski closure of the projection. Changing the returned order can require recomputing a basis. `saturate(I,h)` eliminates a new t from I + (1 − th). This removes components supported on h = 0 and takes closure. `singular_hypersurface` retains the equation alongside every partial derivative. The cusp y² = x³ has tangent dimension two at the origin and a singular scheme of length two. Tangent dimension by itself gives no local dimension test.

These are reference algorithms for small systems. Even with sparse terms, intermediate bases and certificate rows can grow rapidly. Use [Macaulay2](https://macaulay2.com/doc/Macaulay2/share/doc/Macaulay2/Macaulay2Doc/html/_gb.html) or another independent system for larger comparisons. For the algebra see Cox, Little and O’Shea, *Ideals, Varieties, and Algorithms*, chapters 2–4.
