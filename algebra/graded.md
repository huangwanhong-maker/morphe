# Graded quotients, relations and radical membership

Include `<morphe/algebra/graded.hpp>`. All examples use `morphe::algebra::ideals` and coefficients in ℚ. See [ideal certificates](ideals.md) for the basis contract.

```cpp
Ring r{4};
auto a = Polynomial::variable(r,0), b = Polynomial::variable(r,1);
auto c = Polynomial::variable(r,2), d = Polynomial::variable(r,3);
Polys f{a*c-b*b, a*d-b*c, b*d-c*c};
auto basis = groebner(r,f);
auto series = hilbert_series(basis);
auto relations = syzygies(basis,f);
```

These 2 × 2 minors cut out the affine cone over the twisted cubic. `series.numerator` is (1,2) and `series.dimension` is 2. Thus the series is (1+2t)/(1−t)². The degree-n component has dimension 3n+1. The projective curve has dimension one and degree three. For the zero ring there is no dimension, and every component is zero.

* **Hilbert series.** A Gröbner basis gives the initial monomial ideal. Count standard monomials by subtracting multiples of each generator with inclusion–exclusion. Multiples common to a subset are multiples of its least common multiple. Combining equal terms before expansion saves work. Cancel factors 1−t until the numerator no longer vanishes at one, then evaluate it at one for the multiplicity. With nonhomogeneous inputs use grevlex to get the associated graded dimensions for the total-degree filtration. Inhomogeneous lex bases are rejected. The lattice can be exponential, so term and degree budgets are explicit.
* **First syzygies.** Each row v in `relations` satisfies `combine(v,f,r).is_zero()`. Schreyer’s construction gives a generating family from standard representations of critical pairs of a Gröbner basis G. Given G = B F and F = A G, transfer those rows by B and add the rows of I − A B. Indeed any relation w F = 0 splits into w (I − A B) + (w A) B with (w A) G = 0. This handles zero and redundant inputs. The returned generating set need not be minimal.
* **Radical membership.** `radical_member(f,h)` searches for a unit certificate after adjoining a variable t and the equation 1 − t h. Substitution of 1/h and clearing denominators gives an explicit identity hᴺ = Σ vᵢ fᵢ. The zero polynomial is handled separately. A witness can be verified using ordinary polynomial products. The exponent need not be smallest. This tests the algebraic radical over ℚ, distinct from the real radical.

See Eisenbud, *Commutative Algebra with a View Toward Algebraic Geometry*, chapters 1, 15 and 19, and Greuel and Pfister, *A Singular Introduction to Commutative Algebra*. [The multigraded BGG correspondence](https://arxiv.org/abs/2402.12293) illustrates a different level of computation with graded modules. The [polynomial module and resolution algorithms](resolutions.md) track module orders and higher relations over the same rational polynomial ring.
