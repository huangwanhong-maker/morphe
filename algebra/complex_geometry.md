# Complex analysis over Gaussian rationals

Include `<morphe/algebra/complex_geometry.hpp>` and use `morphe::algebra::complex_geometry`. Coefficients are given constant first.

```cpp
auto n = rectangle_roots({1,0,0,0,1}, {-2,0}, {2,2}); // two roots of z^4 + 1
Mobius invert(0,1,1,0);
auto infinity = invert(Projective(0));
```

For an oriented polygon, `winding` returns the winding number of the polynomial image about zero, one signed Cauchy index per edge and the shear used to avoid poles at vertices. A shear of the form (x, y + sx) preserves orientation and only finitely many integer s can fail at a nonzero vertex. On each edge, Horner substitution gives real polynomials X and Y for the two image coordinates. Variations of the signed remainder sequence for Y and X give the index of X/Y. Its final member is a greatest common divisor up to scale. A separate Sturm count checks it for common real zeros on the edge. A boundary root triggers an exception, including at a corner, at tangency, or at a nonrational parameter. The algorithm counts repeated roots **with** multiplicity inside a positive rectangle. `distinct_roots` counts real roots **without** multiplicity on an interval with nonzero endpoints.

The total index equals twice the winding number. For a simple counterclockwise polygon the argument principle turns this into a root count. Reverse the contour to reverse its sign. See [Eisermann on Cauchy indices and winding](https://arxiv.org/abs/0808.0097) and [Perrucci and Roy on boundary conventions](https://arxiv.org/abs/2305.08638). Exact Euclidean remainders can grow rapidly with degree and coefficient height.

A projective point [z:w] includes infinity [1:0]. `bracket` is the determinant of two representative columns. Cross ratios are projective, so a pole does not cause division by zero. A degenerate 0/0 cross ratio is rejected. For a representative v and nonsingular matrix M, the Fubini–Study metric multiplier is |det M|² ‖v‖⁴/‖Mv‖⁴. It is independent of the scales of v and M. `chordal_squared` gives squared chordal distance normalized to one for antipodes. The checks verify the metric cocycle through infinity and exact isometries for projectively unitary maps.
