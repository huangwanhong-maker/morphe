# Mod-2 cohomology operations across a filtration

[`steenrod.hpp`](include/morphe/topology/steenrod.hpp) implements cup-i products, Steenrod squares and the barcode of the image of an individual square on **absolute cohomology of sublevels**. Link `morphe::topology`. It uses the original ordered simplices for the cup-i calculation and [filtered Morse certificates](filtered_morse.md) for the cohomology bases.

## A distinction that Betti numbers and cup products miss

The suspension of the complex projective plane and the wedge of a 3-sphere with a 5-sphere each have one-dimensional mod-2 cohomology in degrees 0, 3 and 5 and zero otherwise. Two positive-degree classes would multiply into degree at least 6, so all such products vanish. Yet the square Sq² from degree 3 to 5 has rank one on the suspension and zero on the wedge. On the complex projective plane the degree-two generator has nonzero cup square, and Sq² commutes with suspension. On the wedge the degree-three class is pulled back from the 3-sphere where the degree-five target vanishes.

```cpp
#include <morphe/topology/steenrod.hpp>
#include <iostream>

int main() {
  using namespace morphe::topology;
  const auto k = suspension(complex_projective_plane_9());
  const auto f = lower_star_filtration(k, std::vector<std::size_t>(k.vertices,0));
  const auto image = steenrod_persistence(k,f,3,2);
  std::cout << image.rank_at(0,0) << '\n';  // 1
}
```

`complex_projective_plane_9()` generates the 36 facets of Kühnel's triangulation from cyclic orbits, following [Schwartz, section 4](https://arxiv.org/abs/2205.00595). It has face counts (9,36,84,90,36).

## Cochains

Use the existing `Cochain` of integer values in dimension-local simplex order. Inputs are reduced modulo 2. `cup_i_mod2(k,a,x,b,y,i)` takes cochains of degrees a and b and returns degree a+b−i. The result is zero when i exceeds the smaller input degree, provided the output degree is nonnegative. At i = 0 this is the existing Alexander–Whitney product reduced modulo 2.

For i > 0 the implementation uses the complement of the deletion sets in [Medina-Mardones, Definition 7](https://arxiv.org/abs/2105.08025). On an output simplex choose i+1 common vertices. Include each common vertex in both faces. Assign the other vertices alternately to the first and second face, switching at each common vertex. Only face pairs of the required dimensions contribute. Add their evaluations modulo 2. This convention satisfies

```text
δ(x ∪ᵢ y) + (δx) ∪ᵢ y + x ∪ᵢ (δy) = x ∪ᵢ₋₁ y + y ∪ᵢ₋₁ x .
```

`steenrod_square(k,n,x,r)` requires a cocycle x of degree n. It returns x ∪ₙ₋ᵣ x for 0 ≤ r ≤ n and zero above that range. It returns a representative. To test whether its **class** is zero, use `is_coboundary_mod_p(cohomology_mod_p(k,n+r,2),value)`. Different cocycle representatives can give different cochains in the same class.

## Image persistence

`steenrod_persistence(k,f,n,r)` reports where the image of Sqʳ on Hⁿ survives. It takes one finite increasing filtration. Write Kₜ for the subcomplex at stage t. The cohomology map for i ≤ j restricts from Kⱼ to Kᵢ. Naturality of squares takes the image at j into the image at i. The resulting inverse system has intervals with support [birth,death) in the original stage labels. Compare [Lupo, Medina-Mardones and Tauzin](https://doi.org/10.1007/s41468-022-00093-7), who also study relative persistence. Degree shifts of finite relative bars are not used here.

1. Obtain the certified cycle and dual cochain for each ordinary interval. Each dual is closed on every sublevel in its interval. The active cochains and cycles at a given stage are dual bases.
2. Evaluate the square formula on each source cochain on the full simplex table. A finite-interval cochain need not be closed at the last stage. The computation uses only its restriction to sublevels where it is closed.
3. Pair these outputs with all target cycles once. For each i ≤ j take the mod-2 rank of the submatrix using source classes active at j and target classes active at i. This equals the rank of the restriction of the square image from j to i. In particular it detects a disappearing class replaced by another at the same grade.
4. The source and target interval endpoints suffice as `stages`. For stage indices i ≤ j, `ranks[i][j]` stores that restriction rank. Subtract the preceding row and the next column by inclusion–exclusion to count bars born at i that end just after j. `intervals` holds their stage labels and multiplicities, with an absent death for an essential interval. `rank_at(earlier,later)` accepts any two ordered grades, including grades between endpoints.

The explicit cup-i enumeration takes up to binomial(n+1,i+1) splits per output n-simplex. The image calculation stores all source–target pairings and a quadratic rank table in the number of event grades. It performs fresh binary elimination at each stage pair. This suits inspectable finite examples. Large filtrations need more economical updates. Odd-prime reduced powers, full Steenrod-algebra module classification, relative bars and zigzags are outside this API.

## Checks

[check_steenrod.cpp](tests/check_steenrod.cpp) exercises the mixed-degree cochain homotopy identity, representative invariance, instability, subdivision, and Sq¹ as the Bockstein obtained from an integral lift on the real projective plane and two suspensions. It checks the complex projective example, a zero square on the torus, and a filtration where an image appears only once the target class is born.

Three projective planes coned off at different stages give image bars [2,5), [3,7) and [5,8). The image dimension is two just before and just after stage 5, while the rank across the change is one. The checks also reconstruct the identity operation's ranks from the full mod-2 boundary reduction on twelve seeded filtrations.

[steenrod_reference.py](tests/steenrod_reference.py) independently checks the single-stage examples with [steenroder 0.1.0](https://pypi.org/project/steenroder/). It gives one essential Sq¹ image in degree 3 of the suspended real projective plane and one essential Sq² image in degree 5 of the suspended complex projective plane. This comparison covers static operations. The multi-stage checks use independently derived expected restrictions. Python is optional.
