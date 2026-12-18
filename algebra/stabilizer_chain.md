# Permutation groups by stabilizer chains

Use `<morphe/algebra/stabilizer_chain.hpp>` with `morphe::algebra`. The degree is the number of points. Images are zero-based and the right permutation acts first, as in `finite_group.hpp`.

```cpp
using namespace morphe::algebra;
StabilizerChain square(4, {{1,2,3,0},{0,3,2,1}});
auto H = square.stabilizer({2});
auto index = square.index_of({3,0,1,2});
auto p = square.element(index.value());
```

This square has eight symmetries and a point stabilizer of order two. Each group element admits a decomposition into one orbit representative at each level. `factors` gives these permutations in product order. `element` and `index_of` use a mixed-radix index with the first orbit varying fastest. The identity has index zero. Enumeration order depends on the base and generators. `point_orbits` includes fixed points and `stabilizer` fixes a list pointwise.

The deterministic Schreier–Sims construction begins with the given generators and a base prefix completed by the remaining points. At each level, breadth-first traversal stores one representative Tₓ taking the base point to x. Each Schreier generator T⁻¹_{g(x)} g Tₓ fixes the current point. Sift it through deeper transversals. A nonidentity remainder enlarges an orbit at its first failed level. Rebuild until every remainder is trivial. Schreier’s lemma then gives a strong generating set, and the product of orbit sizes gives the order by orbit–stabilizer. See Ákos Seress, *Permutation Group Algorithms* (2003), chapters 4–5.

Explicit representatives and their inverses trade space for simple replay. Worst-case storage of the transversals is cubic in degree. Full rebuilding is costly for large bases. The checks compare every permutation against independently closed groups through degree five and work with S₂₅ and A₂₅ without materializing their multiplication tables.
