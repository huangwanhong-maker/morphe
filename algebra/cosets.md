# Finite-index subgroups and their covering spaces

[`cosets.hpp`](include/morphe/algebra/cosets.hpp) builds the right action on $H\backslash G$ from the generators and relators of $G$ and a list of words generating $H$. The ambient group can be infinite. Letters are signed, one-based generator numbers. Read a word from left to right and start at row zero for the coset $H$.

## A torus covering the Klein bottle

```cpp
#include <morphe/algebra/cosets.hpp>

auto example() {
  using namespace morphe::algebra;
  Presentation klein{2, {{1,2,-1,2}}, {}};
  std::vector<Word> subgroup{{1,1},{2}};
  cosets::Action action(klein, subgroup);
  if (!cosets::verify(klein, subgroup, action.certificate()))
    throw std::logic_error("inconsistent trace");
  auto chains = cosets::cover(action);
  auto smith = homology(chains, false);
  cosets::Schreier basis(action);
  return abelianisation(basis.presentation());
}
```

The orientation-preserving subgroup has index two. The lifted cellular chains give Betti numbers 1, 2, 1. Abelianizing the subgroup presentation separately gives $\mathbb Z^2$. Changing the subgroup generators to `{{1},{2,2}}` gives another index-two cover with first homology $\mathbb Z\oplus\mathbb Z/2$. Index alone cannot distinguish these surfaces.

## How to read the result

* `walk(w,r)` follows the path with label `w` from coset `r`, default zero. `contains(w)` checks membership in the subgroup. `normal()` tests whether its generators fix **every** coset. With an empty list of subgroup generators the action is regular, if enumeration succeeds.
* `certificate().action` lists columns $x_1,x_1^{-1},x_2,x_2^{-1},\ldots$. Breadth-first numbering yields short representatives `t[r]`. A permutation action satisfying the relators and fixing row zero under $H$ can underestimate the index. The one-row action is always such an example.
* `verify` replays the trace from one row without running the search for deductions. Fresh names can be introduced only on an unknown edge. Relators close at every row and subgroup words close at the base. Scanning a required loop from both ends can force one missing edge or identify two names for the same coset. Identifications propagate along edges in both directions. These steps only equate cosets that must agree in the actual action. At the end, the verifier checks reachability, inverse edges, every complete loop and the claimed table. Together these properties give both inequalities for the index. Replay uses the same primitive deductions as the enumerator.
* `Schreier::rewrite(w,r)` returns a subgroup word `u` and endpoint `s` with $t_r w=\operatorname{expand}(u)t_s$ after free reduction. The generator for an edge $r\xrightarrow{x}s$ represents $t_r x t_s^{-1}$. Tree edges cancel. Rewriting all lifted relators gives a presentation in the remaining generators. Pass it to `simplify` separately if the correspondence to these generators can be discarded.
* `cover` lifts the presentation complex with one copy of every cell per coset. A negative letter traverses a positive edge back from its target. The signed edge counts give the second boundary, including zero columns for redundant cells. Higher homology describes this particular two-complex. It need not give group homology.

`Limits` bounds the number of rows ever named and work spent on scans and deductions. Dense tables, transversals, rewriting and cellular lifts also have size limits. Exhaustion raises `std::length_error`. It leaves the index undecided. The deterministic search saturates direct deductions before defining the next unknown edge and can create many more rows than the final index.

## Checks and literature

[The tests](tests/check_cosets.cpp) compare all signed transitions in the order-60 rotation group with permutations of five points, check closed formulas for 275 dihedral subgroups, corrupt enumeration traces and compare subgroup abelianizations with lifted homology. A free group of rank two has a tested index-six subgroup of rank seven.

The GAP manuals describe [Todd–Coxeter enumeration](https://docs.gap-system.org/doc/ref/chap47_mj.html) and [Reidemeister–Schreier subgroup presentations](https://docs.gap-system.org/doc/ref/chap48.html). [Coleman et al. (2024)](https://link.springer.com/article/10.1007/s00233-024-10431-z) extend the presentation and congruence viewpoint to semigroups and monoids. That setting loses the inverse edges used here for backward scans. Searching for all low-index subgroups also requires branching over possible identifications beyond the forced ones in a fixed-subgroup enumeration.
