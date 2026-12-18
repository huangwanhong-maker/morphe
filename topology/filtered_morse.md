# Filtered discrete Morse contractions and persistence

These C++20 headers extend the simplicial Morse and cellular persistence code. Use `morphe::topology` alone. [The survey](methods-survey.md) compares the representations and methods. [Steenrod images](steenrod.md) use the dual certificates returned here.

## From a weighted graph to a cycle

```cpp
#include <morphe/topology/flag_filtration.hpp>
#include <morphe/topology/filtered_morse.hpp>
#include <iostream>

int main() {
  using namespace morphe::topology;
  const FlagEdge edges[] = {{0,1,1}, {1,2,1}, {2,3,1}, {3,0,1}, {0,2,3}};
  const auto [k,f] = flag_filtration(4, edges, 2);
  const auto m = filtered_morse(k,f);
  const auto persistence = morse_persistence(m,5);
  for (const auto& bar : persistence.classes) {
    if (bar.interval.dimension == 1)
      std::cout << bar.interval.birth << ' ' << bar.interval.death.value() << '\n';
  }
}
```

The square creates a one-dimensional class at stage 1. Its diagonal and both filling triangles appear together at 3. The bar is [1,3). `flag_filtration(vertices,edges,max_dimension)` gives each clique the maximum of its edge grades, puts vertices at zero and treats absent edges as absent forever. It enumerates sorted cliques by intersecting forward neighbours. Distances can be replaced by exact ranks of the distinct observed values, keeping equal distances tied. Include simplices through dimension d+1 to capture deaths in dimension d. Truncating at d can manufacture essential top-dimensional classes.

For a scalar on vertices use `lower_star_filtration(k,values)`, with one nonnegative integer per vertex. A general `Filtration` in the existing simplex bases also works. Every face must enter no later than its cofaces. Missing faces, malformed tables and mismatched stage counts are rejected.

## What gets removed

[Forman's discrete gradient](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/forman5.pdf) pairs a facet a with a coface b. Reversing the matched incidence in the downward Hasse diagram must create no directed cycle. For persistence the two cells must also have **equal grades**, as in [Mischaikow and Nanda](https://doi.org/10.1007/s00454-013-9529-6). Otherwise contraction can remove a finite interval.

`filtered_matching(k,f)` works in ascending dimension. A coface with just one available facet of its own grade takes that facet. When no such coface exists, freeze an available facet as critical. Each alternating step to another matched facet drops the grade or goes to a facet processed earlier in the same grade. This gives acyclicity. The matching is deterministic and need not minimize critical counts. `filtered_morse(k,f)` uses that matching. Its three-argument overload accepts an existing `DiscreteMorseField` and independently checks reciprocity, incidence, equal grades and acyclicity.

## The actual contraction

For original chains C and the free module M on critical cells, [filtered_morse.hpp](include/morphe/topology/filtered_morse.hpp) computes sparse integer matrices. The reduced chain complex is `m.reduced`. `m.critical[d][j]` and `m.stages[d][j]` give the original simplex index and grade of reduced basis element j. Columns index inputs. The degree-d homotopy maps to degree d+1.

Let D be the original boundary. The homotopy H vanishes except on matched lower cells. For a matched pair with Db = s a + u and s = ±1, require H(Db) = b, so H(a) = s(b − H(u)). A topological traversal solves these dependencies once using arbitrary-precision integers. This sums shared path contributions without listing every path. It also refuses a cycle if the dependency queue empties early.

Writing ι and π for the coordinate inclusion and projection of critical cells, the returned matrices obey

```text
I = (1 − HD)ι             P = π(1 − DH)             D_M = PDI
PI = 1                   IP = 1 − DH − HD
DI = I D_M               PD = D_M P
HI = PH = H² = 0
```

Indeed H vanishes on matched upper cells and HD fixes them, so HDH = H. The complementary projection 1 − DH − HD kills the upper cells and the boundaries of upper cells. Its image is identified with M by the critical coordinates. Equal-grade pairings make all maps preserve every sublevel. Thus the same contraction works throughout the filtration. See [Sköldberg](https://arxiv.org/abs/1311.5803) for the connection to algebraic Morse theory. Integral torsion is available through `morphe::algebra::homology(m.reduced)`.

## Primal and dual certificates

`morse_persistence(m,p)` accepts a prime below 2⁶³, default 2. `result.diagram()` returns the existing `PersistenceDiagram` type. In `result.classes`, each positive-length or essential interval has three sparse vectors in the **original simplex bases**. Their integers are least nonnegative residues.

| Field | Meaning |
|---|---|
| `cycle` | A closed chain supported by birth |
| `cocycle` | A cochain whose restriction is closed before death and evaluates to one on this cycle and zero on other cycle certificates of that degree |
| `filling` | For a finite interval, a chain supported by death whose boundary is the cycle modulo p. Empty on essential bars |

Birth and death simplex IDs refer to surviving critical pivots. Ties and reductions can change individual IDs or representatives while preserving the interval multiset. A finite bar's cochain need not be closed on the final complex.

The reduction follows [Zomorodian and Carlsson](https://doi.org/10.1007/s00454-004-1146-y). In filtration order, reduce D_M V = R to distinct normalized last pivots. For a pair (i,j), use Rⱼ as the cycle and Vⱼ as the filling. An unpaired creator i uses Vᵢ. Replacing Vᵢ by Rⱼ at every paired creator leaves a filtration-triangular invertible basis U. Row i of U⁻¹ annihilates earlier boundaries. I lifts chains and the transpose of P lifts cochains. Zero-length pairs participate in this basis even though no reported intervals are born and killed at the same stage.

## Validation and scale

[check_filtered_morse.cpp](tests/check_filtered_morse.cpp) checks the contraction equations on every generator, including side conditions and grades. It compares reduced boundaries with signed path enumeration and retains the order-two torsion of the projective plane. Thirty seeded flag and lower-star filtrations compare against full mod-2 cellular persistence. The checks also verify cycle closure, all cross-pairings, closure of the restricted duals, and killing chains modulo 2 and 7.

An independent [GUDHI](https://gudhi.inria.fr/python/latest/simplex_tree_ref.html) calculation checks an explicitly staged projective plane and a 17-point flag complex through tetrahedra at primes 2, 3 and 101. [morse_reference.py](tests/morse_reference.py) reproduces the sorted expectations with GUDHI 3.13.0. A separate large-prime check uses 2⁶¹−1. C++ checks require no Python.

This is a certificate-producing method for explicitly represented finite complexes. Large cliques cost exponentially many simplices. Incidence counts can grow, the contraction and change of basis can fill in, and barcode reduction can require cubic arithmetic. Keeping representatives, homotopies and duals adds substantial cost. For large point clouds where only intervals are needed, implicit geometric reductions such as [Ripser](https://arxiv.org/abs/1908.02518) are often a better fit.
