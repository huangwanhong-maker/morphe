# Word reduction with confluence certificates

[`rewriting.hpp`](include/morphe/algebra/rewriting.hpp) completes small monoid or group presentations in a specified shortlex order. On success, two words denote the same element exactly when their reduced forms coincide. The resulting automaton counts elements by shortest word length. A finite complete system can represent an infinite group.

## Example

```cpp
#include <morphe/algebra/rewriting.hpp>

auto lattice_spheres() {
  using namespace morphe::algebra;
  auto input = rewriting::group(Presentation{2, {{1,2,-1,-2}}, {}});
  rewriting::System z2(input);
  if (!rewriting::verify(input, z2.certificate()))
    throw std::runtime_error("invalid completion");
  return z2.growth(20);
}
```

The answer begins $1,4,8,12,\ldots$. These are the shells of the Manhattan metric on the integer lattice. `cardinality()` has no value because the normal-form language is infinite.

For a monoid supply `Input` with distinct signed nonzero letters in the desired order and equations between words. A minus sign has no built-in meaning there. For instance, with alphabet `{1,2}` and equation `{{1,2},{}}` the word `{2,1}` remains distinct from the identity. The group adapter adds cancellation equations in both directions for each generator, orders letters $x_1,x_1^{-1},x_2,x_2^{-1},\ldots$, and equates each relator to the empty word.

## Why the checks suffice

* Orient by length, then lexicographically. Every step decreases this order in every context. This proves termination of reduction. A finite completion may still be unavailable.
* Reduce the two sides of each input equation with earlier rules. For each pair of overlapping left sides, reduce the two possible results. Include containment of one left side within the other, both orders, and overlaps of a rule with itself. If the results differ, orient and append the new equality. Already joined pairs remain joinable because the rules used in their proofs stay available.
* Each recorded rule cites an input equation or an overlap of earlier rules. `verify` reconstructs these two sides and checks the orientation. It also reduces the input equations under the final rules and checks all critical pairs for joinability. Disjoint steps commute. Local confluence together with termination gives confluence.
* `reduce_with_trace` records the rule number and position of each step. `replay` checks the matches and verifies irreducibility of the claimed result. The trace proves that a particular word rewrites to that result. The completion certificate explains why the answer is unique.
* The recognizer builds a trie of forbidden left sides with failure links and rejects any transition completing a forbidden factor. In the reachable graph of surviving transitions a cycle gives arbitrarily long normal forms. Otherwise `cardinality` counts paths in topological order. `growth(n)` counts paths by length using exact integers, including the empty word at length zero.

The implementation keeps redundant rules to simplify proof replay. It uses a leftmost scan and explicit pair checks. `Limits` bounds word lengths, work and the number of rules. Exceeding a bound throws `std::length_error` and leaves completion undecided. The automaton has a separate size bound. Growth is limited to 4096 shells and its work budget. Change the alphabet order when comparing results with other implementations.

## Independent checks and research

[The tests](tests/check_rewriting.cpp) compare all generator transitions and shortest representatives with [coset enumeration](cosets.md) on small groups, including the quaternion and tetrahedral groups. Infinite examples include the free group, $\mathbb Z^2$ and the bicyclic monoid. Other cases tamper with origins and steps and require a strict inclusion overlap.

See the [completion and confluence examples in KnuthBendix.jl](https://kalmarek.github.io/KnuthBendix.jl/dev/knuthbendix_completion/) and [KBMAG](https://github.com/gap-packages/kbmag) for larger systems and automatic-group methods. A [2026 preprint on graphs of free groups](https://arxiv.org/abs/2607.07496) studies families admitting finite complete systems. Existence for a family does not guarantee that this search with a given generating set and order finds one. Rule interreduction with a retained derivation graph and automatic structures with multiplier automata are natural extensions.
