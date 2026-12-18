# Finite schemes and their real points

Use `<morphe/algebra/finite_schemes.hpp>` with `morphe::algebra`. Start with
a Gröbner basis from [the polynomial system library](ideals.md).

```cpp
using namespace morphe::algebra::ideals;
Ring r{2};
auto x = Polynomial::variable(r, 0), y = Polynomial::variable(r, 1);
Polynomial one(r, 1);
Polys equations{(x-one)*(x-one)*(x+one)*(x*x+one), y-x*x};
auto b = groebner(r, equations);
auto lex = fglm(b, equations, Order::lex);
bool proved = verify(lex, reorder(equations, Order::lex));
FiniteScheme scheme(b);
auto [length, points, real] = scheme.counts(); // 5, 4, 2
auto signs = scheme.signs(x-one);               // 0 positive, 1 negative, 1 zero
auto rep = scheme.parameterize({1,0});
auto intervals = isolate(rep.equation, Q(1,1000));
int left = sign_at(rep, intervals.at(0), x);   // -1
```

The solution with `x = 1` occurs twice. The four distinct complex points
include `x = ±i`. Counting algebraic multiplicity, counting distinct points
and counting distinct *real* points answer three different questions.

## Changing order with witnesses

`fglm` visits border monomials in the target order. Independent residues
supply the standard monomials and their children. Each dependence gives
a monic relation whose tail uses earlier standard monomials. Multiples of
known leading terms are discarded. Reducing each relation in the source
order lifts it back to the original generators. `verify` checks the returned
certificates and the target Gröbner criterion independently. Zero and
duplicate input slots are preserved. The default quotient limit is 128.

## Counting and separating

* In the standard basis $b_i$, `hermite(h)` returns
  $H_{ij}=\mathrm{Tr}(M_h M_{b_i} M_{b_j})$. Congruence elimination in ℚ
  measures positive, negative and null dimensions. For $h=1$, rank counts
  distinct complex points and signature counts distinct real points.
  A conjugate pair contributes a positive and a negative direction.
  The trace radical detects nilpotents. For general real $h$, signature
  sums signs over real points. The signature for $h^2$ counts nonzero values.
* `parameterize(c)` sets $t=\sum c_jx_j$. For $d$ distinct complex points,
  form $G_{ij}=\mathrm{Tr}(M_t^{i+j})$ for $0\le i,j<d$. This is a Vandermonde
  matrix times the diagonal of local multiplicities times its transpose.
  Its inverse recovers the monic relation for $t^d$ and each coordinate
  from their first $d$ trace moments. A singular matrix signals a collision.
  Change the supplied linear form and retry. In the example the radical is
  described by $t^4-1=0$, $x=t$, $y=t^2$.
* `isolate` subdivides a rational Cauchy bound using Sturm counts. Each open
  interval has one distinct root with endpoints off the zero set. Width
  is measured in the parameter. `sign_at` substitutes the coordinate maps,
  reduces modulo the relation, and applies the Sturm–Tarski theorem to
  that interval. This also handles an exactly vanishing query. It expects
  a representation produced by `parameterize`.

This dense implementation stores one square operator per basis monomial,
or $O(n^3)$ rationals for quotient length $n$. `FiniteScheme` defaults to
$n\le64$. Polynomial coefficient sizes can grow substantially. Isolation
defaults to degree at most 4096 and at most 8192 cuts. Positive-dimensional
ideals need different tools. Parameterization discards multiplicities while
`multiplication` retains the full quotient.

## Further reading

[Faugère and Mou](https://arxiv.org/abs/1304.1238) develop sparse FGLM
methods. [Le and Safey El Din](https://perso.lip6.fr/Mohab.Safey/Articles/LeSa22.pdf)
extend Hermite matrices to parametric problems. [Li, Passmore and Paulson](https://arxiv.org/abs/1506.08238)
discuss checking univariate decisions with the Sturm–Tarski theorem.
[Demin, Rouillier and Ruiz](https://arxiv.org/abs/2402.07141) extract
representations from lexicographic bases. A [2026 preprint by Demin and
Rouillier](https://arxiv.org/abs/2607.06397) explores faster elimination
for rational univariate representations. The code here uses explicit trace
moments and exact rational linear algebra.
