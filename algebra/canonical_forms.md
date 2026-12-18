# Polynomial matrices and rational canonical forms

[`polynomial_matrix.hpp`](include/morphe/algebra/polynomial_matrix.hpp) supplies Euclidean operations and Smith reduction over $\mathbb Q[x]$. [`canonical_forms.hpp`](include/morphe/algebra/canonical_forms.hpp) uses this reduction to construct exact rational changes of basis, primary projectors and the commuting semisimple and nilpotent parts of a matrix. All functions below are in `morphe::algebra::polynomial_matrix`. Link `morphe::algebra` and compile as C++20.

## Which information distinguishes two operators?

```cpp
#include <morphe/algebra/canonical_forms.hpp>

bool different() {
  using namespace morphe::algebra::polynomial_matrix;
  auto x = Poly::x();
  auto a = companions({x, x, x*x, x*x});
  auto b = companions({x*x, x*x, x*x});
  auto left = frobenius(a), right = frobenius(b);
  return verify(a,left) && verify(b,right) &&
         left.characteristic() == right.characteristic() &&
         left.minimal() == right.minimal() &&
         !similarity(a,b);
}
```

Both operators have characteristic polynomial $x^6$ and minimal polynomial $x^2$. The first has four cyclic summands, the second three. In fact their kernels have dimensions four and three. When similarity holds, `similarity(a,b)` returns an invertible $S$ with $AS=SB$.

## Univariate operations

Construct `Poly` from a constant or a `std::vector<Q>` of coefficients in increasing powers. Trailing zeroes are removed. The zero polynomial has degree −1. `divide` returns quotient and remainder, `exact_quotient` rejects an inexact step, and `extended_gcd(a,b)` returns a monic gcd with Bézout coefficients, with a zero convention for two zero inputs. `square_free` strips the leading scalar and separates factors by multiplicity. A returned factor may be reducible.

`resultant(f,g)` uses the Sylvester determinant with the shifted rows of $f$ first. The zero-polynomial convention is zero, and two nonzero constants give the empty determinant one. For positive degree $n$, `discriminant(f)` computes

$$
(-1)^{n(n-1)/2}\operatorname{Res}(f,f')/\operatorname{lc}(f).
$$

The [tests](tests/check_polynomial_matrix.cpp) include nonmonic and singular examples. For an independent calculation with SymPy run

```python
from sympy import Matrix, QQ, Symbol, discriminant, resultant
from sympy.matrices.normalforms import smith_normal_form
x = Symbol("x")
f, g = 3*x**5 + 2*x**2 - 7*x + 5, x**3 + 2*x + 11
print(discriminant(f, x), resultant(f, g, x))  # 147649149 2815492
M = Matrix([[x*x+x, x+1, x*x-1, x+1],
            [-x*x-1, x-1, x-1, x*x+3],
            [x, x*x, 2*x, x**3]])
print(smith_normal_form(M, domain=QQ[x]))    # diagonal 1, 1, x²+x
```

## Two ways to check a change of basis

* `smith(M)` produces $U M V=D$ and both inverse transformations. After clearing a pivot row and column, test divisibility in the entire remaining rectangle. A failing entry leads to another Euclidean step. `verify(M,result)` checks shapes, monic normalization, the divisibility chain, zero blocks, transformed identity and polynomial inverses. The rectangular case can have a free cokernel even when all nonzero factors are units.
* `frobenius(A)` applies Smith reduction to $xI-A$. If a nonunit diagonal factor $p_j$ has degree $d$, the corresponding column of $U^{-1}$ is a polynomial vector $\sum x^k v_k$. Evaluate it to $v=\sum A^k v_k$. Its cyclic columns $v,Av,\ldots,A^{d-1}v$ form one block of the returned basis $S$. The verifier works entirely over the rationals. It checks the factor chain, invertibility and $AS=SC$ for the block companion matrix $C$. The characteristic polynomial is the product of all factors, the minimal polynomial the last one. On a zero-dimensional space both polynomials are one.

## Working without eigenvalues

`jordan_chevalley(A)` computes $A=S+N$. Let $m$ be the minimal polynomial and $g=m/\gcd(m,m')$. Starting with $u=x$ modulo $m$, repeat $u\leftarrow u-g(u)/g'(u)$ in the quotient. In characteristic zero the derivative is a unit at the roots, and the multiplicity of vanishing doubles. Evaluate $S=u(A)$ and set $N=A-S$. The [verification](tests/check_canonical_forms.cpp) checks a square-free annihilator for $S$, nilpotence of $N$, commutation and the sum. This decomposition remains rational even when no rational eigenbasis exists.

`projector(A,f,g)` requires coprime nonzero factors with $f(A)g(A)=0$. If $u f+v g=1$ then $v(A)g(A)$ is the identity on $\ker f(A)$ and vanishes on $\ker g(A)$. Keeping multiplicities matters on a generalized eigenspace.

The algorithms use dense exact arithmetic. Intermediate polynomial degrees are bounded by 4096, Sylvester order by 512 and Smith dimensions and operator order by 128. Coefficient growth can dominate long before these limits. Integer-ring presentations have their own [Hermite and Smith machinery](integer_modules.md).

## Methods and open problems

The [classical normal-form correspondence](https://encyclopediaofmath.org/wiki/Normal_form_%28for_matrices%29) relates similarity to polynomial invariants. [An effective Jordan–Chevalley construction](https://arxiv.org/abs/1103.5020) explains the Newton method. Two current directions change the coefficient domain. [Generalized Jordan forms over finite fields](https://arxiv.org/abs/2605.04122) study a different splitting problem. [Smith equivalence for bivariate polynomial matrices](https://arxiv.org/abs/2612.07391) requires additional conditions. Euclidean univariate division cannot establish the corresponding general claim in two variables.
