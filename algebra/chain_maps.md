# Integral homology with maps and witnesses

The [chain maps header](include/morphe/algebra/chain_maps.hpp) connects `ChainComplex` to [integer modules](integer_modules.md). Each chain is a column in the original cellular basis. Use one matrix per degree through the larger of the two complexes, padding absent chain groups with dimension zero. `validate(a,b,f)` checks the complexes and all squares $d_B f_k=f_{k-1}d_A$.

## What a class means

`presented(c,k)` computes an integral basis $Z$ of cycles in degree $k$ and factors the next boundary as $Z R$. Its `group` is the presentation with generators given by the columns of `cycles` and relations given by the columns of $R$. Pass a matrix of chains to these operations.

* `coordinates(x)` solves $Z u=x$ over the integers. A noncycle is an input error.
* `representative(x)` returns a canonical homologous cycle for this basis and reduction order.
* `filling(x)` solves $R v=u$. A successful answer is a chain in degree $k+1$. Multiplying by the original boundary must give $x$. A missing answer means that at least one of the supplied cycles has nonzero class.

`induced(a,b,f,k)` acts between the presentations by expressing $f_k Z_A$ in the target cycle basis. Its kernel, image, cokernel and preimage operations retain torsion. For example, attaching a disk by a degree $-3$ map on the circle gives a class of order three.

```cpp
#include <morphe/algebra/chain_maps.hpp>

auto degree_example() {
  using namespace morphe::algebra;
  namespace cm = morphe::algebra::chain_maps;
  ChainComplex circle{{1, 1}, {SparseMatrix(), SparseMatrix(1, 1)}};
  cm::Maps f{Matrix::identity(1), Matrix(1, 1)};
  f[1](0, 0) = -3;
  auto attached = cm::cone(circle, circle, f);
  auto h = cm::presented(attached, 1);
  Matrix triple(1, 1);
  triple(0, 0) = 3;
  return h.filling(h.cycles * triple);
}
```

## Distinguishing maps

The mapping cone has $C_k=B_k\oplus A_{k-1}$ and differential $(b,a)\mapsto(d_B b+f a,-d_A a)$. The negative sign cancels the two terms in the chain square. `homotopy(a,b,f,g)` solves **one integral system** for every component of a degree-one map $H$ with $f-g=d_B H+H d_A$. `verify_homotopy` replays the identity using just the original matrices. A missing solution certifies failure of this integral equation.

Consider $A_1\to A_0$ and $B_2\to B_1$, each multiplication by $n>1$ between copies of $\mathbb Z$, zero elsewhere. Set $f_1=1$. Every homology map vanishes since the nonzero groups occur in different degrees. Yet a null homotopy in degree one would require $1=n(H_0+H_1)$. The cone has $H_1=\mathbb Z/n^2$ while the zero map gives $(\mathbb Z/n)^2$. The [checks](tests/check_chain_maps.cpp) compare the presentations, replay fillings and homotopies, and include malformed maps.

The routines use dense elimination on finite free complexes with canonical sparse input. They cap chain groups at 1024 generators and the homotopy system at 512 equations and 512 unknowns by default. Resource limits throw, so they remain distinguishable from a failed divisibility test.

[Hatcher, chapter 2](https://pi.math.cornell.edu/~hatcher/AT/AT.pdf) gives the classical chain homotopy argument. [Image persistence](https://arxiv.org/abs/2201.04170) follows morphisms through a filtration. A [2026 preprint on persistence matrix algebra](https://arxiv.org/abs/2608.18517) studies isometry via interval decompositions. Computing a single integral image provides a way to check small examples degree by degree. A filtered image algorithm would also have to carry transition maps and enforce compatible choices across levels.
