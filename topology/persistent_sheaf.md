# Persistent sheaf Laplacians over the rationals

A pair of sensors may agree on a common reading while the unobserved channels still admit many completions. A new measurement can resolve one of those channels without changing the best achievable agreement. A different measurement can make the old reading impossible to realize consistently. This guide shows how to separate those effects, certify the disagreement and follow the compatible classes through a sequence of observations.

The C++20 target is `morphe::topology`. The namespace `morphe::topology::sheaf_persistence` uses `Matrix` (`RatMatrix`) and `Q` (`arithmetic::Rational`) throughout. The kernels are dense and intended for small exact problems and reference calculations.

## A path with an unobserved midpoint

Two sites appear at stage 0. At stage 1 add a third site and a unit link to each of the original sites. The first two coordinates always refer to the observed ends of the path. Restrict from stage 1 to stage 0.

```cpp
#include <morphe/topology/sheaf_intervals.hpp>
#include <morphe/topology/sheaf_updates.hpp>
#include <iostream>

namespace s = morphe::topology::sheaf_persistence;

int main() {
  auto one = s::Matrix::identity(1);
  morphe::topology::CellularSheaf path{
      {1, 1, 1}, {{0, 2, 1, one, one}, {2, 1, 1, one, one}}, {}};
  auto t = s::filtration(path, {{0, 0, 1}, {1, 1}, {}}, 2);
  auto f = s::restrict_to(t, 0, 1);
  auto l = s::laplacian(t, 0, 1, 0);
  auto b = s::barcode(t, 0);
  if (!s::verify(t, b) || !s::verify(t.stages[1], t.stages[0], f, 0, l))
    return 1;
  s::Matrix y(2, 1);
  y(0, 0) = 1;
  auto x = s::extend(t.stages[1], t.stages[0], f, 0, y);
  if (!x.lift || !x.energy || x.closed()) return 2;
  std::cout << l.betti() << ' ' << (*x.lift)(2, 0).str()
            << ' ' << x.energy->str() << '\n';

  auto d = t.stages[1].outgoing(0);
  s::Measurements m(d.transpose() * d, s::Matrix::identity(3), f[0]);
  s::Matrix link(1, 3);
  link(0, 0) = 1;
  link(0, 1) = -1;
  m.add(link, 2);
  std::cout << m.reduction().form(0, 0).str() << '\n';
  return m.verify() ? 0 : 3;
}
```

The first line is `1 1/2 1/2`. Only the constant section persists. The best midpoint for endpoints 1 and 0 is $1/2$ and the minimum of $(x-1)^2+x^2$ is $1/2$. The second line is `5/2`. Adding a direct comparison with weight 2 increases that minimum by 2. The update acts on the energy with a fixed set of unknowns. Rebuild the tower when the cochain groups or restriction maps change.

## Representations and maps

| Header in [the topology include directory](include/morphe/topology) | Public entry points |
|---|---|
| [sheaf_complex.hpp](include/morphe/topology/sheaf_complex.hpp) | `complex`, `validate`, `cohomology`, `induced`, `lift_class` |
| [sheaf_energy.hpp](include/morphe/topology/sheaf_energy.hpp) | `shorten`, `verify`, `Spectrum` |
| [persistent_sheaf.hpp](include/morphe/topology/persistent_sheaf.hpp) | `laplacian`, `extend`, `verify` |
| [sheaf_intervals.hpp](include/morphe/topology/sheaf_intervals.hpp) | `filtration`, `restrict_to`, `barcode`, `verify` and tower overload of `laplacian` |
| [sheaf_updates.hpp](include/morphe/topology/sheaf_updates.hpp) | `Measurements`, `Increment` |

A `Complex` stores a positive definite symmetric Gram matrix per degree and the differentials $d^q$ as matrices acting on columns, starting at degree zero. Include a $0\times0$ metric for an empty degree. The first incoming and final outgoing maps are zero. A `Map` contains one matrix per degree. Validation checks dimensions, storage, definiteness, $d^2=0$ and $f^{q+1}d_A^q=d_B^q f^q$. Two complexes in a map must list the same degrees. Pad with explicit zero groups as needed.

`complex` accepts the existing [CellularSheaf](include/morphe/topology/sheaf.hpp). The edge differential is head restriction minus tail restriction. A face lists signed edge maps. The adapter checks the cochain identities. The caller supplies the intended incidences and their geometric meaning. It does not infer missing faces or check every axiom of a cellular realization.

`filtration(f, births, count, metrics)` takes one zero-based birth index per vertex, edge and face. An edge needs both endpoints and a face needs every listed edge, including zero incidences. Equal births and empty stages are allowed. Each stage retains the original coordinate order within each degree. Optional metrics are given on the full cochains and restricted by principal submatrices. They default to identity. Cross terms between stages can make a coordinate restriction fail to be a partial isometry.

A `Tower` lists stages in input order and a map from stage $i+1$ **to** stage $i$ for each adjacent pair. `restrict_to(t,i,j)` composes these maps from $j$ back to $i$ for $i\le j$. `laplacian(t,i,j,q)` therefore uses **source** $A=t_j$ and **target** $B=t_i$. General towers may also contain maps with a kernel and a proper image.

### Literal readings and cohomology classes

`cohomology` returns harmonic columns $H$ spanning $\ker d^q\cap(\operatorname{im}d^{q-1})^\perp$ and their metric dual. `induced(A,B,f,q)` returns $T$ and a primitive $P$ satisfying

$$f^q H_A=H_B T+d_B^{q-1}P.$$

For a target column $y$, two distinct questions are useful.

* `extend(A,B,f,q,y)` requires $f^q x=y$ literally and minimizes $\|d_A^q x\|^2$. Among ties it chooses the smallest source norm. Outside the image, `lift` and `energy` are absent. Failure of a closed lift yields a separator $w$ and flux $v$ with $(d_A^q)^T v=(f^q)^T w$ and $w^T y>0$. This excludes every closed solution. On a feasible fibre the pairing is the minimum energy.
* `lift_class(A,B,f,q,y)` requires $d_B^q y=0$ and allows $y=f^q x+d_B^{q-1}p$ with $d_A^q x=0$. On failure the returned $w$ annihilates both mapped cocycles and target coboundaries, and $w^Ty>0$. The returned primal columns then solve for the orthogonal projection onto the attainable space.

In [the compression example](examples/sheaf_models.hpp), $f^1=\operatorname{diag}(1,1,1,0)$, mapped cocycles span $e_1,e_2$ and target coboundaries span $e_1,e_3$. For $y=(3,2,-1,0)^T$ the class lifts but a literal lift has minimum energy 5. The persistent class has harmonic direction $(-1,3,0)^T$ in image coordinates. `mixed()` changes both degree-one bases nonorthogonally, transports the metrics and keeps this example's spectrum unchanged.

## Energy, images and harmonic classes

Write $M,N$ for source and target degree-$q$ metrics, $F=f^q$ and $J,Z$ for matrices with independent columns spanning $\operatorname{im}F$ and $F\ker d_A^q$, respectively. For a target basis $V$, put $V^+=(V^TNV)^{-1}V^TN$. When the image is the entire target the basis used by `laplacian` is identity. In other cases, multiply image coordinates by `image` ($J$) to recover actual target cochains.

For symmetric positive semidefinite $K$, positive definite $G$ and full-row-rank $R$, `shorten(K,G,R)` solves all boundary problems at once. It returns a matrix $E$ of minimum-energy lifts, a form $S$ and a basis $L$ for the remaining free directions. In particular,

$$y^TSy=\min_{Rx=y}x^TKx,\qquad RE=I,\qquad KE=R^TS,\qquad L^TGE=0.$$

Start with $R^T(RR^T)^{-1}$, then solve on a basis of $\ker R$ using independent pivots of the interior Gram matrix. Remove the $G$-projection onto $L=\ker R\cap\ker K$. The verifier checks the displayed equations and the whole ambiguity space via $\ker(K+R^TR)$. Feasibility and stationarity suffice since every other lift differs by an interior vector with nonnegative energy.

Let $\mathcal S(K,G,R)$ denote the minimized form. Use the following two energies and mass on the image.

$$
\begin{aligned}
K_u&=(d_A^q)^TM_{q+1}d_A^q,&
U&=\mathcal S(K_u,M,J^+F),\\
K_d&=N d_B^{q-1} N_{q-1}^{-1}(d_B^{q-1})^T N,&
D&=(Z^+J)^T\mathcal S(K_d,N,Z^+)(Z^+J),\\
G&=J^TNJ,&
\Delta&=G^{-1}(U+D).
\end{aligned}
$$

The result exposes `up()`, `down`, `metric`, both reduction witnesses and `split` with three $G$-orthogonal projectors and a harmonic basis. `form()` is $U+D$. `spectrum().action()` is $\Delta$.

The choice of $Z$ in the lower energy matters. The kernel of $U$ is precisely the image coordinates of mapped cocycles. The target lower energy vanishes on the $N$-orthogonal complement of target coboundaries. Minimizing this energy subject to the projection onto mapped cocycles gives zero on the projection of that complement. Within mapped cocycles its orthogonal complement is exactly their intersection with target coboundaries. Consequently the range of $G^{-1}D$ represents that intersection and is orthogonal to the range of $G^{-1}U$. Thus

$$\dim\ker\Delta=\dim(F\ker d_A^q+\operatorname{im}d_B^{q-1})-\operatorname{rank}d_B^{q-1}=\operatorname{rank}T.$$

`verify(A,B,f,q,l)` checks both shortings, image spans, projectors and the quotient dimension independently of the interval reduction. In the compression example only $e_1$ belongs to the intersection. Projecting onto the entire image would spuriously charge the $e_3$ direction in both energies.

For `partial_isometry` the test is $FM^{-1}F^TN=JJ^+$. In this case the source metric on the orthogonal complement of the kernel transfers isometrically to the image. This is the cochain version of the Schur restrictions in [Gülen, Mémoli, Wan and Wang, Theorem 11](https://arxiv.org/pdf/2302.03771#page=9), with up and down exchanged by degree reversal. For arbitrary maps this toolkit makes a specific choice of the target metric on the image and a constrained source energy. The nullity argument still applies. Positive eigenvalues can depend on the metric and scaling of a map.

### Intervals and representative certificates

`barcode(t,q)` returns harmonic spaces, induced arrows, primitives, `ranks[i][j]` of all compositions $j\to i$ and an interval basis. Each interval has half-open support $[a,b)$ in **input** order. An end equal to the stage count means the class survives the observed sequence. Below the diagonal the rank table stores zero.

Process arrows from the final stage toward the first. Pass the active vectors through the next arrow in order of decreasing right endpoint. When a surviving older image is subtracted from a younger one, apply the same operation to the younger vector's entire recorded history. The older support contains this history. Zero columns terminate and nonpivot rows supply new generators. This produces a compatible family even when two independent classes have the same image. The interval multiplicities are intrinsic, while the choices of bases and representatives can vary.

`b.representative(id,j)` returns a harmonic cocycle in the original coordinates. For $j>0$ subtract $d_{j-1}^{q-1}$ applied to `b.correction(id,j)` from its restriction. This gives the preceding representative, or zero if the interval begins at $j$. `verify(t,b)` checks all arrow primitives, harmonic bases, full independent interval coordinates on every stage, compatibility at terminations and equality between interval counts and the whole rank table. Use [zigzag](zigzag.md) for a path with changing arrow directions over $\mathbb F_2$.

### Spectral certificates

`Spectrum(K,G)` studies $Kx=\lambda Gx$. It uses [exact inertia by rational congruence](../algebra/include/morphe/algebra/finite_schemes.hpp) of $K-tG$ to count roots below, equal to and above any rational $t$. Congruence by $G^{-1/2}$ proves this count without forming a square root. `bracket(index,bisections)` bisects from zero to $\operatorname{tr}(G^{-1}K)$ in nondecreasing order, with multiplicity and a zero-based index. After $b$ steps the enclosing width is at most that trace divided by $2^b$. `encloses` checks both inclusive endpoints. A bracket may contain multiple roots. `characteristic()` returns the monic polynomial in descending coefficient order by [Faddeev–LeVerrier](https://arxiv.org/abs/2008.04247).

`green()` inverts $G^{-1}K$ on the metric complement of its kernel and vanishes on that kernel. `potential(load)` accepts a single **covector** $b$ and solves $Kx=b$ with zero harmonic component. It returns an empty optional if $b$ fails to annihilate the kernel.

## A sequence of sensor comparisons

[The executable](examples/sheaf.cpp) runs four synthetic towers. In `sensors()` the boundary readings are $a,b$ with metric $\operatorname{diag}(2,1)$. The fifth coordinate $c$ is a deliberately isolated channel.

| Stage | New information | Consequence |
|---|---|---|
| 0 | Independent boundary sites | Two free readings |
| 1 | Add $x,y,c$ and energy $2(x-a)^2+3(b-x)^2$ | The fit is $x=(2a+3b)/5$. Both $y,c$ remain free. |
| 2 | Add $(b-y)^2+4(a-x-y)^2$ | Only $c$ remains free. The constant nonzero reading becomes incompatible. |
| 3 | Duplicate the first edge | The parallel pair creates a degree-one class. |
| 4 | Fill the bigon | The degree-one class disappears. |

The minimized forms on the original two readings are

$$S_1=\frac65\begin{pmatrix}1&-1\\-1&1\end{pmatrix},\qquad
S_2=\frac1{29}\begin{pmatrix}42&-54\\-54&86\end{pmatrix}.$$

The stage-1 resistance between the endpoints is $5/6$. At stage 2 the request $a=b=1$ gives $x=25/29,\ y=9/29$ with energy $20/29$. The characteristic polynomial on the boundary is $\lambda^2-107\lambda/29+12/29$. Twelve bisections enclose the smaller root in $[107/928,13803/118784]$. The degree-zero intervals are $[0,1),[0,2),[1,2),[1,5)$. Only the isolated channel survives to the final stage. Degree one has $[3,4)$.

The `square()` case starts empty, adds the four vertices, then the oriented rim and finally a diagonal and two faces of weights 2 and 3. Between stages 2 and 3 the degree-one upper form is $\frac65\mathbf 1\mathbf 1^T$ after eliminating the new diagonal. The lower form is the four-cycle Laplacian. The eigenvalues are $2,2,4,24/5$ and the rim class occupies $[2,3)$.

### Adding one measurement

`Measurements(K,G,R)` maintains the shorting under `add(row,weight)` with a row $u^T$ and positive $w$. Each call adds $wuu^T$ to $K$. The return value includes the old boundary prediction $a=u^TE$, a coefficient $\alpha$ with $S'=S+\alpha a^T a$, and whether a free direction was removed. The precision is an energy weight. This model makes no distributional assumptions.

For the free basis $L$ above, let $B$ span its $G$-orthogonal complement **inside** $\ker R$. Retain

$$W=L(L^TGL)^{-1}L^T,\quad H=B(B^TKB)^{-1}B^T,\quad
\omega=u^TWu,\quad v=Hu,\quad c=u^Tv.$$

* If $\omega=0$, the new comparison kills no free direction. Sherman–Morrison on the resolved interior gives $\alpha=w/(1+wc)$, $E'=E-\alpha va$ and $H'=H-\alpha vv^T$. The free covariance $W$ stays fixed.
* If $\omega>0$, $z=Wu/\omega$ is free with $u^Tz=1$. Then $E'=E-za$ attains the old minimum with zero new penalty, so $\alpha=0$. Remove that direction from $W$ to obtain $W'=W-\omega zz^T$. A basis of the new resolved interior is $[(I-zu^T)B,z]$. Its new energy Gram matrix has diagonal blocks $B^TKB$ and $w$. Inverting those two blocks gives $H'=H-zv^T-vz^T+(c+1/w)zz^T$.

In the sensor example the first stage-2 comparison resolves $y$ without changing the form. For the second comparison $a$ in the update formula is the row $(3/5,-8/5)$ and $\alpha=20/29$. Only additive zero-target penalties with fixed boundary constraints and fixed metrics are supported. Removing measurements, correlated new errors or altered coordinates requires rebuilding the appropriate problem.

## Reproduction and scale

Run from the Morphe project directory. The example target is opt-in. The independent check uses Python with SymPy (tested on 1.13.3) and is optional for the C++ build.

```sh
cmake -S . -B build/sheaf -DMORPHE_CHECKS=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build/sheaf --target example_morphe_sheaf \
  check_morphe_sheaf_cochains check_morphe_sheaf_laplacian \
  check_morphe_sheaf_intervals check_morphe_sheaf_spectrum check_morphe_sheaf_updates
ctest --test-dir build/sheaf --output-on-failure -R '^check_morphe_sheaf_'
build/sheaf/topology/example_morphe_sheaf
python topology/tests/sheaf_reference.py build/sheaf/topology/example_morphe_sheaf
```

[The independent comparison](tests/sheaf_reference.py) constructs explicit incidence matrices and evaluates 93 stage-pair and degree combinations. It computes the upper energy by projecting onto the orthogonal complement of $d_A^q\ker F$ and the lower energy by restricting the domain of $d_B^{q-1}$ to vectors mapping into the mapped cocycles. Direct quotient ranks and Möbius inversion recover the intervals independently of the C++ basis history. The executable's `--all` output agrees on 3,134 scalar entries and 12 intervals. The five C++ checks also exercise malformed input, deliberately damaged certificates, basis changes, vanishing groups, repeated eigenvalues, 30 random towers and repeated updates in both orders against fresh eliminations.

For a fixed number of degrees and maximum group dimension $n$, a pair of complexes takes $O(n^3)$ rational operations, as does each inertia count. Computing the full characteristic polynomial takes $O(n^4)$. A reading update needs $O(n^2)$ and its optional audit $O(n^3)$. The all-pairs table and interval reduction on $t$ stages take $O(t^2 n^3)$ operations and $O(t n^2+t^2)$ storage. These are field-operation costs. Numerators and denominators can grow rapidly. The examples use exact synthetic input, without estimating measurement uncertainty. Small positive eigenvalues should be interpreted in context of the supplied metrics and model.

## Reading and boundaries

* [Hansen and Ghrist](https://arxiv.org/abs/1808.01513) develop cellular sheaf Hodge theory. [Russold](https://arxiv.org/abs/2204.13446) distinguishes topological and algebraic variation in sheaf cohomology. This implementation takes a finite one-parameter tower, with interval structure as in [Crawley-Boevey](https://arxiv.org/abs/1210.0819).
* [Mémoli, Wan and Wang](https://doi.org/10.1137/21M1435471) connect persistent Laplacians to Schur complements. [Gülen and colleagues](https://doi.org/10.4230/LIPIcs.SoCG.2023.37) treat simplicial maps. [Wei and Wei (2025)](https://doi.org/10.3934/fods.2024033) develop persistent sheaf Laplacians. For network elimination see [Dörfler and Bullo](https://arxiv.org/abs/1102.2950) and for a broader treatment of singular updates see [generalized inverse identities](https://doi.org/10.1137/25M1723724).
* [Wolf, Fan and Monod (2025 preprint)](https://arxiv.org/abs/2509.20220) examine generalized Laplacians and the separate stability properties of the two components. The positive update result here applies to fixed constrained energies. It implies no general monotonicity of full spectra across different spaces or metrics.
* [Liu, Feng and Liu (2026 preprint)](https://arxiv.org/abs/2603.07591) study persistent local spectra through links. [Botnan and Dong (2026 preprint)](https://arxiv.org/abs/2606.02846) study persistent up $p$-Laplacians and Cheeger inequalities for inclusions. Link extraction, nonlinear $p$-energies and cut bounds are outside this quadratic finite-dimensional toolkit.
