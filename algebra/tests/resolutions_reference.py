"""Independent exact references for resolutions.hpp. Run with SymPy.

Recover graded Betti numbers from the Koszul complex of R/I using residue
classes of standard monomials. This uses neither candidate syzygies nor
the Taylor complex. The degree cutoff bounds the rows being compared.
"""
from itertools import combinations, combinations_with_replacement
from functools import lru_cache

import sympy as sp
from sympy.polys.domains import QQ
from sympy.polys.matrices import DomainMatrix


def koszul_betti(variables, ideal, cutoff):
    n = len(variables)
    gb = sp.groebner(ideal, *variables, order="grevlex", domain=QQ)
    leading = [p.LM(order=gb.order).exponents for p in gb.polys]

    @lru_cache(None)
    def standard(d):
        out = []
        for factors in combinations_with_replacement(range(n), d):
            m = tuple(factors.count(i) for i in range(n))
            if not any(all(a <= b for a, b in zip(term, m)) for term in leading):
                out.append(m)
        return out

    @lru_cache(None)
    def multiply(x, m):
        monomial = sp.prod(v**e for v, e in zip(variables, m))
        _, remainder = gb.reduce(variables[x] * monomial)
        if not remainder:
            return {}
        return sp.Poly(remainder, *variables).as_dict()

    betti = {}
    for j in range(cutoff + 1):
        bases = []
        for i in range(min(n, j) + 1):
            basis = [(blade, m) for blade in combinations(range(n), i)
                     for m in standard(j - i)]
            bases.append(dict(zip(basis, range(len(basis)))))
        ranks = [0] * (len(bases) + 1)
        for i in range(1, len(bases)):
            source, target = bases[i], bases[i-1]
            entries = {}
            for (blade, m), col in source.items():
                for k, x in enumerate(blade):
                    face = blade[:k] + blade[k+1:]
                    for term, coefficient in multiply(x, m).items():
                        row = target[face, term]
                        entries.setdefault(row, {})[col] = (-1)**k * coefficient
            ranks[i] = DomainMatrix.from_dict_sympy(len(target), len(source), entries).to_field().rank()
        for i, basis in enumerate(bases):
            count = len(basis) - ranks[i] - ranks[i+1]
            if count:
                betti[i, j] = count
    return betti


x, y, z = sp.symbols("x y z")
ring = QQ.old_poly_ring(x, y, z)
module = ring.free_module(2).submodule([x, 0], [0, y], [y, x])
print("three columns", module.syzygy_module())
module = ring.free_module(2).submodule([x, 0], [y, x], [z, y], [0, z])
print("four columns", module.syzygy_module())
print("higher relations", module.syzygy_module().syzygy_module())
a, b, c, d = sp.symbols("a b c d")
curve = koszul_betti((a, b, c, d), [a*c-b**2, a*d-b*c, b*d-c**2], 5)
print("twisted cubic", curve)
assert curve == {(0, 0): 1, (1, 2): 3, (2, 3): 2}
v = sp.symbols("x0:5")
circle = koszul_betti(v, [v[i] * v[(i + 1) % 5] for i in range(5)], 6)
print("five-cycle", circle)
assert circle == {(0, 0): 1, (1, 2): 5, (2, 3): 5, (3, 5): 1}
complete = koszul_betti((x, y, z), [x**2, y**3, z**4], 9)
print("complete intersection", complete)
assert complete == {(0, 0): 1, (1, 2): 1, (1, 3): 1, (1, 4): 1,
                    (2, 5): 1, (2, 6): 1, (2, 7): 1, (3, 9): 1}
