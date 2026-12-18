"""Independent exact checks for central arrangements.

Usage: python3 arrangement_reference.py PATH_TO_reference_morphe_arrangement
Requires Python >= 3.10 and SymPy. No C++ headers or implementation tables
are parsed. All comparisons below are exact.
"""

from itertools import product
from math import gcd
from random import Random
from subprocess import run
from sys import argv

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

T = sp.symbols("T")
SEED = 70531


def cases():
    # Two nonzero resonance points and a line wholly contained in resonance.
    braid = [[(i == k) - (j == k) for k in range(4)]
             for i in range(4) for j in range(i + 1, 4)]
    net = [1, 2, -3, -3, 2, 1]
    local = [1, 2, 0, -3, 0, 0]
    yield 4, braid, net, [v - u for u, v in zip(net, local)]
    yield 4, braid, [0] * 6, net
    yield 2, [[1, 0], [0, 1], [1, 1]], [1, 1, -2], [1, 1, 1]
    yield 2, [[1, 0], [-2, 0], [0, 1]], [3, -3, 0], [0, 0, 0]
    yield 0, [], [], []
    rng = Random(SEED)
    for row in range(60):
        d = rng.randrange(1, 5)
        m = 1 + row % 6
        a = []
        for _ in range(m):
            normal = [0] * d
            while not any(normal):
                normal = [rng.randrange(-2, 3) for _ in range(d)]
            if a and rng.randrange(6) == 0:
                normal = [-2 * c for c in rng.choice(a)]
            a.append(normal)
        weights = []
        for _ in range(2):
            w = [sp.Rational(rng.randrange(-3, 4), rng.randrange(1, 5)) for _ in a]
            if row % 4 in (0, 1):
                w[-1] = -sum(w[:-1])
            weights.append(w)
        if row % 4 == 2:
            weights[1] = [-3 * x for x in weights[0]]
        yield d, a, *weights


def feasible(a, signs, d):
    """Integer Fourier-Motzkin on b.x >= c, with strict signs scaled to >= 1."""
    rows = set()
    for v, s in zip(a, signs):
        for sign in ([s] if s else [-1, 1]):
            rows.add(tuple(sign * x for x in v) + (abs(s),))
    for i in reversed(range(d)):
        pos = [v for v in rows if v[i] > 0]
        neg = [v for v in rows if v[i] < 0]
        rows = {v for v in rows if not v[i]}
        for p in pos:
            for q in neg:
                t = tuple(p[i] * y - q[i] * x for x, y in zip(p, q))
                if not any(t[:i]):
                    if t[-1] > 0:
                        return False
                    continue
                g = gcd(*t)
                rows.add(tuple(x // g for x in t))
    return True


def flats(rank, m, d):
    """Möbius recursion by strict containment of row-span flats."""
    mu = {}
    chi = [0] * (d + 1)
    for x, r in enumerate(rank):
        if all((x & (1 << j)) or rank[x | (1 << j)] > r for j in range(m)):
            mu[x] = -sum(v for y, v in mu.items() if (y & x) == y) if x else 1
            chi[d - r] += mu[x]
    return chi


def quotient(blades, k, rank):
    """Build a projection and section of the *full* exterior quotient.

    In degree k the ideal is spanned by dependent monomials and boundaries
    of dependent (k+1)-monomials (expand the Leibniz identity). Use a left
    nullspace as quotient coordinates. No circuit list or NBC algorithm.
    """
    raw = blades[k]
    n = len(raw)
    positions = {mask: i for i, mask in enumerate(raw)}
    dep = [x for x in raw if rank[x] < k]
    higher = [x for x in blades[k + 1] if rank[x] < k + 1]
    relations = sp.zeros(n, len(dep) + len(higher))
    for j, x in enumerate(dep):
        relations[positions[x], j] = 1
    for j, x in enumerate(higher, len(dep)):
        for i, bit in enumerate(1 << i for i in range(x.bit_length()) if x & (1 << i)):
            relations[positions[x ^ bit], j] = (-1) ** i
    dual = relations.T.nullspace()
    if not dual:
        return sp.zeros(0, n), sp.zeros(n, 0)
    p = sp.Matrix.hstack(*dual).T
    pivots = list(p.rref()[1])
    section = sp.eye(n)[:, pivots] * p[:, pivots].inv()
    return p, section


def pencil(blades, k, u, v):
    """Left wedge multiplication in the unreduced exterior space."""
    target = {x: i for i, x in enumerate(blades[k + 1])}
    a = sp.zeros(len(target), len(blades[k]))
    for j, x in enumerate(blades[k]):
        for label, (w, step) in enumerate(zip(u, v)):
            bit = 1 << label
            if not (bit & x):
                sign = (-1) ** ((bit - 1) & x).bit_count()
                a[target[x | bit], j] = sign * (w + T * step)
    return a


def divisors(left, right):
    # Single block sum over an independently chosen quotient basis.
    diag = smith_normal_form(sp.diag(left, right), domain=sp.QQ.poly_ring(T))
    g = [sp.Poly(1, T, domain=sp.QQ)]
    for z in diag.diagonal():
        if z != 0:
            g.append(g[-1] * sp.Poly(z, T, domain=sp.QQ).monic())
    return g


def check(case, result):
    d, a, u, v = case
    m = len(a)
    lines = iter(result.splitlines())

    def field(name):
        key, *values = next(lines).split()
        assert key == name
        return values

    def numbers(name):
        return list(map(int, field(name)))

    masks = range(1 << m)
    rank = [sp.Matrix([row for i, row in enumerate(a) if x & (1 << i)]).rank() for x in masks]
    top = rank[-1]
    faces = set()
    for signs in product([-1, 0, 1], repeat=m):
        if feasible(a, signs, d):
            p, n, z = [sum(1 << i for i, s in enumerate(signs) if s == val)
                       for val in (1, -1, 0)]
            faces.add((p, n, d - rank[z]))
    actual = numbers("faces")
    assert len(actual) == 3 * len(faces)
    assert set(zip(*[iter(actual)] * 3)) == faces
    assert numbers("chi") == flats(rank, m, d)
    blades = [[x for x in masks if x.bit_count() == k] for k in range(m + 2)]
    proj, section = zip(*(quotient(blades, k, rank) for k in range(m + 1)))
    betti = [p.rows for p in proj[:top + 1]]
    assert numbers("betti") == betti
    delta = [proj[k + 1] * pencil(blades, k, u, v) * section[k] for k in range(top)]
    delta += [sp.zeros(0, betti[-1]), sp.zeros(1, 0)]
    ranks = [matrix.subs(T, 0).rank() for matrix in delta]
    assert numbers("aomoto") == [b - ranks[k - 1] - ranks[k] for k, b in enumerate(betti)]
    generic = numbers("generic")
    assert len(generic) == len(betti)
    for k, b in enumerate(betti):
        minors = divisors(delta[k - 1], delta[k])
        assert generic[k] == b + 1 - len(minors)
        for depth in range(1, b + 1):
            i, h, *coeff = field("jump")
            assert (int(i), int(h)) == (k, depth)
            order = b - depth + 1
            want = minors[order].all_coeffs()[::-1] if order < len(minors) else []
            assert list(map(sp.Rational, coeff)) == want
    basis = numbers("basis")
    chambers = [p for p, n, dim in faces if p | n == (1 << m) - 1]
    assert len(basis) == len(chambers) == sum(betti)
    # Product of positive halfspace indicators evaluated on each chamber.
    table = sp.Matrix([[int((x & p) == x) for x in masks] for p in chambers])
    coords = sp.zeros(len(basis), len(masks))
    for x in masks:
        k = x.bit_count()
        j, *terms = field("blade")
        assert int(j) == x and len(terms) % 2 == 0
        residual = sp.eye(len(blades[k]))[:, blades[k].index(x)]
        for bit, c in zip(terms[::2], terms[1::2]):
            assert int(bit) in basis
            residual[blades[k].index(int(bit))] -= sp.Rational(c)
        assert (proj[k] * residual).is_zero_matrix
        for i, c in enumerate(field("vg")):
            coords[i, x] = sp.Rational(c)
            assert not coords[i, x] or basis[i].bit_count() <= k
    assert table[:, basis] * coords == table
    assert coords[:, basis] == sp.eye(len(basis))
    assert next(lines, "") == ""
    return (3 ** m, len(faces), len(masks), sum(betti))


def main():
    if not __debug__:
        raise RuntimeError("enable assertions for this validation")
    inputs = list(cases())
    records = []
    for d, a, u, v in inputs:
        tokens = [len(a), d, *(x for row in a for x in row), *u, *v]
        records.append(" ".join(map(str, tokens)))
    out = run([argv[1]], input="\n".join(records), text=True, check=True, stdout=-1).stdout
    results = out.split("end\n")
    assert len(results) == len(inputs) + 1 and not results[-1]
    totals = [0] * 4
    for i, (case, result) in enumerate(zip(inputs, results)):
        try:
            totals = [x + y for x, y in zip(totals, check(case, result))]
        except Exception as error:
            raise AssertionError(f"case {i} with input {records[i]}") from error
    print(f"seed {SEED}, {len(inputs)} arrangements, {totals[0]} sign tests, {totals[1]} faces, "
          f"{totals[2]} blades and indicators, {totals[3]} jump ideals passed")


if __name__ == "__main__":
    main()
