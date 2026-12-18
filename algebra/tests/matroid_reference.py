"""Independent quotient calculations and optional historical road-distance fit."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import combinations, product
from math import comb
from pathlib import Path
import re
from subprocess import check_output

from sympy import Matrix, QQ
from sympy.polys.matrices import DomainMatrix


def models():
    # Incidence triples are in the same edge order as the complete graph.
    edges = list(combinations(range(4), 2))
    triangles = [
        sum(1 << i for i, e in enumerate(edges) if set(e) <= set(t)) for t in combinations(range(4), 3)
    ]
    lines = [
        sum(1 << (i - 1) for i in triple)
        for triple in combinations(range(1, 8), 3)
        if triple[0] ^ triple[1] ^ triple[2] == 0
    ]
    pairs = [3, 12, 48, 192]
    planes = [a | b for a, b in combinations(pairs, 2) if (a, b) != (12, 192)]
    # Each of these five matroids is sparse paving. Forbidden bases
    # are exactly the dependent hyperplanes.
    yield "K4", 6, 3, triangles
    yield "Fano", 7, 3, lines
    yield "Vamos", 8, 4, planes
    yield "Boolean5", 5, 5, []
    yield "U45", 5, 4, []


def signature(m):
    # Real-rootedness for symmetric matrices makes Descartes' rule exact.
    signs = []
    zero = 0
    for x in m.charpoly().all_coeffs():
        zero = zero + 1 if x == 0 else 0
        if x != 0:
            signs.append(x > 0)
    positive = sum(a != b for a, b in zip(signs, signs[1:]))
    return positive, m.rows - positive - zero, zero


def quotient(name, n, r, exceptions):
    d = r - 1
    full = (1 << n) - 1

    def rank(s):
        return min(r, s.bit_count()) - int(s in exceptions)

    flats = [
        s
        for s in range(1, full)
        if all(rank(s | 1 << j) > rank(s) for j in range(n) if not (s >> j) & 1)
    ]
    words = [[()]]
    basis = [[()]]
    for k in range(1, d + 1):
        # Proper flats only. Kill incomparables before linear elimination.
        words.append([w + (f,) for w in words[-1] for f in flats if not w or (w[-1] & f) == w[-1]])
        ids = {w: i for i, w in enumerate(words[k])}
        # Generate every degree-k multiple of sum_{i in F} x_F - sum_{0 in F} x_F.
        rel = {}
        row = 0
        for w in words[k - 1]:
            terms = []
            for f in flats:
                j = ids.get(tuple(sorted(w + (f,))))
                if j is not None:
                    terms.append((f, j))
            for i in range(1, n):
                for f, j in terms:
                    value = ((f >> i) & 1) - (f & 1)
                    if value:
                        rel[row, j] = QQ(value)
                row += 1
        matrix = DomainMatrix.from_dok(rel, (row, len(words[k])), QQ)
        reduced, pivots = matrix.rref(method="GJ")
        dependent = set(pivots)
        basis.append([w for j, w in enumerate(words[k]) if j not in dependent])
    # Normalize the top functional on a maximal squarefree flag.
    ray = reduced.nullspace_from_rref(pivots).to_Matrix()
    if ray.rows != 1:
        raise AssertionError(name)
    top = {w: ray[0, i] for i, w in enumerate(words[d]) if len(set(w)) == d}
    if not top or len(set(top.values())) != 1:
        raise AssertionError("flag normalization")
    flag = next(iter(top.values()))
    degree = {w: int(ray[0, i] / flag) for i, w in enumerate(words[d])}
    if any(flag * degree[w] != ray[0, i] for i, w in enumerate(words[d])):
        raise AssertionError("nonintegral degree")
    sizes = list(map(len, basis))
    record = [
        ["model", name, r, len(flats) + 2, comb(n, r) - len(exceptions), len(top)],
        ["hilbert", *sizes],
    ]

    # Sparse polynomials on the unreduced proper-flat generators.
    def terms(a, k):
        coeff = {(): 1}
        for j in range(k):
            result = defaultdict(int)
            valid = set(words[j + 1])
            for w, c in coeff.items():
                for f, h in a.items():
                    u = tuple(sorted(w + (f,)))
                    if u in valid:
                        result[u] += c * h
            coeff = result
        return coeff

    def evaluate(a, b, i):
        return sum(
            c1 * c2 * degree.get(tuple(sorted(u + v)), 0)
            for u, c1 in terms(a, d - i).items()
            for v, c2 in terms(b, i).items()
        )

    alpha = {f: 1 for f in flats if f & 1}
    beta = {f: 1 for f in flats if not f & 1}
    ample = {f: f.bit_count() * (n - f.bit_count()) for f in flats}
    signed = {f: (7 * f + 5) % 19 - 9 for f in flats}
    record.append(["mu", *[evaluate(alpha, beta, k) for k in range(d + 1)]])
    record.append(
        ["volume", *[F(comb(d, k) * evaluate(ample, signed, k), 3**k) for k in range(d + 1)]]
    )

    def pairing(q, p):
        coeff = terms(ample, d - q - p)

        def entry(a, b):
            return sum(c * degree.get(tuple(sorted(a + b + w)), 0) for w, c in coeff.items())

        return Matrix([[entry(a, b) for b in basis[p]] for a in basis[q]])

    for q in range(1 + d // 2):
        form = (-1) ** q * pairing(q, q)
        if q:
            prim = Matrix.hstack(*pairing(q - 1, q).nullspace())
        else:
            prim = Matrix.eye(1)
        record.append(["form", q, *signature(form), *signature(prim.T * form * prim)])
    return record


def algebra(example):
    observed = check_output([example], text=True).splitlines()
    expected = []
    for model in models():
        for row in quotient(*model):
            expected.append(" ".join(map(str, row)))
    if expected != observed:
        raise AssertionError([(u, v) for u, v in zip(expected, observed) if u != v] or "length")
    print(f"{len(expected)} records agree with the direct rational quotient.")


@cache
def trees(items):
    # Encode a rooted binary tree by the subset of leaves under each
    # internal node. Requiring the first leaf in the left child removes
    # the left-right symmetry.
    if len(items) == 1:
        return [()]
    result = []
    for count in range(len(items) - 1):
        for subset in combinations(items[1:], count):
            left = (items[0],) + subset
            right = tuple(x for x in items if x not in left)
            for a, b in product(trees(left), trees(right)):
                result.append(a + b + (set(items),))
    return result


def best_tree(costs, scales):
    # Every ultrametric has a nested clustering tree with parent
    # heights no lower than child heights. Ties admit binary refinements.
    nodes = tuple(range(5))
    edges = list(combinations(nodes, 2))
    fits = []
    for tree in trees(nodes):
        clusters = [next(c for c in tree if set(e) <= c) for e in edges]
        radius = max(
            F(costs[i] - costs[j], scales[i] + scales[j])
            for i, a in enumerate(clusters)
            for j, b in enumerate(clusters)
            if a <= b
        )
        heights = [
            min(costs[j] + radius * scales[j] for j, b in enumerate(clusters) if a <= b)
            for a in clusters
        ]
        fits.append((radius, heights))
    if len(fits) != 105:
        raise AssertionError(len(fits))
    radius = min(x for x, y in fits)
    point = list(map(max, zip(*(y for x, y in fits if x == radius))))
    if (radius, point) not in fits:
        raise AssertionError("no greatest solution")
    # Brute force all four-edge subsets to count minimizing spanning trees.
    weights = []
    for ids in combinations(range(10), 4):
        seen = {0}
        for _ in range(4):
            for i in ids:
                edge = set(edges[i])
                if seen.intersection(edge):
                    seen.update(edge)
        if len(seen) == 5:
            weights.append(sum(point[i] for i in ids))
    return (radius, point, weights.count(min(weights))), sum(x == radius for x, _ in fits)


def cities(example, path):
    raw = Path(path).read_bytes()
    expected = "2a38fac5505a8c215ddcd05343d2f63e0d7138e11f60630d04db046914533f39"
    if sha256(raw).hexdigest() != expected:
        raise ValueError("unexpected eurodist.R digest")
    # Parse literals only. Do not execute downloaded R code.
    data = raw.decode("ascii")
    values = list(map(int, data.split("structure(c(", 1)[1].split(")", 1)[0].split(",")))
    names = re.findall(r'"([A-Za-z ]+)"', data.split("Labels = ", 1)[1].split(")", 1)[0])
    if len(values) != 210 or len(names) != 21:
        raise ValueError("invalid dist object")
    table = {frozenset(pair): x for pair, x in zip(combinations(names, 2), values)}
    cities = ["Brussels", "Cologne", "Geneva", "Munich", "Paris"]
    costs = [table[frozenset(pair)] for pair in combinations(cities, 2)]
    raw = check_output([example, "--cities"], input=" ".join(map(str, costs)), text=True)
    absolute, relative = raw.splitlines()
    for line, scales, expected in [(absolute, [1] * 10, 21), (relative, costs, 11)]:
        kind, t, n, c, i, *v = line.split()
        result = F(t), list(map(F, v)), int(n)
        best, optima = best_tree(costs, scales)
        if kind != "cities" or result != best or optima != expected:
            raise AssertionError(line)
        print(
            f"{optima} of 105 hierarchies attain radius {t}, {n} minimum spanning trees, obstruction mask {c}, edge {i}."
        )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("example")
    parser.add_argument("--eurodist", help="optional path to the pinned R dataset")
    args = parser.parse_args()
    algebra(args.example)
    if args.eurodist:
        cities(args.example, args.eurodist)
