"""External reference for example_morphe_integral using only SymPy.

Build all seven input complexes in this file. Use ambient lattice
intersections and sums for all persistence and page calculations.
"""

from collections import Counter
from functools import cache
from itertools import combinations
from pathlib import Path
import subprocess
import sys

from sympy import Matrix, ZZ, eye, zeros
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form


def kernel(a):
    # In the column Hermite basis of [I; A], the leading columns
    # ending in zeros generate the entire integer kernel of A.
    graph = hermite_normal_form(eye(a.cols).col_join(a))
    n = 0
    while n < graph.cols and graph[a.cols:, n].is_zero_matrix:
        n += 1
    return graph[:a.cols, :n]


def intersection(a, b):
    xy = kernel(a.row_join(-b))
    return hermite_normal_form(a * xy[:a.cols, :])


def quotient(numerator, denominator):
    basis = hermite_normal_form(numerator)
    if not basis.cols:
        if not denominator.is_zero_matrix:
            raise ArithmeticError("nonzero denominator outside zero lattice")
        return (0,)
    # Use rational linear algebra only to recover coordinates in a
    # verified integral basis. Check inclusion exactly.
    coords = (basis.T * basis).inv() * basis.T * denominator
    if basis * coords != denominator or any(value.q != 1 for value in coords):
        raise ArithmeticError("expected an integral lattice inclusion")
    diagonal = smith_normal_form(coords, domain=ZZ)
    orders = [abs(int(diagonal[i, i])) for i in range(min(diagonal.shape)) if diagonal[i, i]]
    return (basis.cols - len(orders), *(order for order in orders if order != 1))


class Complex:
    def __init__(self, stages, boundaries):
        self.stages = stages
        self.length = max(max(row) for row in stages)
        self.dimension = len(stages) - 1
        self.d = [zeros(0, len(stages[0])), *boundaries, zeros(len(stages[-1]), 0)]
        for k in range(self.dimension + 1):
            if not (self.d[k] * self.d[k + 1]).is_zero_matrix:
                raise ArithmeticError("not a chain complex")

    @cache
    def subspace(self, k, p):
        labels = self.stages[k] if 0 <= k <= self.dimension else []
        active = [i for i, label in enumerate(labels) if label <= p]
        return eye(len(labels)).extract(range(len(labels)), active)

    @cache
    def cycles(self, k, p):
        active = self.subspace(k, p)
        return active * kernel(self.d[k] * active)

    @cache
    def boundaries(self, k, p):
        return self.d[k + 1] * self.subspace(k + 1, p)

    @cache
    def page(self, r, p, k):
        active = self.subspace(k, p)
        allow = self.subspace(k - 1, p - r)
        # Pull back the full allowed target lattice by a graph kernel.
        solutions = kernel((self.d[k] * active).row_join(-allow))
        numerator = active * solutions[:active.cols, :]
        lower = intersection(numerator, self.subspace(k, p - 1))
        upper = intersection(active, self.boundaries(k, p + r - 1))
        return numerator, lower.row_join(upper)

    def invariants(self):
        for k in range(self.dimension + 1):
            for i in range(1, self.length + 1):
                z = self.cycles(k, i)
                older = self.cycles(k, i - 1)
                earlier = self.boundaries(k, i)
                for j in range(i, self.length + 1):
                    bounds = self.boundaries(k, j)
                    hit = intersection(z, bounds)
                    union = z.row_join(bounds)
                    yield (k, "kernel", i, j), quotient(hit, self.boundaries(k, i))
                    yield (k, "image", i, j), quotient(union, bounds)
                    yield (k, "cokernel", i, j), quotient(self.cycles(k, j), union)
                    if j > i:
                        yield (k, "piece", i, j), quotient(hit.row_join(older), earlier.row_join(older))
                    earlier = hit
                yield (k, "piece", i, 0), quotient(z, earlier.row_join(older))
                for r in range(self.length + 1):
                    top, base = self.page(r, i, k)
                    yield (k, "term", r, i), quotient(top, base)
                    image = (0,)
                    if i > r and k > 0:
                        _, denom = self.page(r, i - r, k - 1)
                        image = quotient((self.d[k] * top).row_join(denom), denom)
                    yield (k, "differential", r, i), image


def band(twist):
    # Use row-major numbering by rectangle, independent of the column
    # numbering of the C++ strip. Mark the two long edges of each tile.
    tiles = [(2 * i, 2 * i + 1) for i in range(4)]
    tiles.append((1, 0) if twist else (0, 1))
    triangles, perimeter = [], set()
    for (a, b), (c, d) in zip(tiles, tiles[1:]):
        perimeter.update([tuple(sorted((a, c))), tuple(sorted((b, d)))])
        triangles.extend([tuple(sorted((a, b, d))), tuple(sorted((a, c, d)))])
    edges = sorted({e for t in triangles for e in combinations(t, 2)})
    d1 = zeros(8, len(edges))
    d2 = zeros(len(edges), len(triangles))
    for j, (a, b) in enumerate(edges):
        d1[a, j], d1[b, j] = -1, 1
    for j, tri in enumerate(triangles):
        for i in range(3):
            d2[edges.index(tri[:i] + tri[i+1:]), j] = (-1)**i
    labels = [[1] * 8, [1 if e in perimeter else 2 for e in edges], [3] * 8]
    return Complex(labels, [d1, d2])


def cases():
    yield "mobius", band(True)
    yield "cylinder", band(False)
    yield "extension", Complex([[1], [1, 2], [1, 2]], [zeros(1, 2), Matrix([[2, 1], [0, -2]])])
    for name, mid, last in [("correction", 2, 3), ("padded", 3, 5)]:
        yield name, Complex([[1], [1, mid], [mid, last]], [zeros(1, 2), Matrix([[0, 3], [1, 1]])])
    yield "projective", Complex([[1], [2], [3], [4], [5]], [zeros(1), 2 * eye(1), zeros(1), 2 * eye(1)])
    yield "cone", Complex([[1], [1, 1], [2]], [Matrix([[0, 1]]), Matrix([[3], [0]])])


def main(program):
    output = subprocess.check_output([str(Path(program).resolve()), "--audit"], text=True)
    computed = {}
    for line in output.splitlines():
        name, k, kind, i, j, *data = line.split()
        key = (name, int(k), kind, int(i), int(j))
        if key in computed:
            raise AssertionError(f"duplicate result {key}")
        computed[key] = tuple(map(int, data))

    matched, torsion = Counter(), 0
    for name, complex_ in cases():
        for key, expected in complex_.invariants():
            observed = computed.pop((name, *key))
            if observed != expected:
                raise AssertionError(f"{name} {key} returned {observed}, expected {expected}")
            matched[key[1]] += 1
            torsion += len(expected) > 1
    if computed:
        raise AssertionError(f"unmatched results {list(computed)}")
    print(f"{sum(matched.values())} matching integral groups, {torsion} with torsion")
    print(dict(matched))


if __name__ == "__main__":
    main(sys.argv[1])
