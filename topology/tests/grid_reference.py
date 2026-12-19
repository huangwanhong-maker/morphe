"""Independent small finite-set calculations for example_morphe_grid.

All vector spaces, linear maps and cycles are enumerated using integer masks.
No numerical linear algebra, classification tables or third-party packages.
"""

import argparse
from collections import Counter
from functools import reduce
from itertools import combinations, product
from operator import xor
import subprocess


def log_size(s):
    k = len(s).bit_length()-1
    if 2**k != len(s):
        raise ValueError("expected a vector space")
    return k


def span(generators):
    result = {0}
    for x in generators:
        result |= {x ^ y for y in result}
    return result


def apply(matrix, vector):
    return reduce(xor, (v for i, v in enumerate(matrix) if vector >> i & 1), 0)


def compose(a, b):
    return tuple(apply(a, x) for x in b)


def endomorphisms(dim, arrows):
    # Direct Cartesian product of all local matrices. Check each square.
    matrices = [list(product(range(1 << d), repeat=d)) for d in dim]
    return [f for f in product(*matrices)
            if all(compose(f[j], a) == compose(a, f[i]) for i, j, a in arrows)]


def primitive(end):
    def mul(f, g):
        return tuple(map(compose, f, g))

    def add(f, g):
        return tuple(tuple(map(xor, a, b)) for a, b in zip(f, g))

    # The proper subidempotents of a projector p are precisely the
    # nonzero q != p satisfying pq = qp = q. Keep splitting one pair.
    projectors = [f for f in end if any(map(any, f)) and mul(f, f) == f]
    identity = tuple(tuple(1 << i for i in range(len(a))) for a in end[0])

    def split(p):
        for q in projectors:
            if q != p and mul(q, p) == q == mul(p, q):
                return split(q) + split(add(p, q))
        return [p]

    return split(identity)


def convex(mask, width):
    cells = {i for i in range(width*width) if mask >> i & 1}
    if not cells:
        return False
    edges = set()
    for i, j in product(cells, repeat=2):
        for x in range(i % width, j % width + 1):
            for y in range(i//width, j//width + 1):
                if x + width*y not in cells:
                    return False
        if abs(i % width - j % width) + abs(i//width - j//width) == 1:
            edges.add((i, j))
    reached = {min(cells)}
    for _ in cells:
        reached |= {j for i, j in edges if i in reached}
    return cells == reached


def interval_mask(f, arrows, width):
    points = [span(m) for m in f]
    if any(len(s) > 2 for s in points):
        return None
    mask = sum(1 << i for i, s in enumerate(points) if len(s) == 2)
    if not convex(mask, width):
        return None
    if any({apply(a, x) for x in points[i]} != points[j]
           for i, j, a in arrows if len(points[i]) == len(points[j]) == 2):
        return None
    return mask


def diamonds():
    for code in range(256):
        a, b = (code & 3,), (code >> 2 & 3,)
        c, d = ((code >> k & 1, code >> (k+1) & 1) for k in (4, 6))
        if compose(c, a) != compose(d, b):
            continue
        arrows = [(0, 1, a), (0, 2, b), (1, 3, c), (2, 3, d)]
        end = endomorphisms((1, 2, 2, 1), arrows)
        bars = sorted(interval_mask(f, arrows, 2) for f in primitive(end))
        yield "diamond", code, log_size(end), len(bars), *bars


def planes():
    for kind, t in enumerate([(2, 3), (1, 3), (1, 2)]):
        subspaces = [span(gens) for gens in [(1, 2), (4, 8), (5, 10), (1+4*t[0], 2+4*t[1])]]
        # All endomorphisms come from endomorphisms of the terminal space
        # preserving each plane. Enumerate all 2^16 binary 4x4 matrices.
        end = [(f,) for f in product(range(16), repeat=4)
               if all(apply(f, x) in plane for plane in subspaces for x in plane)]
        pieces = [p[0] for p in primitive(end)]
        # Two pieces in the repeated case have the same three distinct
        # lines in F2^2, hence are isomorphic (all line permutations act).
        if len(pieces) > 1:
            for p in pieces:
                lines = [{apply(p, v) for v in plane} for plane in subspaces]
                assert all(len(line) == 2 for line in lines)
                assert len(set(map(frozenset, lines))) == 3 and lines[2] == lines[3]
        yield "planes", kind, log_size(end), len(pieces), *([0]*len(pieces))


def graph(quad):
    edges = list(combinations(range(5), 2))
    costs = {(0, 1): (0, 0), (0, 2): (0, 0), (0, 3): (0, 0),
             (1, 2): (0, 2), (1, 3): (1, 1), (2, 3): (2, 0)}
    faces = [(1, 2, 3)]
    if quad:
        costs.update({(i, 4): (2, 2) for i in range(4)})
        faces = [(0, 1, 4), (1, 2, 4), (2, 3, 4), (0, 3, 4)]
    boundaries = [sum(1 << edges.index(e) for e in combinations(f, 2)) for f in faces]
    spaces, coords, arrows = [], [], []
    for i in range(9):
        x, y = i % 3, i//3
        chains = span(1 << edges.index(e) for e, (u, v) in costs.items() if x >= u and y >= v)
        boundary = [(1 << a)+(1 << b) for a, b in edges]
        cycles = {c for c in chains if apply(boundary, c) == 0}
        assigned = {b: 0 for b in span(boundaries if i == 8 else [])}
        basis = []
        while cycles - assigned.keys():
            v = min(cycles - assigned.keys())
            assigned.update({c ^ v: k | (1 << len(basis)) for c, k in assigned.items()})
            basis.append(v)
        for j in ([i-1] if x else []) + ([i-3] if y else []):
            arrows.append((j, i, tuple(assigned[v] for v in spaces[j])))
        spaces.append(basis)
        coords.append(assigned)
    loops = {i: tuple(10*a+b for k, (a, b) in enumerate(edges) if spaces[i][0] >> k & 1)
             for i in (2, 4, 6)}
    return list(map(len, spaces)), arrows, loops


def generalized(dim, arrows, mask):
    # Directly enumerate the limit and the quotient defining the colimit.
    vertices = [i for i in range(9) if mask >> i & 1]
    active = [(i, j, a) for i, j, a in arrows if i in vertices and j in vertices]
    shift = [sum(dim[:k]) for k in range(9)]
    relations = span((1 << (shift[i]+k)) ^ (v << shift[j])
                     for i, j, a in active for k, v in enumerate(a))
    classes = set()
    for row in product(*(range(1 << dim[i]) for i in vertices)):
        s = dict(zip(vertices, row))
        if all(apply(a, s[i]) == s[j] for i, j, a in active):
            classes.add(min((row[0] << shift[vertices[0]]) ^ v for v in relations))
    return log_size(classes)


def network(quad):
    dim, arrows, loops = graph(quad)
    end = endomorphisms(dim, arrows)
    pieces = primitive(end)
    actual = Counter(interval_mask(f, arrows, 3) for f in pieces)
    yield "network", quad, log_size(end), len(pieces), int(None not in actual), int(None in actual), generalized(dim, arrows, 484)
    for i, loop in loops.items():
        yield "loop", quad, i, *loop
    weights = {}
    for mask in sorted(range(1, 512), key=int.bit_count, reverse=True):
        if not convex(mask, 3):
            continue
        rank = generalized(dim, arrows, mask)
        weights[mask] = rank - sum(w for bigger, w in weights.items() if mask & bigger == mask)
        if rank or weights[mask] or actual[mask]:
            yield "interval", quad, mask, rank, weights[mask], actual[mask]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", help="path to example_morphe_grid")
    lines = subprocess.check_output([parser.parse_args().executable, "--diamonds"], text=True)
    expected = Counter([*network(0), *network(1), *planes(), *diamonds()])
    observed = Counter()
    witnesses = 0
    for line in lines.splitlines():
        tag, *fields = line.split()
        if tag == "witness":
            x, y, z, dual = map(int, fields)
            if {x, y, z} != {1, 2, 3} or dual not in range(1, 4) or (dual & x).bit_count() != 1:
                raise ValueError("invalid three-line obstruction")
            witnesses += 1
        else:
            observed[tag, *map(int, fields)] += 1
    if observed != expected or witnesses != 1:
        raise ValueError((observed-expected, expected-observed, witnesses))
    print(len(lines.splitlines()), "rows verified", sum(v for k, v in expected.items() if k[0] == "diamond"),
          "commuting squares")


if __name__ == "__main__":
    main()
