"""A finite-set reference for the F2 path checks. Standard library only.

Enumerate all maps between three binary planes in all four orientations.
Compute the limit as compatible tuples, and the colimit by enumerating cosets
in the six-dimensional direct sum. There is no matrix reduction here.
"""
from collections import Counter
from itertools import product

plane = range(4)
maps = list(product(plane, repeat=2))


def image(f, x):
    """Two input bits select two output vectors. Addition is XOR."""
    return (f[0] if x & 1 else 0) ^ (f[1] if x & 2 else 0)


def vertex(i, x):
    return x << (2 * i)


def rank(arrows):
    relations = {0}
    for source, target, f in arrows:
        for x in (1, 2):
            relation = vertex(source, x) ^ vertex(target, image(f, x))
            relations |= {r ^ relation for r in relations}
    classes = set()
    for t in product(plane, repeat=3):
        if all(image(f, t[source]) == t[target] for source, target, f in arrows):
            # All components of a compatible tuple have the same colimit class.
            representatives = {min(vertex(i, t[i]) ^ r for r in relations)
                               for i in range(3)}
            assert len(representatives) == 1
            classes |= representatives
    assert len(classes) in (1, 2, 4)
    return len(classes).bit_length() - 1


for left, right in product((True, False), repeat=2):
    first = (0, 1) if left else (1, 0)
    second = (1, 2) if right else (2, 1)
    histogram = Counter(rank([(*first, f), (*second, g)])
                        for f, g in product(maps, repeat=2))
    print(first, second, [histogram[k] for k in range(3)])
