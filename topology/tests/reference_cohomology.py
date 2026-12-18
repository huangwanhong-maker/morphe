"""Independent degree-one checks for the simplicial algorithms, using only Python integers.

A unitriangular representation reads order-three Magnus coefficients of a free word.
Varying the second superdiagonal enumerates all defining systems up to changes of
primitive for the commutator presentation used here. See ../operations.md for signs.
"""

from itertools import product
from math import comb


def inverse(word):
    return tuple(-i for i in word[::-1])


def commutator(a, b):
    return a + b + inverse(a) + inverse(b)


X, Y, Z = (1,), (2,), (3,)
XY = commutator(X, Y)
XXY, YXY = commutator(X, XY), commutator(Y, XY)
XZ = commutator(X, Z)


def multiply(left, right):
    # Entry order 01, 12, 23, 02, 13, 03. Ones on the diagonal are implicit.
    a, b, c, u, v, w = left
    e, f, g, s, t, z = right
    return a + e, b + f, c + g, u + s + a*f, v + t + b*g, w + z + a*t + u*g


def invert(matrix):
    a, b, c, u, v, w = matrix
    return -a, -b, -c, a*b-u, b*c-v, -w+a*v+u*c-a*b*c


def evaluate(word, probe, offsets=(0,)*6):
    matrices = {}
    for j in range(3):
        i = j + 1
        matrices[i] = (*(int(t == i) for t in probe), offsets[j], offsets[j+3], 0)
        matrices[-i] = invert(matrices[i])
    identity = (0,)*6
    result = identity
    for x in word:
        result = multiply(result, matrices[x])
    return result


def heisenberg():
    for word in (XXY, YXY):
        row = []
        for probe in product((1, 2), repeat=3):
            image = evaluate(word, probe)
            assert image[:5] == (0,)*5
            row.append(image[-1])
        print("integer Magnus coefficients", row)
        print("triple evaluations mod 5", [-v % 5 for v in row])
    assert evaluate(XY, (1, 2, 1))[3] == 1
    assert evaluate(XY, (2, 1, 1))[3] == -1


def affine_coset():
    # Both relators have zero exponent sums. Central generator entries drop out.
    pairs = set()
    for shifts in product(range(5), repeat=6):
        a, b = (evaluate(word, (1, 1, 2), shifts) for word in (XXY, XZ))
        assert a[:5] == b[:5] == (0,)*5
        pairs.add((-a[-1] % 5, -b[-1] % 5))
    print("all values from 15625 defining choices", sorted(pairs))
    assert pairs == {(4, i) for i in range(5)}


def cyclic():
    for m in (3, 9, 27):
        triple = evaluate(X*m, (1, 1, 1))
        assert triple[-1] == comb(m, 3) and triple[3] == comb(m, 2)
        obstruction = m//3 % 3
        assert -triple[-1] % 3 == -obstruction % 3
        print(f"order {m}, primary obstruction {obstruction}, triple {-triple[-1] % 3}")


if __name__ == "__main__":
    heisenberg()
    affine_coset()
    cyclic()
