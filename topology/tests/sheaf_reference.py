"""SymPy oracle via constrained adjoint domains and direct cohomology quotients."""

from argparse import ArgumentParser
from collections import Counter
import subprocess
from sympy import Matrix, Rational, diag, eye, zeros


def basis(cols, rows):
    return Matrix.hstack(*cols) if cols else zeros(rows, 0)


def kernel(a):
    return basis(a.nullspace(), a.cols)


def image(a):
    return basis(a.columnspace(), a.rows)


def coordinate_tower(d0, d1, g, ages, count):
    stages = []
    maps = []
    previous = None
    for t in range(count):
        select = [eye(len(v))[[j for j, date in enumerate(v) if date <= t], :] for v in ages]
        metric = [s * m * s.T for s, m in zip(select, g)]
        d = [select[q + 1] * a * select[q].T for q, a in enumerate((d0, d1))]
        stages.append((metric, d))
        if previous is not None:
            maps.append([r * s.T for r, s in zip(previous, select)])
        previous = select
    return stages, maps


def cases():
    # Direct full incidence matrices, independent of the C++ sheaf builders.
    yield "sensors", coordinate_tower(
        Matrix(
            [[-1, 0, 1, 0, 0], [0, 1, -1, 0, 0], [0, 1, 0, -1, 0], [1, 0, -1, -1, 0], [-1, 0, 1, 0, 0]]
        ),
        Matrix([[1, 0, 0, 0, -1]]),
        [diag(2, 1, 2, 3, 1), diag(2, 3, 1, 4, 2), diag(5)],
        [[0, 0, 1, 1, 1], [1, 1, 2, 2, 3], [4]],
        5,
    )
    yield "square", coordinate_tower(
        Matrix([[-1, 1, 0, 0], [0, -1, 1, 0], [0, 0, -1, 1], [1, 0, 0, -1], [-1, 0, 1, 0]]),
        Matrix([[1, 1, 0, 0, -1], [0, 0, 1, 1, 1]]),
        [eye(4), eye(5), diag(2, 3)],
        [[1, 1, 1, 1], [2, 2, 2, 2, 3], [3, 3]],
        4,
    )
    source = (
        [diag(1, 2), diag(1, 2, 3, 4), diag(5)],
        [Matrix([[1, 0], [0, 0], [0, 0], [0, 1]]), Matrix([[0, 0, 1, 0]])],
    )
    target = (
        [diag(1, 3), Matrix([[3, 1, 0, 0], [1, 2, 1, 0], [0, 1, 3, 1], [0, 0, 1, 2]]), diag(1)],
        [Matrix([[1, 0], [0, 0], [0, 1], [0, 0]]), Matrix([[0, 0, 0, 1]])],
    )
    yield "compression", ([target, source], [[diag(1, 0), diag(1, 1, 1, 0), zeros(1, 1)]])
    a = Matrix([[1, 0, 1, 0], [-1, 1, 0, 0], [0, 0, 1, 2], [0, 0, 0, 1]])
    b = Matrix([[2, 0, 0, 0], [1, 1, 0, 0], [0, 1, 1, 0], [1, 2, 2, 1]])

    def change(pair, basis):
        g, d = pair
        return ([g[0], basis.T * g[1] * basis, g[2]], [basis.inv() * d[0], d[1] * basis])

    mixed = [change(target, b.inv()), change(source, a)]
    yield "mixed", (mixed, [[diag(1, 0), b * diag(1, 1, 1, 0) * a, zeros(1, 1)]])


def reference(source, target, f, q):
    ga, da = source
    gb, db = target
    g = gb[q]
    upper = da[q] if q < 2 else zeros(0, f.cols)
    lower = db[q - 1] if q else zeros(f.rows, 0)
    wu = ga[q + 1] if q < 2 else zeros(0, 0)
    wl = gb[q - 1] if q else zeros(0, 0)
    # Match the reported basis and choose any right inverse on the image.
    j = image(f)
    right = eye(f.cols)[:, list(f.rref()[1])]
    if j.rows == j.cols:
        right = right * j.inv()
        j = eye(j.rows)
    assert f * right == j
    metric = j.T * g * j
    # Rank via the dimension of (mapped cocycles + exact)/exact.
    cycles = f * kernel(upper)
    rank = cycles.row_join(lower).rank() - lower.rank()

    # Take the adjoint of the coboundary only on vectors with no
    # component visible to the omitted source coordinates.
    allowed = kernel((upper * kernel(f)).T * wu)
    u = allowed.T * wu * upper * right
    up = u.T * (allowed.T * wu * allowed).inv() * u
    # Restrict the previous target group to cochains whose coboundary
    # is itself a mapped cocycle. No Schur complement or lift is used.
    domain = kernel(kernel(cycles.T).T * lower)
    d = j.T * g * lower * domain
    down = d * (domain.T * wl * domain).inv() * d.T

    h = kernel(up + down)
    assert h.cols == rank
    projection = h * (h.T * metric * h).inv() * h.T * metric
    polynomial = (metric.inv() * (up + down)).charpoly().all_coeffs()
    return rank, [metric.rows, *metric, *up, *down, *projection, *polynomial]


def records():
    pairs = {}
    intervals = Counter()
    for name, (stages, maps) in cases():
        n = len(stages)
        for q in range(3):
            table = zeros(n + 1, n + 1)
            for i in range(n):
                f = eye(stages[i][0][q].rows)
                for j in range(i, n):
                    if i < j:
                        f = f * maps[j - 1][q]
                    rank, entries = reference(stages[j], stages[i], f, q)
                    table[i + 1, j] = rank
                    pairs[name, q, i, j] = [rank, *entries]
            # Moebius inversion of the rank invariant. Rows are shifted
            # by one to leave a sentinel for the preceding stage.
            for i in range(n):
                for j in range(i + 1, n + 1):
                    multiplicity = table[i + 1, j - 1] - table[i, j - 1] - table[i + 1, j] + table[i, j]
                    assert multiplicity >= 0
                    if multiplicity:
                        intervals[name, q, i, j] = int(multiplicity)
    return pairs, intervals


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("example")
    args = parser.parse_args()
    expected, intervals = records()
    output = subprocess.check_output([args.example, "--all"], text=True)
    found = Counter()
    entries = 0
    for line in output.splitlines():
        kind, name, degree, i, j, *rest = line.split()
        key = (name, int(degree), int(i), int(j))
        if kind == "interval":
            found[key] += 1
        elif kind == "pair":
            actual = list(map(Rational, rest))
            reference = expected.pop(key)
            if actual != reference:
                raise AssertionError((key, actual, reference))
            entries += len(rest)
        else:
            raise ValueError("unknown record")
    if expected or found != intervals:
        raise AssertionError((list(expected.keys()), found, intervals))
    print(f"{entries} exact scalar entries and {sum(found.values())} intervals agree.")


if __name__ == "__main__":
    main()
