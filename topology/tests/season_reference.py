"""Reproduce circular.md using offline data and a separately built season executable."""
import argparse
import hashlib
import itertools
import subprocess
from decimal import Decimal
from fractions import Fraction
from math import gcd
from pathlib import Path

from sympy import Matrix

SHA256 = "93d32de94b845ab30f73740e87db6df3725664bdaa2847f5a8c50132cf68ca01"
P = 47


def observations(path):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != SHA256:
        raise ValueError("unexpected R co2.R digest")
    values = raw.decode().split("ts(c(")[1].split(")")[0]
    c = [int(100 * Decimal(x.strip())) for x in values.split(",")]
    assert len(c) == 468

    def y(t):
        return 24 * c[t] - c[t - 6] - c[t + 6] - 2 * sum(c[t - 5:t + 6])

    def delay(start, stop):
        times = range((start - 1959) * 12, (stop - 1959) * 12)
        return [(y(t), y(t - 3)) for t in times]

    return delay(1980, 1983), delay(1990, 1996)


def d2(x, y):
    return sum((a - b) ** 2 for a, b in zip(x, y))


def edges_and_faces(training):
    vertices = range(len(training))
    edges = {(i, j): d2(training[i], training[j])
             for i, j in itertools.combinations(vertices, 2)}
    faces = {f: max(edges[e] for e in itertools.combinations(f, 2))
             for f in itertools.combinations(vertices, 3)}
    return edges, faces


def intervals(edges, faces):
    """Independent homology reduction by columns of the signed triangle boundary."""
    # The pivot order is the total edge filtration order.
    def key(e):
        return (edges[e], e)

    pivots, result = {}, []
    for (i, j, k), t in sorted(faces.items(), key=lambda x: (x[1], x[0])):
        v = {(j, k): 1, (i, k): -1, (i, j): 1}
        while v:
            e = max(v, key=key)
            if e not in pivots:
                pivots[e] = v
                if edges[e] < t:
                    result.append((edges[e], t))
                break
            u = pivots[e]
            x = v[e] * pow(u[e], -1, P)
            for f, c in u.items():
                y = (v.get(f, 0) - c * x) % P
                if y:
                    v[f] = y
                else:
                    v.pop(f, None)
    # The terminal graph is complete and connected. All cycles must die.
    assert len(pivots) == len(edges) - 36 + 1
    return sorted(result)


def angular(training, edges, stage):
    """Geometric generator independent of the program's modular representative."""
    z = {}
    for (i, j), t in edges.items():
        if t > stage:
            continue
        x, y = training[i]
        a, b = training[j]
        det = x * b - y * a
        assert det or x * a + y * b > 0  # No edge through the origin.
        # Clockwise crossings of the positive horizontal ray.
        z[i, j] = int(b <= 0 < y and det < 0) - int(y <= 0 < b and det > 0)
    return z


def same_class(z, other):
    """Check equality up to an integral vertex difference in a connected graph."""
    assert z.keys() == other.keys()
    u = {0: 0}
    while len(u) < 36:
        before = len(u)
        for i, j in z:
            step = z[i, j] - other[i, j]
            if i in u:
                u.setdefault(j, u[i] + step)
            elif j in u:
                u[i] = u[j] - step
        assert len(u) > before
    return all(u[j] - u[i] == z[i, j] - other[i, j] for i, j in z)


def reference(edges, faces, stage, z):
    # Incidence rows are head minus tail. Delete the first vertex column.
    incidence, values = [], []
    assert z.keys() == {e for e, t in edges.items() if t <= stage}
    for (i, j), value in z.items():
        row = [0] * 36
        row[i] = -1
        row[j] = 1
        incidence.append(row[1:])
        values.append(value)
    for (i, j, k), t in faces.items():
        if t <= stage:
            assert z[i, j] + z[j, k] == z[i, k]
    # Build a different spanning tree by taking the first frontier edge
    # from a search rooted at the last vertex. Test primitivity by its periods.
    potential = {35: 0}
    while len(potential) < 36:
        for i, j in reversed(z):
            if (i in potential) != (j in potential):
                if i in potential:
                    potential[j] = potential[i] + z[i, j]
                else:
                    potential[i] = potential[j] - z[i, j]
                break
        else:
            raise ValueError("unexpected disconnected prefix")
    g = gcd(*(v + potential[i] - potential[j] for (i, j), v in z.items()))
    a, b = Matrix(incidence), Matrix(values)
    x = -(a.T * a).inv(method="DM") * (a.T * b)
    h = b + a * x
    energy = Fraction(h.dot(h))
    u = [Fraction(0)] + [Fraction(q) for q in x]
    return g, energy, u


def transfer(edges, stage, training, query, u, z):
    # Independent clique test and opposite reference vertex for interpolation.
    support = {}
    for d, i in sorted((d2(x, query), j) for j, x in enumerate(training)):
        if d >= stage or len(support) == 3:
            break
        if all(edges[tuple(sorted((i, j)))] <= stage for j in support):
            support[i] = stage - d
    if not support:
        return None
    base = list(support)[-1]

    def lifted(i):
        if i < base:
            return u[i] - z[i, base]
        if i > base:
            return u[i] + z[base, i]
        return u[i]

    return (sum(w * lifted(i) for i, w in support.items()) / sum(support.values())) % 1


def evaluate(training, test, phases, estimates):
    # Treat coincident nearest phases with different month labels as ambiguous.
    # Count each set once. Report the bounds over all admissible tie resolutions.
    covered = [(j, q) for j, q in enumerate(estimates) if q is not None]

    def distance(a, b, period):
        return min(abs(a - b), period - abs(a - b))

    def nearest(metric):
        distances = [metric(i) for i in range(len(training))]
        best = min(distances)
        return {i % 12 for i, x in enumerate(distances) if x == best}

    def report(name, candidates):
        unique = sum(len(labels) == 1 for labels in candidates)
        correct = sum(labels == {j % 12} for (j, _), labels in zip(covered, candidates))
        possible = sum(j % 12 in labels for (j, _), labels in zip(covered, candidates))
        within = sum(all(distance(m, j % 12, 12) <= 1 for m in labels)
                     for (j, _), labels in zip(covered, candidates))
        print(f"{name}  unique={unique}  ambiguous={len(covered)-unique}  "
              f"exact range=[{correct}, {possible}]  within one for every tie choice={within}")
        return unique, correct, possible, within

    print(f"coverage {len(covered)}/{len(test)}")
    phase = [nearest(lambda i: distance(q, phases[i], 1)) for _, q in covered]
    direct = [nearest(lambda i: d2(training[i], test[j])) for j, _ in covered]
    # A constant-speed clock anchored at Jan 1980, oriented by Feb 1980.
    sign = 1 if (phases[1] - phases[0]) % 1 < Fraction(1, 2) else -1
    clock = [{round(12 * sign * (q - phases[0])) % 12} for _, q in covered]
    assert report("phase", phase) == (66, 66, 72, 72)
    assert report("delay pair", direct) == (72, 71, 71, 72)
    assert report("constant speed", clock) == (72, 6, 6, 36)
    assert all(labels == {(j % 12)} or (j % 12 == 5 and labels == {4, 5})
               for (j, _), labels in zip(covered, phase))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", required=True, type=Path)
    parser.add_argument("--executable", required=True, type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise ValueError("run with assertions enabled")
    training, test = observations(args.data)
    pairs = f"{len(training)}\n" + "".join(f"{x} {y}\n" for x, y in training + test)
    output = subprocess.run([str(args.executable.resolve())], input=pairs,
                            check=True, text=True, stdout=subprocess.PIPE)
    records = [line.split() for line in output.stdout.splitlines()]

    def rows(key):
        return [row[1:] for row in records if row[0] == key]

    edges, faces = edges_and_faces(training)
    bars = sorted((int(a), int(b)) for a, b in rows("bar"))
    assert bars == intervals(edges, faces) and len(bars) == 1
    stage = sum(bars[0]) // 2
    z = angular(training, edges, stage)
    lifted = {(int(a), int(b)): int(v) for a, b, v in rows("edge")}
    assert same_class(z, lifted)
    g, energy, u = reference(edges, faces, stage, z)
    triangles = sum(t <= stage for t in faces.values())
    assert rows("stage") == [list(map(str, (stage, len(z), triangles, g, energy)))]
    assert g == 1 and len(z) == len(rows("edge"))
    phases = [x % 1 for x in u]
    assert rows("vertex") == [[str(i), str(x)] for i, x in enumerate(phases)]
    estimates = [transfer(edges, stage, training, q, u, z) for q in test]
    assert rows("sample") == [[str(i), "missing" if x is None else str(x)]
                              for i, x in enumerate(estimates)]
    print(f"bars={bars}  stage={stage}  edges={len(z)}  faces={triangles}"
          f"  gcd={g}  energy={energy}")
    evaluate(training, test, phases, estimates)


if __name__ == "__main__":
    main()
