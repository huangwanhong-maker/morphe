"""Compare every interval and the maximum bottleneck across degrees with GUDHI."""

import math
import subprocess
import sys

import gudhi
import gudhi.hera
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching


def reference(row, shape, periodic, pixels):
    n = math.prod(shape)
    values = np.array(row[:n], dtype=float).reshape(shape)
    # 32 exceeds every generated stage. Restrict to t < 32 after reduction.
    values[values < 0] = 32
    field = "top_dimensional_cells" if pixels else "vertices"
    kwargs = {field: values}
    if any(periodic):
        complex_ = gudhi.PeriodicCubicalComplex(**kwargs, periodic_dimensions=periodic)
    else:
        complex_ = gudhi.CubicalComplex(**kwargs)
    intervals = complex_.persistence(homology_coeff_field=2, min_persistence=0)
    actual = sorted((k, int(b), int(d) if d < 32 else -1)
                    for k, (b, d) in intervals if b < 32)
    native = sorted(zip(*[iter(row[n + 1:])] * 3, strict=True))
    if len(native) != row[n] or actual != native:
        raise ValueError((shape, periodic, field, values, actual, native))
    return actual


def independent(a, b):
    """First feasible assignment using SciPy and interchangeable copies."""
    a, b = sorted(a), sorted(b)
    ea = sorted(x for x, y in a if y < 0)
    eb = sorted(x for x, y in b if y < 0)
    if len(ea) != len(eb):
        return math.inf
    base = max((abs(u - v) for u, v in zip(ea, eb)), default=0)
    a = [(x, y) for x, y in a if y >= 0]
    b = [(x, y) for x, y in b if y >= 0]
    m, n = len(a), len(b)
    if m + n == 0:
        return base
    costs = np.zeros((m+n, m+n))
    for i, (x, y) in enumerate(a):
        costs[i, n:] = (y - x) / 2
        for j, (u, v) in enumerate(b):
            costs[i, j] = max(abs(x-u), abs(y-v))
    for j, (u, v) in enumerate(b):
        costs[m:, j] = (v - u) / 2
    for q in np.unique(costs):
        matches = maximum_bipartite_matching(csr_matrix(costs <= q))
        if np.all(matches >= 0):
            return max(q, base)
    raise ValueError("the diagonal always permits a finite assignment")


def distance(a, b, dimensions):
    def part(diagram, k):
        return np.array([(x, y if y >= 0 else math.inf) for d, x, y in diagram if d == k],
                        dtype=float).reshape(-1, 2)

    radius = 0
    for k in range(dimensions + 1):
        x, y = part(a, k), part(b, k)
        actual = gudhi.hera.bottleneck_distance(x, y, delta=0)
        ref = independent([(u, v) for d, u, v in a if d == k],
                          [(u, v) for d, u, v in b if d == k])
        if actual != ref:
            raise ValueError(("Hera and SciPy disagree", x, y, actual, ref))
        radius = max(radius, actual)
    return 2 * radius if math.isfinite(radius) else -1


def main(executable):
    data = subprocess.check_output([executable, "--export"], text=True)
    rows = iter([int(x) for x in line.split()] for line in data.splitlines())
    cases = bars = infinite = 0
    for d, pixels, *flags in rows:
        shape = flags[:d]
        periodic = [bool(v) for v in flags[d:]]
        a, b, c = (reference(next(rows), shape, periodic, pixels) for _ in range(3))
        native = next(rows)
        expected = [distance(a, b, d), distance(a, c, d)]
        if native != expected:
            raise ValueError((shape, periodic, pixels, a, b, c, native, expected))
        cases += 1
        bars += len(a) + len(b) + len(c)
        infinite += native.count(-1)
    if cases != 192:
        raise ValueError("incomplete export")
    print(f"GUDHI {gudhi.__version__}, Hera and SciPy agree on {3*cases} diagrams, {bars} intervals "
          f"and {2*cases} distances ({infinite} infinite)")


if __name__ == "__main__":
    main(sys.argv[1])
