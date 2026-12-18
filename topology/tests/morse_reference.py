"""Print independent flag-complex persistence intervals using gudhi==3.13.0."""
from itertools import combinations
import math
import gudhi


def flag():
    points = [((7*i+3)%17, (i*i + 2*i)%13, (5*i+1)%11) for i in range(17)]
    tree = gudhi.SimplexTree()
    for i in range(len(points)):
        tree.insert([i], filtration=0)
    for i, j in combinations(range(len(points)), 2):
        d2 = sum((a-b)**2 for a, b in zip(points[i], points[j]))
        if d2 <= 72:
            tree.insert([i,j], filtration=d2)
    tree.expansion(3)
    return tree


def projective():
    tree = gudhi.SimplexTree()
    for i in range(5):
        tree.insert([0, 1+i, 1+(i+1)%5], filtration=4)
        tree.insert([1+i, 1+(i+1)%5, 1+(i+3)%5], filtration=4)
    for i in range(6):
        tree.insert([i], filtration=0)
    for edge in combinations(range(6), 2):
        tree.insert(edge, filtration=1)
    return tree


if __name__ == "__main__":
    for k in (flag(), projective()):
        for p in (2, 3, 101):
            bars = k.persistence(homology_coeff_field=p, persistence_dim_max=True)
            print(k.num_simplices(), p, sorted((d,int(b),int(e) if math.isfinite(e) else -1)
                                               for d,(b,e) in bars))
