"""Static comparison against steenroder==0.1.0 on two suspensions."""
from itertools import combinations
import numpy as np
import steenroder


def projective_complex():
    # Schwartz, section 4. Generate the cyclic orbits geometrically.
    for base in ("15289","12389","13689","45289","42389","43689",
                 "14256","14356","14259","14368","14726","14768"):
        for row in range(3):
            yield sorted((int(x) - 1 + 3*row) % 9 for x in base)


def projective_real():
    for i in range(5):
        yield [0,1+i,1+(i+1)%5]
        yield [1+i,1+(i+1)%5,1+(i+3)%5]


def check(facets, k):
    faces = {x for s in facets for n in range(1,len(s)+1) for x in combinations(sorted(s),n)}
    simplices = steenroder.suspension(sorted(faces,key=len))
    _, bars = steenroder.barcodes(k,simplices,absolute=True,
                                  filtration_values=np.zeros(len(simplices)),
                                  return_filtration_values=True)
    print("Sq",k,"targets",[(d,row.tolist()) for d,row in enumerate(bars) if len(row)])


if __name__ == "__main__":
    check(projective_real(), 1)
    check(projective_complex(), 2)
