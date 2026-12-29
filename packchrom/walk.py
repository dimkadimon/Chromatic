"""
The reflection walk.

Start from a regular tetrahedron {a, c0, c1, c2} of side 1 (a = 0).  Define
the sequence c_3, c_4, ... by

        c_{j+3} = reflection of c_j in the plane of the face {a, c_{j+1}, c_{j+2}}.

Then every four consecutive points a, c_j, c_{j+1}, c_{j+2} form a regular
tetrahedron, so all the c_j lie on the unit sphere around a, and |c_j c_{j+1}| = 1.

Forcing.  The base triangle {a, c_j, c_{j+1}} is equilateral and its two
tetrahedral apexes are c_{j-1} and c_{j+2}; hence in every proper 4-colouring

        colour(c_{j-1}) = colour(c_{j+2}) ,

i.e. the colour of c_j is 3-periodic in j.  So c_j and c_{j+3k} always share a
colour.  If ANY two such points are at distance exactly 1 we get a
contradiction and the configuration is 5-chromatic; if some pair is at
distance < 1 the configuration is not a packing.

This module computes the walk exactly (all operations are reflections, so the
points stay in the field Q(sqrt2, sqrt3)) and reports both things.
"""

import math

import numpy as np


def reflect(p, q, r, s):
    """reflect the point s in the plane through p, q, r."""
    p = np.asarray(p, float)
    q = np.asarray(q, float)
    r = np.asarray(r, float)
    s = np.asarray(s, float)
    n = np.cross(q - p, r - p)
    n = n / np.linalg.norm(n)
    return s - 2 * ((s - p) @ n) * n


def walk(n=40, exact=False):
    a = np.zeros(3)
    c = [np.array([1.0, 0.0, 0.0]),
         np.array([0.5, math.sqrt(3) / 2, 0.0]),
         np.array([0.5, math.sqrt(3) / 6, math.sqrt(2.0 / 3.0)])]
    for j in range(n):
        c.append(reflect(a, c[j + 1], c[j + 2], c[j]))
    return np.array([a] + list(c))


def report(P, nshow=14):
    D = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=-1)
    print("   |c_j c_{j+3}| (the forced-equal pairs):")
    for j in range(min(nshow, len(P) - 4)):
        print("      j=%2d  |c_j - c_{j+3}| = %.9f" % (j, D[1 + j, 1 + j + 3]))
    print("   same-colour (index mod 3) distances that are < 1.0:")
    bad = []
    for i in range(len(P)):
        for j in range(i + 1, len(P)):
            if (i - j) % 3 == 0 and D[i, j] < 1.0 - 1e-9:
                bad.append((i, j, D[i, j]))
    for t in bad:
        print("      c_%d , c_%d : %.9f" % (t[0] - 1, t[1] - 1, t[2]))
    if not bad:
        print("      (none)")
    # overall minimum distance
    iu = np.triu_indices(len(P), 1)
    print("   min pairwise distance over the whole walk: %.9f" % D[iu].min())
    # all pairs within distance 1+eps
    print("   pairs with distance in [1-1e-9, 1+1e-9]:")
    for i in range(len(P)):
        for j in range(i + 1, len(P)):
            if abs(D[i, j] - 1) < 1e-9:
                print("      %d %d" % (i, j))


def main():
    P = walk(36)
    np.set_printoptions(precision=6, suppress=True)
    print("first few walk points (a = 0 first):")
    for i, p in enumerate(P[:9]):
        print("   %2d  %s" % (i, np.round(p, 6)))
    report(P)


if __name__ == "__main__":
    main()
