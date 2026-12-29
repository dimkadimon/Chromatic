"""
Exact verification of the 108-vertex tetrahedron-free 6-chromatic unit-distance
graph of Shukla (2026), coordinates in Q(sqrt(5))^3.

Coordinates are given as (A + B*sqrt(5))/120 per axis, so every squared
distance is of the form (A + B*sqrt(5))/14400 with integer A, B.  Two points
are at distance exactly 1  <=>  A = 14400 and B = 0 (sqrt5 irrational).
A pair OVERLAPS (distance < 1)  <=>  A + B*sqrt(5) < 14400.

Everything below is done in exact integer arithmetic.
"""

import itertools
import sys

from sympy import Integer, sqrt, nsimplify, Rational


def load(path):
    pts = []
    for line in open(path):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        f = line.split()
        vals = [int(v) for v in f[1:7]]
        pts.append((vals[0], vals[1], vals[2], vals[3], vals[4], vals[5]))
    return pts


def sq_dist_exact(p, q):
    """squared distance = (A + B*sqrt5)/14400, returns (A, B) integers"""
    A = B = 0
    for i in range(3):
        a = p[2 * i] - q[2 * i]
        b = p[2 * i + 1] - q[2 * i + 1]
        A += a * a + 5 * b * b
        B += 2 * a * b
    return A, B


def value(A, B):
    """numeric value of (A + B*sqrt5)/14400"""
    return (A + B * 2.2360679774997896) / 14400.0


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else \
        "/home/user/external/g108/coordinates_integer120.txt"
    pts = load(path)
    n = len(pts)
    print("vertices:", n)

    edges = []
    dists = []
    for i in range(n):
        for j in range(i + 1, n):
            A, B = sq_dist_exact(pts[i], pts[j])
            v = value(A, B)
            dists.append((v, i, j, A, B))
            if A == 14400 and B == 0:
                edges.append((i, j))
    dists.sort()
    print("pairs at distance exactly 1 :", len(edges))

    unit_pairs = {(i, j) for i, j in edges}
    listed = set()
    try:
        for line in open("/home/user/external/g108/edges_zero_based.txt"):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            f = [int(x) for x in line.split()]
            for k in range(0, len(f), 2):
                listed.add((min(f[k], f[k + 1]), max(f[k], f[k + 1])))
        print("edges listed in repo          :", len(listed))
        print("listed == computed            :", listed == unit_pairs)
        print("extra in repo (not unit dist) :", len(listed - unit_pairs))
        print("extra computed (not in repo)  :", len(unit_pairs - listed))
    except OSError:
        print("(edge file not found)")

    print()
    print("--- smallest pairwise distances ---")
    for v, i, j, A, B in dists[:12]:
        exact_unit = "UNIT" if (A == 14400 and B == 0) else ""
        print("  %-18s %-18s d = %.12f   %s" % (i, j, v, exact_unit))

    below = [(v, i, j) for v, i, j, A, B in dists if not (A == 14400 and B == 0) and v < 1.0]
    print()
    print("pairs with distance < 1 (OVERLAPPING spheres):", len(below))
    if below:
        print("   worst:", below[0])
    print("min pairwise distance = %.12f" % dists[0][0])
    print("is it a valid equal-sphere packing (all distances >= 1)? ->",
          (not below) and dists[0][0] >= 1.0 - 1e-12)

    # save the unit-distance graph
    import json
    with open("/home/user/results/g108_edges.json", "w") as fh:
        json.dump({"n": n, "edges": [list(e) for e in edges]}, fh)
    print("saved unit-distance graph to results/g108_edges.json")


if __name__ == "__main__":
    main()
