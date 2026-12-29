"""
The 11-sphere object: an exact packing of 11 congruent unit spheres in R^4 whose contact
graph has chromatic number exactly 6.  Self-contained: the coordinates are written out
explicitly in Q(sqrt5) and everything is verified from scratch.

With  phi = (1+sqrt5)/2,  h = phi/2 = (1+sqrt5)/4,  g = (3+sqrt5)/4,  e = (sqrt5-1)/4 :

    p0  = (-h,        h,   h,   h  )
    p1  = (-1/2,      0,   g,   h  )
    p2  = ( 0,       1/2,  h,   g  )
    p3  = ( 0,         h,  g,  1/2 )
    p4  = ( 0,         g, 1/2,  h  )
    p5  = (-1/2,     phi,  g,   h  )
    p6  = (-1/2,       g,  h,  phi )
    p7  = (-h,       1/2,  g,  phi )
    p8  = (  e,        g,  g,   g  )
    p9  = (-h,         h,  h+1, h  )
    p10 = ( 0,       1/2,  h+1, g  )

Facts (all verified here, exactly):
  * every pairwise squared distance is >= 1, and 36 of the 55 pairs are exactly 1;
  * alpha = 2 (every one of the 165 triples contains a unit pair) => every colour class has
    at most 2 spheres => chi >= ceil(11/2) = 6;
  * an explicit proper 6-colouring exists (classes of sizes 1,2,2,2,2,2) => chi <= 6;
  * hence chi = 6 exactly, and chi_unit(4) >= 6.

The 5 spheres p0..p4 are vertices of the 600-cell scaled by phi; the 6 spheres p5..p10 are
apexes of its tetrahedral cells (points at distance exactly 1 from all four vertices of a K4).

Run: python3 -m packchrom.r4_eleven
"""

from __future__ import annotations

import json
from fractions import Fraction as F
from itertools import combinations

from .r4_exact import Q5, sqd

# ---- the 11 points, as (p, q) meaning p + q*sqrt5 in each coordinate
RAW = [
    [("-1/4", "-1/4"), ("1/4", "1/4"), ("1/4", "1/4"), ("1/4", "1/4")],   # p0 = (-h,h,h,h)
    [("-1/2", "0"),    ("0", "0"),     ("3/4", "1/4"), ("1/4", "1/4")],   # p1
    [("0", "0"),       ("1/2", "0"),   ("1/4", "1/4"), ("3/4", "1/4")],   # p2
    [("0", "0"),       ("1/4", "1/4"), ("3/4", "1/4"), ("1/2", "0")],     # p3
    [("0", "0"),       ("3/4", "1/4"), ("1/2", "0"),   ("1/4", "1/4")],   # p4
    [("-1/2", "0"),    ("1/2", "1/2"), ("3/4", "1/4"), ("1/4", "1/4")],   # p5
    [("-1/2", "0"),    ("3/4", "1/4"), ("1/4", "1/4"), ("1/2", "1/2")],   # p6
    [("-1/4", "-1/4"), ("1/2", "0"),   ("3/4", "1/4"), ("1/2", "1/2")],   # p7
    [("-1/4", "1/4"),  ("3/4", "1/4"), ("3/4", "1/4"), ("3/4", "1/4")],   # p8
    [("-1/4", "-1/4"), ("1/4", "1/4"), ("5/4", "1/4"), ("1/4", "1/4")],   # p9
    [("0", "0"),       ("1/2", "0"),   ("5/4", "1/4"), ("3/4", "1/4")],   # p10
]

CONTACTS = [
    (0, 1), (0, 2), (0, 3), (0, 4), (0, 5), (0, 6), (0, 7), (0, 9),
    (1, 2), (1, 3), (1, 7), (1, 9), (1, 10),
    (2, 3), (2, 4), (2, 6), (2, 7), (2, 8), (2, 10),
    (3, 4), (3, 5), (3, 8), (3, 9), (3, 10),
    (4, 5), (4, 6), (4, 8),
    (5, 6), (5, 8), (5, 9),
    (6, 7), (6, 8),
    (7, 9), (7, 10),
    (8, 10),
    (9, 10),
]

COLOURING = [0, 1, 2, 3, 1, 2, 3, 4, 4, 5, 0]


def points():
    return [tuple(Q5(F(p), F(q)) for p, q in pt) for pt in RAW]


def verify(verbose=True):
    P = points()
    n = len(P)
    assert n == 11

    E = set()
    mind = None
    for i in range(n):
        for j in range(i + 1, n):
            d = sqd(P[i], P[j])
            if mind is None or d < mind:
                mind = d
            s = (d - Q5(1)).sign()
            assert s >= 0, f"overlap between p{i} and p{j}: d^2 = {d.to_float()}"
            if s == 0:
                E.add((i, j))
    assert mind == Q5(1), "minimum distance is not exactly 1"
    if verbose:
        print(f"11 spheres: minimum squared distance exactly 1, {len(E)} contacts")
    assert E == set(CONTACTS), f"contact list mismatch ({len(E ^ set(CONTACTS))} pairs)"

    # alpha = 2 by brute force over all triples
    triples_without_edge = [t for t in combinations(range(n), 3)
                            if not any((min(a, b), max(a, b)) in E
                                       for a, b in combinations(t, 2))]
    assert not triples_without_edge, "some triple is independent"
    if verbose:
        print("alpha = 2  (all 165 triples contain a unit pair)  =>  chi >= ceil(11/2) = 6")

    # explicit 6-colouring
    for i, j in E:
        assert COLOURING[i] != COLOURING[j], f"colouring fails on edge ({i},{j})"
    assert max(COLOURING) == 5
    if verbose:
        from collections import Counter
        print(f"6-colouring {COLOURING} verified, class sizes "
              f"{sorted(Counter(COLOURING).values())}  =>  chi <= 6")

    # independent k-colourability by backtracking (no library, sanity check)
    adj = [set() for _ in range(n)]
    for i, j in E:
        adj[i].add(j)
        adj[j].add(i)

    def k_colourable(k):
        order = sorted(range(n), key=lambda v: -len(adj[v]))
        col = {}

        def bt(i):
            if i == n:
                return True
            v = order[i]
            used = {col[w] for w in adj[v] if w in col}
            for c in range(min(k, i + 1)):     # colour symmetry breaking
                if c not in used:
                    col[v] = c
                    if bt(i + 1):
                        return True
                    del col[v]
            return False
        return bt(0)

    assert not k_colourable(5), "5-colourable -- contradiction!"
    assert k_colourable(6), "not 6-colourable -- contradiction!"
    if verbose:
        print("backtracking: 5-colourable = False, 6-colourable = True  =>  chi = 6")
        print("\nRESULT: 11 congruent unit spheres in R^4, min distance exactly 1,")
        print("        contact graph chi = 6 exactly  =>  chi_unit(4) >= 6")
    return P, E


def certificate():
    P, E = verify(verbose=False)
    return {
        "description": "exact packing of 11 congruent unit spheres in R^4 whose contact graph "
                       "has chromatic number exactly 6",
        "n_spheres": 11,
        "n_contacts": len(E),
        "min_squared_distance": "1",
        "alpha": 2,
        "omega": 4,
        "chi": 6,
        "five_colourable": False,
        "six_colourable": True,
        "chi_lower_bound_argument": "alpha = 2 (all 165 triples contain a unit pair) so every "
                                    "colour class has at most 2 spheres and chi >= ceil(11/2) = 6",
        "chi_upper_bound_argument": "explicit proper 6-colouring, classes of sizes 1,2,2,2,2,2",
        "vertex_critical": True,
        "vertex_critical_note": "deleting any single sphere leaves a 5-colourable contact graph",
        "field": "Q(sqrt(5)); each coordinate is p + q*sqrt(5) with p,q in Q",
        "construction": "5 vertices of the 600-cell scaled by phi (min distance exactly 1) plus "
                        "6 apex spheres of its tetrahedral cells; a vertex-critical subset of "
                        "the 316-sphere packing (results/r4_six_chromatic_certificate.json)",
        "coordinates_pq": [[[p, q] for p, q in pt] for pt in RAW],
        "contacts": [list(e) for e in sorted(E)],
        "colouring_6": COLOURING,
    }


def main():
    print("=== the 11-sphere object in R^4 ===")
    verify(verbose=True)
    cert = certificate()
    path = "results/r4_11cell_certificate.json"
    with open(path, "w") as f:
        json.dump(cert, f, indent=1)
    print(f"\nwrote {path}")


if __name__ == "__main__":
    main()
