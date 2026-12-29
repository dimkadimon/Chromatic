"""
R^22: a packing of 100 congruent unit spheres whose contact graph has chromatic number
exactly 50, out of the Higman-Sims graph.

Why 22 and why 50
-----------------
Let G be the Higman-Sims strongly regular graph srg(100,22,0,6): 100 vertices, 22-regular,
triangle-free (lambda = 0), mu = 6.  Its eigenvalues are 22 (once), 2 (multiplicity 77) and
-8 (multiplicity 22).  With Q the orthogonal projector onto the eigenspace of -8,

        Q = (A - 22I)(A - 2I) / ((-8-22)(-8-2)) = ((A - 22I)(A - 2I)) / 300 ,

the 100 rows q_i of Q are rational vectors spanning a 22-dimensional space, and

        |q_i - q_j|^2  takes exactly two values: t_adj  (i ~ j)  and  t_non  (i !~ j),

with t_non < t_adj.  Rescaling by 1/sqrt(t_non) turns them into 100 points in R^22 with all
pairwise distances >= 1 and minimum exactly 1 -- a packing of congruent unit spheres -- and
the unit pairs are precisely the NON-adjacent pairs of G.  So the contact graph is the
complement of the Higman-Sims graph.  Since G is triangle-free, omega(G) = 2, hence the
contact graph has independence number 2: every colour class holds at most 2 spheres, so
chi >= ceil(100/2) = 50.  A perfect matching of G is a set of 50 far pairs, i.e. an
explicit 50-colouring.  Therefore chi = 50 exactly.

The same construction gives (see packchrom/srgpack.py for the two small instances):
    Petersen srg(10,3,0,1)  ->  10 spheres in R^4,  chi = 5
    Clebsch  srg(16,5,0,2)  ->  16 spheres in R^5,  chi = 8   (= Cantwell's bound)

All arithmetic is exact rational arithmetic.  The Higman-Sims graph is built from the Witt
design S(3,6,22) (77 hexads on 22 points), whose block list is hard-coded below and
re-verified here: every triple of points lies in exactly one hexad.

Run:  python3 -m packchrom.r22_higman
"""
from __future__ import annotations

import itertools
import json
from fractions import Fraction

HEXADS = [
    [0, 1, 2, 6, 13, 20], [0, 1, 3, 7, 8, 11], [0, 1, 4, 12, 15, 17], [0, 1, 5, 10, 14, 16],
    [0, 1, 9, 18, 19, 21], [0, 2, 3, 4, 16, 21], [0, 2, 5, 11, 12, 19], [0, 2, 7, 9, 14, 17],
    [0, 2, 8, 10, 15, 18], [0, 3, 5, 13, 17, 18], [0, 3, 6, 9, 10, 12], [0, 3, 14, 15, 19, 20],
    [0, 4, 5, 8, 9, 20], [0, 4, 6, 11, 14, 18], [0, 4, 7, 10, 13, 19], [0, 5, 6, 7, 15, 21],
    [0, 6, 8, 16, 17, 19], [0, 7, 12, 16, 18, 20], [0, 8, 12, 13, 14, 21], [0, 9, 11, 13, 15, 16],
    [0, 10, 11, 17, 20, 21], [1, 2, 3, 12, 14, 18], [1, 2, 4, 9, 10, 11], [1, 2, 5, 8, 17, 21],
    [1, 2, 7, 15, 16, 19], [1, 3, 4, 5, 6, 19], [1, 3, 9, 16, 17, 20], [1, 3, 10, 13, 15, 21],
    [1, 4, 7, 14, 20, 21], [1, 4, 8, 13, 16, 18], [1, 5, 7, 9, 12, 13], [1, 5, 11, 15, 18, 20],
    [1, 6, 7, 10, 17, 18], [1, 6, 8, 9, 14, 15], [1, 6, 11, 12, 16, 21], [1, 8, 10, 12, 19, 20],
    [1, 11, 13, 14, 17, 19], [2, 3, 5, 7, 10, 20], [2, 3, 6, 11, 15, 17], [2, 3, 8, 9, 13, 19],
    [2, 4, 5, 13, 14, 15], [2, 4, 6, 7, 8, 12], [2, 4, 17, 18, 19, 20], [2, 5, 6, 9, 16, 18],
    [2, 6, 10, 14, 19, 21], [2, 7, 11, 13, 18, 21], [2, 8, 11, 14, 16, 20], [2, 9, 12, 15, 20, 21],
    [2, 10, 12, 13, 16, 17], [3, 4, 7, 9, 15, 18], [3, 4, 8, 10, 14, 17], [3, 4, 11, 12, 13, 20],
    [3, 5, 8, 12, 15, 16], [3, 5, 9, 11, 14, 21], [3, 6, 7, 13, 14, 16], [3, 6, 8, 18, 20, 21],
    [3, 7, 12, 17, 19, 21], [3, 10, 11, 16, 18, 19], [4, 5, 7, 11, 16, 17], [4, 5, 10, 12, 18, 21],
    [4, 6, 9, 13, 17, 21], [4, 6, 10, 15, 16, 20], [4, 8, 11, 15, 19, 21], [4, 9, 12, 14, 16, 19],
    [5, 6, 8, 10, 11, 13], [5, 6, 12, 14, 17, 20], [5, 7, 8, 14, 18, 19], [5, 9, 10, 15, 17, 19],
    [5, 13, 16, 19, 20, 21], [6, 7, 9, 11, 19, 20], [6, 12, 13, 15, 18, 19], [7, 8, 9, 10, 16, 21],
    [7, 8, 13, 15, 17, 20], [7, 10, 11, 12, 14, 15], [8, 9, 11, 12, 17, 18], [9, 10, 13, 14, 18, 20],
    [14, 15, 16, 17, 18, 21],
]


def witt_design_check(verbose=True):
    tris = set()
    for b in HEXADS:
        for t in itertools.combinations(sorted(set(b)), 3):
            tris.add(t)
    alltris = set(itertools.combinations(range(22), 3))
    assert len(HEXADS) == 77 and all(len(set(b)) == 6 for b in HEXADS)
    assert tris == alltris, "not a Steiner system S(3,6,22)"
    if verbose:
        print("Witt design S(3,6,22): 77 hexads, 1540 triples, each triple in exactly one hexad  [OK]")


def higman_sims(verbose=True):
    """vertices: 0..21 = points, 22..98 = hexads, 99 = infinity"""
    n = 100
    P, H, INF = list(range(22)), list(range(22, 99)), 99
    E = set()
    def add(a, b):
        E.add((min(a, b), max(a, b)))
    for p in P:
        add(p, INF)                                   # infinity is adjacent to all points
    for hi, b in enumerate(HEXADS):
        for p in b:
            add(p, H[hi])                             # point ~ hexad iff it lies in it
    for h1 in range(77):
        for h2 in range(h1 + 1, 77):
            if not set(HEXADS[h1]) & set(HEXADS[h2]):
                add(H[h1], H[h2])                     # two hexads adjacent iff disjoint
    A = [[int((min(i, j), max(i, j)) in E) for j in range(n)] for i in range(n)]
    for i in range(n):
        A[i][i] = 0
    # exact srg verification
    for i in range(n):
        assert sum(A[i]) == 22, f"degree of {i} is {sum(A[i])}"
    for i in range(n):
        for j in range(i + 1, n):
            common = sum(A[i][h] * A[j][h] for h in range(n))
            assert common == (0 if A[i][j] else 6), f"srg condition fails at {i},{j}: {common}"
    if verbose:
        print(f"Higman-Sims graph: 100 vertices, {len(E)} edges, srg(100,22,0,6) verified, triangle-free  [OK]")
    return A, sorted(E)


def exact_projector(A, lam=-8):
    """Q = (A-22I)(A-2I)/300 exactly, in integers"""
    n = len(A)
    B = [[A[i][j] - (22 if i == j else 0) for j in range(n)] for i in range(n)]
    C = [[A[i][j] - (2 if i == j else 0) for j in range(n)] for i in range(n)]
    P = [[sum(B[i][k] * C[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
    Q = [[Fraction(P[i][j], 300) for j in range(n)] for i in range(n)]
    # exact checks: symmetric, idempotent, Q A = -8 Q
    for i in range(n):
        for j in range(n):
            assert Q[i][j] == Q[j][i]
    for i in range(n):
        for j in range(n):
            assert sum(Q[i][k] * Q[k][j] for k in range(n)) == Q[i][j], "not idempotent"
            assert sum(Q[i][k] * A[k][j] for k in range(n)) == -8 * Q[i][j], "wrong eigenspace"
    rank = sum(Q[i][i] for i in range(n))
    assert rank == 22, rank
    return Q, int(rank)


def main():
    print("=== R^22: 100 congruent unit spheres with contact-graph chromatic number 50 ===")
    witt_design_check()
    A, E = higman_sims()
    Q, d = exact_projector(A)
    n = len(Q)
    print(f"exact projector onto the -8 eigenspace: symmetric, idempotent, QA = -8Q, rank = {d}  [OK]")

    # two distances, exactly
    d2 = {}
    for i in range(n):
        for j in range(i + 1, n):
            d2[(i, j)] = Q[i][i] + Q[j][j] - 2 * Q[i][j]
    adj_vals = {d2[k] for k in d2 if A[k[0]][k[1]]}
    non_vals = {d2[k] for k in d2 if not A[k[0]][k[1]]}
    assert len(adj_vals) == 1 and len(non_vals) == 1, "not two-distance"
    a, b = adj_vals.pop(), non_vals.pop()
    small, big, unit_on = (b, a, "non-adjacent") if b < a else (a, b, "adjacent")
    print(f"two squared distances: {unit_on} pairs {small}, the other {big}; ratio {big/small}")
    scale = Fraction(1) / small              # squared scaling factor: unit distance becomes 1
    print(f"scaling by 1/sqrt({small}) makes the minimum distance exactly 1 and the maximum "
          f"squared distance {big/small} > 1  =>  a packing")
    contacts = [k for k in d2 if (A[k[0]][k[1]] == 0) == (unit_on == "non-adjacent")]
    assert len(contacts) == 3850, len(contacts)
    print(f"3850 unit contacts; contact graph = complement of the Higman-Sims graph  [OK]")

    # alpha = 2, verified directly on all C(100,3) triples
    contactset = set(contacts)
    bad = 0
    for t in itertools.combinations(range(n), 3):
        if not any((min(x, y), max(x, y)) in contactset for x, y in itertools.combinations(t, 2)):
            bad += 1
    assert bad == 0
    print("alpha = 2 (all 161700 triples contain a unit pair)  =>  chi >= ceil(100/2) = 50")

    # perfect matching of the Higman-Sims graph  =>  50-colouring
    import networkx as nx
    Gm = nx.Graph()
    Gm.add_nodes_from(range(n))
    Gm.add_edges_from(E)
    M = nx.algorithms.matching.max_weight_matching(Gm, maxcardinality=True)
    assert len(M) == 50, len(M)
    col = [-1] * n
    for c, (u, v) in enumerate(sorted(tuple(sorted(e)) for e in M)):
        assert (min(u, v), max(u, v)) not in contactset, "matched pair must be at non-unit distance"
        col[u] = col[v] = c
    assert min(col) >= 0 and max(col) == 49
    print("perfect matching of 50 far pairs = explicit 50-colouring  =>  chi <= 50")
    print("\nRESULT: 100 congruent unit spheres in R^22, min distance exactly 1,")
    print("        contact-graph chromatic number exactly 50  =>  chi_unit(22) >= 50")

    cert = {
        "description": "packing of 100 congruent unit spheres in R^22 from the Higman-Sims graph: "
                       "contact graph = complement of srg(100,22,0,6), alpha = 2, chi = 50 exactly",
        "n_spheres": n,
        "dimension": d,
        "n_contacts": len(contacts),
        "alpha": 2,
        "chi": 50,
        "chi_lower_bound_argument": "alpha = 2 => chi >= ceil(100/2) = 50; every one of the "
                                    "C(100,3) = 161700 triples contains a unit pair",
        "chi_upper_bound_argument": "a perfect matching of the Higman-Sims graph gives 50 pairs "
                                    "at non-unit distance, i.e. a proper 50-colouring",
        "field": "all coordinates rational: they are the rows of Q = (A-22I)(A-2I)/300, whose "
                 "squared distances are the rationals %s and %s" % (str(small), str(big)),
        "squared_distance_small": str(small),
        "squared_distance_large": str(big),
        "coordinates_rational": int(1) if False else [[str(x) for x in row] for row in Q],
        "contacts": [list(k) for k in contacts],
        "colouring_50": col,
        "hexads": HEXADS,
    }
    with open("results/r22_higman_sims_certificate.json", "w") as f:
        json.dump(cert, f)
    print("\nwrote results/r22_higman_sims_certificate.json")


if __name__ == "__main__":
    main()
