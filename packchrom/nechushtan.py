"""
THE NECHUSHTAN GRAPH (10 vertices, 5-chromatic, unit-distance in R^3)
---------------------------------------------------------------------
Exact embedding taken from the Wolfram MathWorld notebook
``GraphTheory/NechushtanGraph.nb`` (vertex 5 of the notebook is the 3D
embedding, with exact coordinates).

Vertices (1-indexed as in the notebook):
    1  (-1/2, -1/2, 0)                        6  (-5/6, 0, -sqrt(23)/6)
    2  (-1/2,  1/2, 0)                        7  (0, (2-sqrt(46))/16, r2)
    3  ( 1/2,  1/2, 0)                        8  (0, -(2+sqrt(46))/16, r1)
    4  ( 1/2, -1/2, 0)                        9  ( 5/6, 0, -sqrt(23)/6)
    5  (0, (sqrt(46)-2)/16, r2)              10  (0, (2+sqrt(46))/16, r1)

where the two quartic roots are
    r1 = Root[1369 - 14080 #^2 + 16384 #^4&, 1, 0]  (the smaller one)
    r2 = Root[1369 - 14080 #^2 + 16384 #^4&, 2, 0]
and, since 1369 - 14080 x^2 + 16384 x^4 = 0 is biquadratic with
discriminant 108527616 = 2^19 * 207,
    r1 = -sqrt((14080 + 512*sqrt(414)) / 32768),
    r2 = -sqrt((14080 - 512*sqrt(414)) / 32768).

Edges (26): {12,14,15,16,18, 23,26,27,2(10), 34,37,39,3(10), 45,48,49,
              56,58,59, 67,68,6(10), 79,7(10), 89, 9(10)}.

WHAT THIS MODULE PROVES
------------------------
  * all 26 edges have distance exactly 1 (symbolically);
  * the graph has chromatic number exactly 5 (exhaustive DSATUR);
  * SEVEN of the nineteen non-edge pairs have distance STRICTLY BELOW 1,
    the smallest being 0.586301969978.

So the Nechushtan graph is a 5-chromatic unit-distance graph in R^3 but it
is NOT a marble graph: it cannot be realized as a contact graph of
congruent spheres.  Because Khalladi (2026) proved that every realization of
the Nechushtan graph in R^3 is congruent to this one up to relabeling, NO
realization of the Nechushtan graph is overlap-free.

That kills the most promising published route to a 6-chromatic marble graph:
the 6-chromatic unit-distance graphs of de Grey (2020), de Grey and
Haugstrup (2022) and Khalladi (2026) are all built from "clamps", each of
which is a copy of the Nechushtan graph together with one octahedron vertex;
hence every one of them contains an overlapping Nechushtan configuration.
"""

import itertools
import json
import os

import numpy as np

RESULTS = "/home/user/results"

# exact coordinates, 1-indexed labels 'v1'..'v10'
EDGES = [
    (1, 2), (1, 4), (1, 5), (1, 6), (1, 8),
    (2, 3), (2, 6), (2, 7), (2, 10),
    (3, 4), (3, 7), (3, 9), (3, 10),
    (4, 5), (4, 8), (4, 9),
    (5, 6), (5, 8), (5, 9),
    (6, 7), (6, 8), (6, 10),
    (7, 9), (7, 10), (8, 9), (9, 10),
]


def exact_points():
    import sympy as sp
    r1 = -sp.sqrt((14080 + 512 * sp.sqrt(414)) / 32768)
    r2 = -sp.sqrt((14080 - 512 * sp.sqrt(414)) / 32768)
    pts = {
        1: (-sp.Rational(1, 2), -sp.Rational(1, 2), 0),
        2: (-sp.Rational(1, 2), sp.Rational(1, 2), 0),
        3: (sp.Rational(1, 2), sp.Rational(1, 2), 0),
        4: (sp.Rational(1, 2), -sp.Rational(1, 2), 0),
        5: (0, (sp.sqrt(46) - 2) / 16, r2),
        6: (-sp.Rational(5, 6), 0, -sp.sqrt(23) / 6),
        7: (0, (2 - sp.sqrt(46)) / 16, r2),
        8: (0, -(2 + sp.sqrt(46)) / 16, r1),
        9: (sp.Rational(5, 6), 0, -sp.sqrt(23) / 6),
        10: (0, (2 + sp.sqrt(46)) / 16, r1),
    }
    return pts


def forcing_structure():
    """WHY the Nechushtan graph is 5-chromatic, and why that is forced.

    The graph is two *tritetrahedral* gadgets.  A tritetrahedral gadget is
    three K4's sharing a common edge; with the shared edge {p,q} coloured
    with two colours, the four "outer" vertices of the gadget avoid both and
    therefore use only the other two colours, so the 3-edge path they form
    forces the two vertices at distance two along the path to coincide.

    In the Nechushtan embedding the two gadgets are
        A: K4's {1,5,6,8}, {1,4,5,8}, {4,5,8,9}   (shared edge {5,8})
        B: K4's {2,3,7,10}, {2,6,7,10}, {3,7,9,10} (shared edge {7,10})
    sharing the (non-adjacent) pair {6,9}.  Gadget A forces colour(6) =
    colour(4); gadget B forces colour(6) = colour(3); but 3 and 4 are
    adjacent, so no proper 4-colouring exists.
    """
    from packchrom import core
    n = 10
    adj = [set() for _ in range(n)]
    for a, b in EDGES:
        adj[a - 1].add(b - 1)
        adj[b - 1].add(a - 1)

    # all K4's
    k4 = []
    for a, b, c, d in itertools.combinations(range(n), 4):
        if all(x in adj[y] for x, y in
               itertools.permutations((a, b, c, d), 2) if x != y):
            k4.append((a + 1, b + 1, c + 1, d + 1))

    # brute-force every proper 4-colouring
    def colourings():
        col = [-1] * n

        def rec(i):
            if i == n:
                yield list(col)
                return
            for c in range(4):
                if all(col[j] < 0 or col[j] != c for j in adj[i]):
                    col[i] = c
                    yield from rec(i + 1)
                    col[i] = -1
        yield from rec(0)

    count = sum(1 for _ in colourings())
    always = []
    if count:
        for a, b in itertools.combinations(range(1, n + 1), 2):
            if all(col[a - 1] == col[b - 1] for col in colourings()):
                always.append((a, b))
    return dict(k4_subgraphs=[list(t) for t in k4],
                number_of_proper_4_colourings=count,
                pairs_equal_in_every_4_colouring=([list(t) for t in always]
                                                  if count else
                                                  "vacuous: there is no proper "
                                                  "4-colouring at all"),
                tritetrahedral_A=[[1, 5, 6, 8], [1, 4, 5, 8], [4, 5, 8, 9]],
                tritetrahedral_B=[[2, 3, 7, 10], [2, 6, 7, 10], [3, 7, 9, 10]],
                shared_pair=[6, 9],
                outer_paths={"A": [6, 1, 4, 9], "B": [6, 2, 3, 9]},
                forcing=("gadget A forces colour(6) = colour(4); gadget B forces "
                         "colour(6) = colour(3); 3 and 4 are adjacent, so no "
                         "proper 4-colouring exists"))


def main():
    import sympy as sp
    from packchrom import core

    print("=" * 74)
    print("NECHUSHTAN GRAPH  --  is it a marble graph?")
    print("=" * 74)

    pts = exact_points()
    # sanity: the quartic relation of the two Root values
    for name, r in (("r1", pts[8][2]), ("r2", pts[5][2])):
        poly = sp.expand(1369 - 14080 * r ** 2 + 16384 * r ** 4)
        print("    %s satisfies 1369-14080 x^2+16384 x^4 = 0 : %s"
              % (name, sp.simplify(poly) == 0))

    n = 10
    E = {(min(a, b), max(a, b)) for a, b in EDGES}
    print("\n    edges: %d" % len(E))

    worst_edge = 0.0
    overlaps = []
    far = []
    for i, j in itertools.combinations(range(1, n + 1), 2):
        d2 = sp.simplify(sum((pts[i][t] - pts[j][t]) ** 2 for t in range(3)))
        d = sp.sqrt(d2)
        key = (min(i, j), max(i, j))
        val = float(sp.N(d, 30))
        if key in E:
            err = abs(float(sp.N(d2 - 1, 30)))
            worst_edge = max(worst_edge, err)
            assert err < 1e-20, (key, sp.sstr(d2))
        else:
            if val < 1.0:
                overlaps.append((key, val))
            else:
                far.append((key, val))

    print("    max |d^2-1| over the %d edges      : %.3e" % (len(E), worst_edge))
    print("    non-edge pairs                    : %d" % (len(overlaps) + len(far)))
    print("    non-edge pairs with distance < 1  : %d" % len(overlaps))
    for key, val in sorted(overlaps, key=lambda t: t[1]):
        print("        %-8s %.12f" % (str(key), val))
    print("    smallest non-edge distance overall : %.12f" %
          min(v for _, v in overlaps + far))

    # chromatic number
    Pn = np.array([[float(sp.N(c, 30)) for c in pts[i]] for i in range(1, n + 1)])
    adj, cinfo = core.contact_graph(Pn, tol=1e-9)
    chi, lb, nodes = core.chromatic_number(adj, upper_known=6)
    print("\n    unit-distance pairs found numerically : %d (expected %d)"
          % (cinfo["n_edges"], len(E)))
    print("    chromatic number                     : %s" % chi)

    assert cinfo["n_edges"] == len(E)
    assert chi == 5
    assert len(overlaps) == 7

    out = {
        "name": "Nechushtan graph (exact 3D embedding)",
        "n_points": 10,
        "n_edges": len(E),
        "chromatic_number": chi,
        "unit_distance_pairs": cinfo["n_edges"],
        "n_overlapping_pairs": len(overlaps),
        "min_separation": min(v for _, v in overlaps + far),
        "overlapping_pairs": [[list(k), v] for k, v in
                              sorted(overlaps, key=lambda t: t[1])],
        "coordinates": [[float(sp.N(c, 30)) for c in pts[i]]
                        for i in range(1, n + 1)],
        "labels": ["v%d" % i for i in range(1, n + 1)],
        "edges": sorted(list(e) for e in E),
        "forcing_structure": forcing_structure(),
        "conclusion": (
            "5-chromatic unit-distance graph in R^3 but NOT a marble graph: "
            "7 non-edge pairs have distance < 1 (minimum 0.586301969978). "
            "Khalladi (2026) shows all realizations are congruent up to "
            "relabeling, so no overlap-free realization exists; hence the "
            "6-chromatic unit-distance graphs built from Nechushtan clamps "
            "(de Grey 2020, de Grey-Haugstrup 2022, Khalladi 2026) cannot be "
            "marble graphs either."),
    }
    os.makedirs(RESULTS, exist_ok=True)
    with open(os.path.join(RESULTS, "nechushtan_analysis.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("\n    results/nechushtan_analysis.json")


if __name__ == "__main__":
    main()
