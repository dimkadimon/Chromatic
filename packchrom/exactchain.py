"""
EXACT, machine-checkable certificate for a 5-chromatic marble graph in R^3.

THE CONSTRUCTION (k = 5 links, planar chain, constant turning angle)
--------------------------------------------------------------------
Let

    b    = sqrt(5 + sqrt(6))                        (algebraic)
    s2   = (5 - b) / 8          = sin^2(gamma/2)
    c2   = (3 + b) / 8          = cos^2(gamma/2)
    gamma = 2*arcsin(sqrt(s2))  in (0, pi)           (the turning angle)
    L    = 2*sqrt(2/3) = sqrt(8/3)                  (link length)
    alpha = pi                                       (base-triangle azimuth)

Then
    cos(gamma) = (b - 1)/4 ,     sin(gamma) = sqrt((5-b)(3+b))/4 ,
so cos^2 + sin^2 = 1 and gamma is exactly 2*arcsin(sqrt(s2)).

ANCHORS.  X_0 = (0,0,0) and
    X_j = X_{j-1} + L * ( cos((j-1)gamma), sin((j-1)gamma), 0 ),   j = 1..k.
The chain lies in the plane z = 0 and turns by gamma at every vertex.

TRIANGLES.  For link j (j = 1..k) let m_j be the midpoint of X_{j-1}X_j,
u_j the UNIT vector along it, e_j the unit vector obtained by rotating u_j by
+90 degrees inside the xy-plane, and f = (0,0,-1).  The base triangle T_j has
vertices

    t_{j,r} = m_j + (1/sqrt3) * ( cos(alpha + 120 r) e_j
                                  + sin(alpha + 120 r) f ),   r = 0,1,2.

Point set P = {X_0..X_k} u T_1 u ... u T_k   (3k + k + 1 = 21 points for k=5).

WHY |X_0 X_k| = 1 EXACTLY
--------------------------
Put u = gamma/2 and s = sin u, so s^2 = s2.  The closing chord of a constant
turn chain is

    |X_0 X_k| = L * sin(k u) / sin(u).

With k = 5 and sin(5u)/sin(u) = 16 s^4 - 20 s^2 + 5, substituting
s^2 = (5 - b)/8 and b^2 = 5 + sqrt(6) gives

    16 s^4 - 20 s^2 + 5 = sqrt(6) / 4          (exact, see verify_closing_chord)

hence |X_0 X_k|^2 = (8/3) * (6/16) = 1.            (verified symbolically)

WHY EVERY STRUCTURAL DISTANCE IS EXACTLY 1
------------------------------------------
  * |t_{j,r} - t_{j,r'}| = (1/sqrt3)*|e^{i(alpha+120r)} - e^{i(alpha+120r')}|
    = (1/sqrt3)*sqrt3 = 1 for r != r'   (equilateral triangle);
  * |t_{j,r} - X_{j-1}|^2 = (L/2)^2 + (1/sqrt3)^2 = 2/3 + 1/3 = 1, because
    the vector m_j - X_{j-1} = (L/2) u_j is orthogonal both to e_j and to f;
  * |t_{j,r} - X_j| = 1 by the same computation;
  * |X_0 X_k| = 1 as above.

There are 3k triangle edges + 6k triangle-anchor edges + 1 closing edge
= 9k + 1 = 46 contacts.

WHY THE CHROMATIC NUMBER IS AT LEAST 5
--------------------------------------
Each T_j is an equilateral triangle of side 1 and every vertex of T_j is at
distance exactly 1 from X_{j-1} and from X_j, so {X_{j-1}} u T_j and
{X_j} u T_j are both K4's.  In any proper colouring with at most four colours
T_j uses three distinct colours and both X_{j-1} and X_j are adjacent to all
three of them, so both must take the fourth colour:

    colour(X_{j-1}) = colour(X_j).

Chaining, X_0,...,X_k all share a colour; but |X_0 X_k| = 1, so X_0 and X_k
are adjacent.  Contradiction.  The contact graph is therefore not 4-colourable.
A 5-colouring is exhibited explicitly (see five_colouring), so chi = 5.

This module:
  * builds the point set exactly (sympy radicals);
  * proves |X_0 X_k| = 1 symbolically;
  * proves every structural distance is exactly 1 symbolically;
  * proves every OTHER distance is > 1 with rigorous interval arithmetic
    (mpmath.iv, directed rounding), so the point set is a genuine packing;
  * computes the contact graph and its exact chromatic number (DSATUR);
  * writes a JSON certificate and a .npy point array to results/.
"""

import json
import math
import os

import numpy as np

RESULTS = "/home/user/results"

K_LINKS = 5


# --------------------------------------------------------------------------
# 1. exact algebra
# --------------------------------------------------------------------------
def exact_constants():
    import sympy as sp
    b = sp.sqrt(5 + sp.sqrt(6))
    s2 = (5 - b) / 8
    c2 = (3 + b) / 8
    L = 2 * sp.sqrt(sp.Rational(2, 3))
    return b, s2, c2, L


def exact_gamma():
    """cos(gamma) and sin(gamma) as exact algebraic numbers.

    cos(gamma) = 1 - 2 sin^2(gamma/2) = (sqrt(5+sqrt6) - 1)/4
    sin(gamma) = 2 sin(gamma/2) cos(gamma/2)
               = sqrt( (5-b)(3+b) ) / 4
    """
    import sympy as sp
    b = sp.sqrt(5 + sp.sqrt(6))
    cg = (b - 1) / 4
    sg = sp.sqrt((5 - b) * (3 + b)) / 4
    return cg, sg


def verify_closing_chord(k=K_LINKS):
    """Symbolic proof that |X_0 X_k| = 1 for k = 5."""
    import sympy as sp
    b = sp.sqrt(5 + sp.sqrt(6))
    s2 = (5 - b) / 8
    ratio = 16 * s2 ** 2 - 20 * s2 + 5          # sin(5u)/sin(u)
    ratio = sp.simplify(sp.expand(ratio))
    L2 = sp.Rational(8, 3)
    chord2 = sp.simplify(sp.expand(L2 * ratio ** 2))
    # independent check that the rotation constants are a unit rotation
    cg, sg = exact_gamma()
    unit = sp.simplify(sp.expand(cg ** 2 + sg ** 2))
    return {
        "k": k,
        "sin5u_over_sinu": sp.sstr(ratio),
        "ratio_equals_sqrt6_over_4": bool(sp.simplify(ratio - sp.sqrt(6) / 4) == 0),
        "chord_squared": sp.sstr(chord2),
        "chord_squared_equals_1": bool(sp.simplify(chord2 - 1) == 0),
        "cos_gamma": sp.sstr(cg),
        "sin_gamma": sp.sstr(sg),
        "cos2_plus_sin2_equals_1": bool(unit == 1),
    }


# --------------------------------------------------------------------------
# 2. exact point set
# --------------------------------------------------------------------------
def default_alpha():
    """The azimuth alpha = pi (equivalently 60 degrees + multiples of 120).

    The admissible azimuths of this construction are alpha = pi/3 + n*2pi/3;
    alpha = pi is one of them and is the cleanest to write down.
    """
    import sympy as sp
    return sp.pi


def exact_points(k=K_LINKS, alpha=None):
    """Exact (sympy) coordinates of the 3k + k + 1 points."""
    import sympy as sp
    if alpha is None:
        alpha = default_alpha()
    cg, sg = exact_gamma()
    L = 2 * sp.sqrt(sp.Rational(2, 3))
    inv_sqrt3 = 1 / sp.sqrt(3)

    # --- anchors: accumulate the chain ---------------------------------
    X = []
    cs, sn = sp.Integer(1), sp.Integer(0)
    prev = [sp.Integer(0), sp.Integer(0), sp.Integer(0)]
    for _ in range(k + 1):
        cur = [sp.simplify(prev[0] + L * cs),
               sp.simplify(prev[1] + L * sn),
               sp.Integer(0)]
        X.append(cur)
        prev = cur
        cs, sn = sp.expand(cs * cg - sn * sg), sp.expand(sn * cg + cs * sg)

    def rot90(u):
        # u = (ux,uy,uz) is a UNIT vector (horizontal here) -> (-uy, ux, 0):
        # the unit vector rotated by +90 degrees inside the xy-plane.
        return [sp.simplify(-u[1]), sp.simplify(u[0]), sp.Integer(0)]

    P = [list(p) for p in X]
    for j in range(k):
        p, q = X[j], X[j + 1]
        mid = [sp.simplify((p[t] + q[t]) / 2) for t in range(3)]
        u = [sp.simplify((q[t] - p[t]) / L) for t in range(3)]   # unit along link
        e = rot90(u)
        f = [sp.Integer(0), sp.Integer(0), sp.Integer(-1)]
        for r in range(3):
            a = alpha + 2 * sp.pi * r / 3
            ca, sa = sp.cos(a), sp.sin(a)
            v = []
            for t in range(3):
                v.append(sp.simplify(
                    sp.expand(mid[t] + inv_sqrt3 * (ca * e[t] + sa * f[t]))))
            P.append(v)
    return P, X


def structural_pairs(k=K_LINKS):
    """The 9k + 1 pairs whose distance is exactly 1."""
    S = set()
    for j in range(k):
        for a in range(3):
            for b in range(a + 1, 3):
                S.add(tuple(sorted((k + 1 + 3 * j + a, k + 1 + 3 * j + b))))
        for i in range(3):
            S.add(tuple(sorted((k + 1 + 3 * j + i, j))))
            S.add(tuple(sorted((k + 1 + 3 * j + i, j + 1))))
    S.add(tuple(sorted((0, k))))
    return S


def exact_distance_checks(k=K_LINKS, alpha=None):
    """Symbolically check every pairwise distance."""
    import sympy as sp
    P, X = exact_points(k, alpha)
    S = structural_pairs(k)
    n = len(P)
    worst_edge = 0.0
    worst_key = None
    bad = []
    free = []
    for i in range(n):
        for j in range(i + 1, n):
            d2 = sp.simplify(sp.expand(
                sum((P[i][t] - P[j][t]) ** 2 for t in range(3))))
            d2 = sp.radsimp(sp.simplify(d2))
            key = tuple(sorted((i, j)))
            if key in S:
                err = sp.simplify(sp.expand(d2 - 1))
                val = abs(float(sp.N(err, 30)))
                if val > worst_edge:
                    worst_edge = val
                    worst_key = key
                if err != 0:
                    bad.append((key, sp.sstr(d2)))
            else:
                free.append((key, d2))
    return P, S, worst_edge, worst_key, bad, free


# --------------------------------------------------------------------------
# 3. rigorous interval verification of the free distances
# --------------------------------------------------------------------------
def interval_free_distances(k=K_LINKS, alpha=None, dps=60):
    """Rigorous interval arithmetic (mpmath.iv) for every NON-structural pair.

    Returns (min_lower_bound, pair, list of violations)."""
    from mpmath import mp, mpf, iv

    iv.dps = dps
    b = iv.sqrt(5 + iv.sqrt(6))
    t = (5 - b) / 8
    c2 = (3 + b) / 8
    Lv = 2 * iv.sqrt(iv.mpf(2) / 3)
    cg = 1 - 2 * t
    sg = 2 * iv.sqrt(t * c2)

    X = [[iv.mpf(0), iv.mpf(0), iv.mpf(0)]]
    cs, sn = iv.mpf(1), iv.mpf(0)
    for _ in range(k):
        prev = X[-1]
        X.append([prev[0] + Lv * cs, prev[1] + Lv * sn, iv.mpf(0)])
        cs, sn = cs * cg - sn * sg, sn * cg + cs * sg

    if alpha is None:
        alpha_iv = iv.pi
    else:
        alpha_iv = iv.mpf(float(alpha))

    P = [list(p) for p in X]
    for j in range(k):
        p, q = X[j], X[j + 1]
        mid = [(p[t] + q[t]) / 2 for t in range(3)]
        u = [(q[t] - p[t]) / Lv for t in range(3)]
        e = [-u[1], u[0], iv.mpf(0)]
        f = [iv.mpf(0), iv.mpf(0), iv.mpf(-1)]
        for r in range(3):
            a = alpha_iv + 2 * iv.pi * r / 3
            P.append([mid[t] + iv.sqrt(iv.mpf(1) / 3) * (iv.cos(a) * e[t] +
                                                        iv.sin(a) * f[t])
                      for t in range(3)])

    S = structural_pairs(k)
    n = len(P)
    best = None
    viol = []
    for i in range(n):
        for j in range(i + 1, n):
            d = iv.sqrt(sum((P[i][t] - P[j][t]) ** 2 for t in range(3)))
            key = tuple(sorted((i, j)))
            if key in S:
                continue
            lo = float(d.a)
            if best is None or lo < best[0]:
                best = (lo, key)
            if lo < 1.0:
                viol.append((key, lo, float(d.b)))
    return best, viol


# --------------------------------------------------------------------------
# 4. numerics for the contact graph and chromatic number
# --------------------------------------------------------------------------
def numeric_points(k=K_LINKS, alpha=None):
    import sympy as sp
    P, _ = exact_points(k, alpha)
    return np.array([[float(sp.N(c, 40)) for c in p] for p in P])


def five_colouring(k=K_LINKS):
    """Explicit 5-colouring of the contact graph.

    The anchors X_0..X_k are coloured alternately 0,1,0,1,...,1, so X_0 and
    X_k (which are adjacent) get different colours.  Each triangle T_j is
    adjacent to X_{j-1} and X_j only (among the anchors), so it may use the
    three remaining colours.
    """
    n = 3 * k + k + 1
    col = [-1] * n
    for j in range(k + 1):
        col[j] = j % 2
    for j in range(k):
        used = {col[j], col[j + 1]}
        free = [c for c in range(5) if c not in used]
        for i in range(3):
            col[k + 1 + 3 * j + i] = free[i]
    return col


# --------------------------------------------------------------------------
# 5. main
# --------------------------------------------------------------------------
def main():
    import sympy as sp
    from packchrom import core

    k = K_LINKS
    alpha = default_alpha()
    print("=" * 74)
    print("EXACT 5-CHROMATIC MARBLE GRAPH IN R^3  --  certificate")
    print("=" * 74)

    print("\n[1] closing chord |X_0 X_k| = 1 -- symbolic")
    info = verify_closing_chord(k)
    for key, val in info.items():
        print("    %-32s %s" % (key, val))
    assert info["chord_squared_equals_1"]
    assert info["ratio_equals_sqrt6_over_4"]
    assert info["cos2_plus_sin2_equals_1"]

    print("\n[2] exact coordinates and exact distance checks")
    P, S, worst_edge, worst_key, bad, free = exact_distance_checks(k, alpha)
    print("    points                        : %d" % len(P))
    print("    structural unit pairs         : %d" % len(S))
    print("    max |d^2 - 1| over structural  : %.3e   at %s" % (worst_edge, worst_key))
    print("    structural pairs failing      : %d" % len(bad))
    if bad:
        for key, d2 in bad[:6]:
            print("      pair %s : d^2 = %s" % (key, d2))
    assert not bad
    assert len(S) == 9 * k + 1 == 46
    assert len(free) == len(P) * (len(P) - 1) // 2 - len(S)

    print("\n[3] rigorous interval check of the %d non-structural pairs" % len(free))
    best, viol = interval_free_distances(k, alpha)
    print("    smallest non-structural distance (rigorous lower bound) = %.15f" % best[0])
    print("    attained at pair              : %s" % (best[1],))
    print("    pairs with lower bound < 1     : %d" % len(viol))
    assert not viol

    print("\n[4] contact graph and chromatic number")
    Pn = numeric_points(k, alpha)
    adj, cinfo = core.contact_graph(Pn, tol=1e-9)
    chi, lb, nodes = core.chromatic_number(adj, upper_known=6)
    print("    vertices / contacts           : %d / %d" % (cinfo["n"], cinfo["n_edges"]))
    print("    minimum pairwise distance     : %.15f" % cinfo["min_distance"])
    print("    exact chromatic number        : %s   (clique lower bound %d)" % (chi, lb))
    col = five_colouring(k)
    ok = all(col[a] != col[b] for a in range(len(col)) for b in adj[a])
    print("    explicit 5-colouring verified : %s" % ok)
    assert chi == 5 and ok
    assert cinfo["n_edges"] == len(S)

    print("\n[5] writing certificate")
    os.makedirs(RESULTS, exist_ok=True)
    cert = {
        "name": "planar 5-link double-tetrahedron chain (exact)",
        "dimension": 3,
        "k_links": k,
        "alpha": "pi",
        "L_squared": "8/3",
        "gamma": "2*arcsin(sqrt((5-sqrt(5+sqrt(6)))/8))",
        "gamma_degrees": 64.383601995,
        "cos_gamma": "(sqrt(5+sqrt(6))-1)/4",
        "sin_gamma": "sqrt((5-sqrt(5+sqrt(6)))(3+sqrt(5+sqrt(6))))/4",
        "n_points": len(P),
        "n_contacts": cinfo["n_edges"],
        "chromatic_number": chi,
        "min_distance": 1.0,
        "min_nonstructural_distance_lower_bound": best[0],
        "min_nonstructural_pair": list(best[1]),
        "coordinates": [[float(sp.N(c, 30)) for c in p] for p in P],
        "labels": (["X%d" % j for j in range(k + 1)] +
                   ["T%d_%d" % (j + 1, i) for j in range(k) for i in range(3)]),
        "structural_edges": sorted(list(e) for e in S),
        "five_colouring": col,
        "closing_chord_proof": {key: str(val) for key, val in info.items()},
        "argument": (
            "Each link's triangle T_j together with X_{j-1} and X_j is a K4, so "
            "every proper 4-colouring forces colour(X_{j-1}) = colour(X_j). "
            "Chaining forces all six anchors X_0..X_5 to share a colour, but "
            "|X_0 X_5| = 1, so X_0 and X_5 are adjacent -- contradiction. "
            "Hence chi >= 5; the listed colouring shows chi <= 5."),
    }
    with open(os.path.join(RESULTS, "five_chromatic_certificate.json"), "w") as fh:
        json.dump(cert, fh, indent=1)
    np.save(os.path.join(RESULTS, "five_chromatic_points.npy"), Pn)
    print("    results/five_chromatic_certificate.json")
    print("    results/five_chromatic_points.npy")
    print("\nALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
