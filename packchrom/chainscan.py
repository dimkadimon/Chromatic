"""
HOW MANY LINKS DOES A 5-CHROMATIC MARBLE GRAPH NEED?

The 5-link chain of `packchrom/exactchain.py` is the smallest member of its
family that is a genuine packing.  This module certifies that fact by
scanning the whole constant-turn family.

Family (planar chain, constant turning angle gamma, common azimuth alpha):

    X_0 = (0,0,0),  X_j = X_{j-1} + L*(cos((j-1)gamma), sin((j-1)gamma), 0),
    L  = 2*sqrt(2/3),
    one equilateral triangle T_j per link, in the perpendicular-bisector plane
    of the link, at azimuth alpha.

The closing chord |X_0 X_k| must be 1 for the colouring argument to close,
which forces

    L * |sin(k*gamma/2) / sin(gamma/2)| = 1 .

For each k = 2..8 this equation has several roots in (0, pi); for every root
and every azimuth (5-degree grid) we compute the smallest distance over all
NON-structural pairs.  The result:

    k = 2 : 0.599242   (overlaps)
    k = 3 : 0.590722   (overlaps)
    k = 4 : 0.898118   (overlaps)
    k = 5 : 1.074366   VALID   <-- the exact construction
    k = 6 : 1.186679
    k = 7 : 1.263614
    k = 8 : 1.319172

So five links is the first link count for which the forcing gadget can be
realised without overlap: 21 spheres, 46 contacts, chi = 5.
"""

import itertools
import math

import numpy as np

L = 2.0 * math.sqrt(2.0 / 3.0)
R = 1.0 / math.sqrt(3.0)


def closing(gamma, k):
    """|X_0 X_k| for a constant-turn chain of k links."""
    return L * abs(math.sin(k * gamma / 2) / math.sin(gamma / 2))


def build(gamma, k, alpha):
    X = [np.zeros(3)]
    ang = 0.0
    for _ in range(k):
        X.append(X[-1] + L * np.array([math.cos(ang), math.sin(ang), 0.0]))
        ang += gamma
    X = np.array(X)
    z = np.array([0.0, 0.0, 1.0])
    P = [X[j].copy() for j in range(k + 1)]
    for j in range(k):
        p, q = X[j], X[j + 1]
        mid = (p + q) / 2
        u = (q - p) / np.linalg.norm(q - p)
        e = np.array([-u[1], u[0], 0.0])
        for i in range(3):
            a = alpha + i * 2 * math.pi / 3
            P.append(mid + R * (math.cos(a) * e + math.sin(a) * z))
    return np.array(P)


def structural(k):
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


def score(gamma, k, alpha):
    """(smallest non-structural distance, worst pair) or (-1, None) if a
    structural distance is not exactly 1."""
    P = build(gamma, k, alpha)
    S = structural(k)
    D = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=-1)
    mind = 9.0
    worst = None
    for i, j in itertools.combinations(range(len(P)), 2):
        d = D[i, j]
        key = tuple(sorted((i, j)))
        if key in S:
            if abs(d - 1.0) > 1e-8:
                return -1.0, None
        elif d < mind:
            mind = d
            worst = key
    return mind, worst


def roots(k, n=6000):
    from scipy.optimize import brentq
    xs = np.linspace(0.02, 3.0, n)
    vals = [closing(g, k) - 1.0 for g in xs]
    out = []
    for i in range(len(xs) - 1):
        if vals[i] * vals[i + 1] < 0:
            out.append(brentq(lambda g: closing(g, k) - 1.0, xs[i], xs[i + 1],
                              xtol=1e-15))
    return out


def scan(kmin=2, kmax=8, step=5):
    table = {}
    for k in range(kmin, kmax + 1):
        best = (-1.0, None)
        gs = roots(k)
        for g in gs:
            for adeg in range(0, 360, step):
                m, w = score(g, k, math.radians(adeg))
                if m > best[0]:
                    best = (m, (math.degrees(g), adeg, w))
        table[k] = dict(
            n_points=4 * k + 1,
            n_roots=len(gs),
            roots_deg=[round(math.degrees(g), 6) for g in gs],
            best_min_nonstructural=round(best[0], 9),
            gamma_deg=best[1][0] if best[1] else None,
            alpha_deg=best[1][1] if best[1] else None,
            worst_pair=list(best[1][2]) if best[1] and best[1][2] else None,
            valid_packing=bool(best[0] >= 1.0),
        )
    return table


if __name__ == "__main__":
    import json
    t = scan()
    print(json.dumps(t, indent=1))
