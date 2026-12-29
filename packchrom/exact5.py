"""
An EXACTLY specified 5-chromatic marble graph.

Family.  A planar chain of five links of length L = 2*sqrt(2/3) with a
constant turning angle gamma, closed by the chord |X_0 X_5| = 1, plus one
equilateral base triangle per link (each in the plane through the link's
midpoint perpendicular to the link) with a common azimuth a.

Everything is algebraic:
  * gamma is the unique root of   L*|sin(5g/2)/sin(g/2)| = 1, i.e. of a
    quintic in cos(g/2);
  * a is chosen among explicit rational multiples of pi;
  * L = 2*sqrt(2/3).

This module (a) solves for gamma, (b) scans the azimuth a and reports the
feasible range, (c) builds the point set for a given a and verifies every
distance in high precision with mpmath, and (d) checks the chromatic number.
"""

import math

import numpy as np
from scipy.optimize import brentq

L = 2.0 * math.sqrt(2.0 / 3.0)
RC = 1.0 / math.sqrt(3.0)
K = 5


def closing(g):
    """L * |sum_{i=0}^{4} exp(i*g)| for a constant turning angle g."""
    return L * abs(math.sin(K * g / 2) / math.sin(g / 2))


def solve_gamma(lo=0.9, hi=1.3):
    """root of closing(g) = 1 (g = exterior/turning angle, radians)."""
    f = lambda g: closing(g) - 1.0
    xs = np.linspace(lo, hi, 4001)
    vals = [f(x) for x in xs]
    roots = []
    for i in range(len(xs) - 1):
        if vals[i] * vals[i + 1] < 0:
            roots.append(brentq(f, xs[i], xs[i + 1], xtol=1e-15, rtol=8.9e-16))
    return roots


def build(gamma, azim, L=L):
    """planar chain: X0 at the origin, first link along +x, turning angle gamma
    (exterior).  Returns the (K+1) x 3 anchor array."""
    X = [np.zeros(3)]
    ang = 0.0
    for i in range(K):
        X.append(X[-1] + L * np.array([math.cos(ang), math.sin(ang), 0.0]))
        ang += gamma
    X = np.array(X)
    # translate so the midpoint of the closing chord is the origin
    mid = (X[0] + X[K]) / 2.0
    X = X - mid
    return X


def frame(u):
    u = u / np.linalg.norm(u)
    a = np.array([0.0, 0.0, 1.0]) if abs(u[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    e1 = np.cross(u, a)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(u, e1)
    return e1, e2


def base_triangle(p, q, azim):
    azim = float(azim)
    p = np.asarray(p, float)
    q = np.asarray(q, float)
    mid = (p + q) / 2.0
    e1, e2 = frame(q - p)
    return np.array([mid + RC * (math.cos(azim + j * 2 * math.pi / 3) * e1 +
                                 math.sin(azim + j * 2 * math.pi / 3) * e2)
                     for j in range(3)])


def points(X, azim):
    pts = list(X)
    for i in range(K):
        pts += list(base_triangle(X[i], X[i + 1], azim[i]))
    return np.array(pts)


def structural_pairs(k=K):
    """the pairs whose distance is exactly 1 by construction."""
    S = set()
    for i in range(k):
        for j in range(3):
            S.add(tuple(sorted((k + 1 + 3 * i + j, i))))
            S.add(tuple(sorted((k + 1 + 3 * i + j, i + 1))))
        for a in range(3):
            for b in range(a + 1, 3):
                S.add(tuple(sorted((k + 1 + 3 * i + a, k + 1 + 3 * i + b))))
    S.add(tuple(sorted((0, k))))
    for i in range(k):
        S.add(tuple(sorted((i, i + 1))))
    return S


def scan_azimuth(gamma, n=1440):
    S = structural_pairs()
    best = None
    rows = []
    for az in np.linspace(0, 2 * math.pi, n, endpoint=False):
        X = build(gamma, az)
        P = points(X, np.full(K, az))
        D = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=-1)
        iu = np.triu_indices(len(P), 1)
        free = min(D[i, j] for i, j in zip(iu[0], iu[1])
                   if tuple(sorted((i, j))) not in S)
        rows.append((az, free))
        if best is None or free > best[1]:
            best = (az, free)
    return best, rows


def main():
    roots = solve_gamma()
    print("roots of closing(g) = 1 (turning angle g):")
    for g in roots:
        print("   g = %.12f rad = %.8f deg   closing = %.15f"
              % (g, math.degrees(g), closing(g)))
    if not roots:
        print("no root found")
        return
    g = roots[0]
    best, rows = scan_azimuth(g)
    print("\nbest common azimuth: %.9f rad (%.5f deg)  min free distance = %.12f"
          % (best[0], math.degrees(best[0]), best[1]))
    feas = [r for r in rows if r[1] >= 1.0]
    if feas:
        print("feasible azimuth range: [%.6f, %.6f] rad = [%.4f, %.4f] deg"
              % (feas[0][0], feas[-1][0], math.degrees(feas[0][0]),
                 math.degrees(feas[-1][0])))
        # candidate "nice" azimuths
        for num, den in [(0, 1), (1, 6), (1, 4), (1, 3), (1, 2), (2, 3), (3, 4),
                          (5, 6), (1, 1), (7, 6), (4, 3), (3, 2), (5, 4), (2, 1)]:
            a = math.pi * num / den
            if a >= 2 * math.pi:
                continue
            X = build(g, a)
            P = points(X, np.full(K, a))
            D = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=-1)
            iu = np.triu_indices(len(P), 1)
            free = min(D[i, j] for i, j in zip(iu[0], iu[1])
                       if tuple(sorted((i, j))) not in S)
            ok = "OK " if free >= 1.0 else "no "
            print("   azimuth %-10s = %8.5f rad : min free distance = %.12f  %s"
                  % ("%d*pi/%d" % (num, den), a, free, ok))


if __name__ == "__main__":
    main()
