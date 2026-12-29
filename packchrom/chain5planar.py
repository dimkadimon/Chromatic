"""
Planar version of the 5-link chain, and a search for an EXACT (algebraic)
solution.

The planar chain: X_0..X_5 in the z = 0 plane, |X_{i-1}X_i| = L = 2*sqrt(2/3),
|X_0X_5| = 1, plus one equilateral base triangle per link, each lying in the
plane through the link's midpoint perpendicular to the link (so each base
triangle sticks out of the plane), with a free azimuth.

Variables: the 12 planar coordinates of the anchors and the 5 azimuths.
Equality constraints: 5 link lengths + 1 closing chord.
Objective: maximise the smallest pairwise distance of all 21 points.
"""

import math

import numpy as np
from scipy.optimize import minimize

from packchrom.chainN import L, RC, assemble, base_triangle, min_dist


def planar_cons(v, k):
    X = v[:2 * (k + 1)].reshape(k + 1, 2)
    out = []
    for i in range(k):
        d = X[i + 1] - X[i]
        out.append(float(d @ d) - L * L)
    d = X[k] - X[0]
    out.append(float(d @ d) - 1.0)
    return out


def planar_obj(v, k):
    X2 = v[:2 * (k + 1)].reshape(k + 1, 2)
    az = v[2 * (k + 1):]
    X = np.column_stack([X2, np.zeros(k + 1)])
    P = assemble(X, az)
    D = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=-1)
    np.fill_diagonal(D, np.inf)
    d = D[np.isfinite(D)]
    eps = 0.01
    return eps * math.log(float(np.sum(np.exp(-d / eps))))


def planar_initial(k, ext):
    """regular-arc planar chain with constant exterior angle `ext` (rad)."""
    X = [np.zeros(2)]
    ang = 0.0
    for i in range(k):
        X.append(X[-1] + L * np.array([math.cos(ang), math.sin(ang)]))
        ang += ext
    return np.array(X)


def solve_planar(k=5, ext0=math.radians(64.4), restarts=30, seed=11):
    rng = np.random.default_rng(seed)
    best = None
    for r in range(restarts):
        X0 = planar_initial(k, ext0 + rng.normal(scale=0.02))
        d = np.linalg.norm(X0[-1] - X0[0])
        if d < 1e-9:
            continue
        X0 = X0 + rng.normal(scale=0.05, size=X0.shape)
        az0 = rng.uniform(0, 2 * math.pi, k)
        v0 = np.concatenate([X0.ravel(), az0])
        res = minimize(planar_obj, v0, args=(k,),
                       constraints=[{"type": "eq", "fun": planar_cons, "args": (k,)}],
                       method="SLSQP", options=dict(maxiter=800, ftol=1e-14))
        v = res.x
        X2 = v[:2 * (k + 1)].reshape(k + 1, 2)
        az = v[2 * (k + 1):]
        X = np.column_stack([X2, np.zeros(k + 1)])
        P = assemble(X, az)
        md = min_dist(P)
        err = max(abs(c) for c in planar_cons(v, k))
        if err < 1e-10 and (best is None or md > best[0]):
            best = (md, X.copy(), az.copy(), err)
            print("   restart %2d: min_d = %.12f  err %.1e  *BEST*" % (r, md, err))
    return best


def analyse(X, az):
    print("   turn angles (exterior, deg):")
    for i in range(len(X) - 2):
        u1 = X[i + 1] - X[i]
        u2 = X[i + 2] - X[i + 1]
        a = math.degrees(math.acos(np.dot(u1, u2) / np.linalg.norm(u1) / np.linalg.norm(u2)))
        print("      %.6f" % (180 - a))
    print("   azimuths (deg):", [round(math.degrees(a) % 360, 6) for a in az])


def main():
    print("=== planar 5-link chain ===")
    b = solve_planar()
    if b:
        md, X, az, err = b
        print("   BEST min_d = %.12f (err %.1e)" % (md, err))
        analyse(X, az)
        np.savez("/home/user/results/chain5_planar_best.npz", X=X, az=az)


if __name__ == "__main__":
    main()
