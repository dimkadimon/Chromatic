"""
General k-link chain of double tetrahedra  (corrected geometry).

Vertices.   Anchors X_0 .. X_k with |X_{i-1} X_i| = L = 2*sqrt(2/3) for
             i = 1..k, and a closing chord |X_0 X_k| = 1.

Bases.      For every link i the equilateral triangle T_i of side 1 whose
             circumcircle (radius 1/sqrt(3)) lies in the plane through the
             link's midpoint perpendicular to the link.  Its three vertices are
             at distance 1 from BOTH X_{i-1} and X_i, so
             {X_{i-1}, X_i} is the apex pair of a double tetrahedron over T_i
             and in every proper 4-colouring colour(X_{i-1}) = colour(X_i).
             Hence all anchors X_0..X_k share one colour.  Since |X_0X_k| = 1
             they are adjacent -- contradiction.  The contact graph is therefore
             not 4-colourable: chi >= 5.

             (Each T_i has a free azimuth, the position of its triangle on its
             circle.)

Optimisation.  SLSQP on the anchor positions and the azimuths, with the link
lengths and the closing chord as equality constraints, maximising the smallest
pairwise distance of the whole point set (anchors + base vertices).
"""

import math

import numpy as np
from scipy.optimize import minimize

L = 2.0 * math.sqrt(2.0 / 3.0)
RC = 1.0 / math.sqrt(3.0)


def frame(u):
    u = u / np.linalg.norm(u)
    a = np.array([0.0, 0.0, 1.0]) if abs(u[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    e1 = np.cross(u, a)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(u, e1)
    return e1, e2


def base_triangle(p, q, azim):
    p = np.asarray(p, float)
    q = np.asarray(q, float)
    mid = (p + q) / 2.0
    e1, e2 = frame(q - p)
    return np.array([mid + RC * (math.cos(azim + k * 2 * math.pi / 3) * e1 +
                                 math.sin(azim + k * 2 * math.pi / 3) * e2)
                     for k in range(3)])


def assemble(X, azim):
    """X: (k+1) x 3 anchor positions; azim: k base azimuths.
    Returns (points, anchor part count)."""
    pts = [np.asarray(X[i], float) for i in range(len(X))]
    for i in range(len(X) - 1):
        pts += list(base_triangle(X[i], X[i + 1], azim[i]))
    return np.array(pts)


def min_dist(P):
    D = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=-1)
    np.fill_diagonal(D, np.inf)
    return float(D.min())


def softmin_gap(P, eps=0.02):
    """smooth surrogate for the smallest pairwise distance (maximise it)."""
    D = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=-1)
    np.fill_diagonal(D, np.inf)
    d = D[np.isfinite(D)]
    return -eps * math.log(float(np.sum(np.exp(-d / eps))))


def make_objective(k):
    def unpack(v):
        X = v[:3 * (k + 1)].reshape(k + 1, 3)
        az = v[3 * (k + 1):]
        return X, az

    def cons(v):
        X, az = unpack(v)
        out = []
        for i in range(k):
            out.append(float(np.sum((X[i + 1] - X[i]) ** 2) - L * L))
        out.append(float(np.sum((X[k] - X[0]) ** 2) - 1.0))
        return out

    def obj(v):
        X, az = unpack(v)
        P = assemble(X, az)
        return -softmin_gap(P)

    return obj, cons


def initial_planar(k, t):
    """a planar chain with constant turn angle t, scaled to close with |X0Xk|=1
    (approximately; SLSQP fixes the rest)."""
    alpha = math.pi - t
    X = [np.zeros(3)]
    ang = 0.0
    for i in range(k):
        X.append(X[-1] + L * np.array([math.cos(ang), math.sin(ang), 0.0]))
        ang += alpha
    return np.array(X)


def optimise(k, t0=115.0, restarts=6, seed=0, verbose=True):
    obj, cons = make_objective(k)
    rng = np.random.default_rng(seed)
    best = None
    for r in range(restarts):
        if r == 0:
            X = initial_planar(k, math.radians(t0))
            # rescale so the closing chord is 1 (approximately)
            d = X[-1] - X[0]
            if np.linalg.norm(d) > 0:
                X = X - X[0] + (X - X[0]) * (1.0 / np.linalg.norm(d))
        else:
            X = initial_planar(k, math.radians(rng.uniform(95, 140)))
            X = X + rng.normal(scale=0.25, size=X.shape)
        az = rng.uniform(0, 2 * math.pi, k)
        v0 = np.concatenate([X.ravel(), az])
        res = minimize(obj, v0, constraints=[{"type": "eq", "fun": cons}],
                       method="SLSQP", options=dict(maxiter=600, ftol=1e-12))
        X, az = v0[:3 * (k + 1)].reshape(k + 1, 3), v0[3 * (k + 1):]
        X, az = res.x[:3 * (k + 1)].reshape(k + 1, 3), res.x[3 * (k + 1):]
        P = assemble(X, az)
        md = min_dist(P)
        cerr = max(abs(c) for c in cons(res.x))
        if verbose:
            print("   k=%d restart %d: min_d = %.9f  constraint err %.2e" %
                  (k, r, md, cerr))
        if best is None or md > best[0]:
            best = (md, X.copy(), az.copy(), cerr)
    return best


def main():
    for k in (4, 5, 6, 7):
        print("=== k = %d links ===" % k)
        b = optimise(k, restarts=8, seed=17)
        print("   BEST min_d = %.9f  (constraint err %.2e)" % (b[0], b[3]))
        np.save("/home/user/results/chainN_k%d.npy" % k, b[1])


if __name__ == "__main__":
    main()
