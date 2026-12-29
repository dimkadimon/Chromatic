"""
Hunt for a 5-link chain that is a VALID packing, and save the best.

Also tries the symmetric (planar, constant turn angle, equal base azimuths)
family, which has an exact algebraic description.
"""

import math
import sys

import numpy as np
from scipy.optimize import minimize

from packchrom.chainN import L, RC, assemble, base_triangle, frame, min_dist
from packchrom.chainN import make_objective, initial_planar


def polish(X, az, k, iters=400):
    obj, cons = make_objective(k)
    v0 = np.concatenate([X.ravel(), az])
    res = minimize(obj, v0, constraints=[{"type": "eq", "fun": cons}],
                   method="SLSQP", options=dict(maxiter=iters, ftol=1e-14))
    Xn = res.x[:3 * (k + 1)].reshape(k + 1, 3)
    azn = res.x[3 * (k + 1):]
    return Xn, azn, res


def planar_family(k, seed=0):
    """planar chain with constant turn angle t and equal base azimuth a."""
    def build(t, a):
        alpha = math.pi - t
        X = [np.zeros(3)]
        ang = 0.0
        for i in range(k):
            X.append(X[-1] + L * np.array([math.cos(ang), math.sin(ang), 0.0]))
            ang += alpha
        X = np.array(X)
        return X, np.full(k, a)

    def neg(v):
        t, a = v
        X, az = build(t, a)
        # scale the chain so that |X0 Xk| = 1 exactly
        s = np.linalg.norm(X[-1] - X[0])
        if s < 1e-9:
            return 10.0
        X = X * (1.0 / s)
        P = assemble(X, az)
        return -min_dist(P)

    from scipy.optimize import differential_evolution
    best = None
    for _ in range(6):
        r = differential_evolution(neg, [(math.radians(60), math.radians(200)),
                                          (0, 2 * math.pi)],
                                   seed=seed, tol=1e-12, polish=True,
                                   maxiter=400, popsize=30)
        if best is None or r.fun < best.fun:
            best = r
    t, a = best.x
    X, az = build(t, a)
    X = X * (1.0 / np.linalg.norm(X[-1] - X[0]))
    return t, a, X, az, -best.fun


def main():
    k = 5
    print("=== planar symmetric family (k=%d) ===" % k)
    t, a, X, az, md = planar_family(k, seed=5)
    print("   turn angle = %.6f deg   azimuth = %.6f rad   min_d = %.9f"
          % (math.degrees(t), a, md))
    np.savez("/home/user/results/chain5_planar.npz", X=X, az=az)

    print("=== general SLSQP multi-start (k=%d) ===" % k)
    rng = np.random.default_rng(23)
    best = None
    for r in range(40):
        X0 = initial_planar(k, math.radians(rng.uniform(100, 140)))
        d = np.linalg.norm(X0[-1] - X0[0])
        X0 = X0 * (1.0 / d)
        X0 = X0 + rng.normal(scale=0.12, size=X0.shape)
        az0 = rng.uniform(0, 2 * math.pi, k)
        Xn, azn, res = polish(X0, az0, k)
        P = assemble(Xn, azn)
        md = min_dist(P)
        cerr = max(abs(c) for c in make_objective(k)[1](
            np.concatenate([Xn.ravel(), azn])))
        if cerr < 1e-9 and (best is None or md > best[0]):
            best = (md, Xn.copy(), azn.copy(), cerr)
            print("   r=%2d  min_d = %.12f  err %.1e   *BEST*" % (r, md, cerr))
    if best:
        np.savez("/home/user/results/chain5_best.npz", X=best[1], az=best[2])
        print("saved /home/user/results/chain5_best.npz  min_d = %.12f" % best[0])


if __name__ == "__main__":
    main()
