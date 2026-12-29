"""
Global search for a valid 5-chromatic unit-sphere packing built from a chain
of double-tetrahedron gadgets.

The parameterisation in spindle3 is exact (all link lengths = L, closing chord
= 1), so the only thing the optimiser has to achieve is to push every
non-tangent pair to distance >= 1.

Run:  python3 -m packchrom.chain_de [n] [seconds] [seed]
"""

import json
import math
import sys
import time

import numpy as np
from scipy.optimize import differential_evolution, minimize

sys.path.insert(0, "/home/user")
from packchrom import core, spindle3 as S3


def softmin(d, k=60.0):
    m = d.min()
    return -(m - np.log(np.sum(np.exp(-k * (d - m)))) / k)


def make_objective(n):
    npar = 2 * (n - 1) + 1 + n

    def obj(params):
        P, azim = S3.chain_from_params(params, n)
        if P is None:
            return 10.0
        pts = S3.all_points(P, azim)
        D = np.linalg.norm(pts[:, None, :] - pts[None, :, :], axis=-1)
        d = D[np.triu_indices(len(pts), 1)]
        return -softmin(d, 60.0)

    return obj, npar


def bounds(n):
    b = []
    for _ in range(n - 1):
        b.append((0.05, math.pi - 0.05))     # polar angle of a link direction
        b.append((0.0, 2 * math.pi))          # its azimuth
    b.append((0.0, 2 * math.pi))              # closing direction
    b += [(0.0, 2 * math.pi)] * n             # triangle azimuths
    return b


def main():
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    seconds = float(sys.argv[2]) if len(sys.argv) > 2 else 600.0
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 0

    obj, npar = make_objective(n)
    t0 = time.time()
    best = {"n": n, "min_d": -1e9}

    # --- stage 1: differential evolution -------------------------------
    res = differential_evolution(obj, bounds(n), maxiter=1200, popsize=40,
                                  tol=1e-12, seed=seed, polish=False,
                                  init="sobol", mutation=(0.3, 1.2),
                                  recombination=0.9, workers=1)
    cand = res.x
    d = -res.fun
    print("[n=%d] DE finished in %.0fs  softmin=%.6f" % (n, time.time() - t0, d), flush=True)

    # --- stage 2: local polish -----------------------------------------
    res2 = minimize(obj, cand, method="Nelder-Mead",
                    options=dict(maxiter=20000, maxfev=20000, xatol=1e-11, fatol=1e-13))
    if -res2.fun > -res.fun:
        cand = res2.x
    d = -obj(cand)

    P, azim = S3.chain_from_params(cand, n)
    ok = S3.structure_ok(P, azim)
    pts = S3.all_points(P, azim)
    md = S3.min_distance(pts)
    adj, info = core.contact_graph(pts, tol=1e-9)
    chi, lb, _ = core.chromatic_number(adj)
    print("[n=%d] best min_d=%.9f  structure_exact=%s  edges=%d  chi=%s"
          % (n, md, ok, info["n_edges"], chi), flush=True)

    if md > best["min_d"]:
        best = {"n": n, "min_d": float(md), "structure_exact": bool(ok),
                "edges": int(info["n_edges"]), "chi": str(chi),
                "params": [float(v) for v in cand]}

    with open("/home/user/results/chainDE_n%d.json" % n, "w") as fh:
        json.dump(best, fh, indent=1)

    if md >= 1.0 - 1e-9 and ok:
        np.save("/home/user/results/chainDE_pts_n%d.npy" % n, pts)
        np.save("/home/user/results/chainDE_params_n%d.npy" % n, cand)
        print("[n=%d] *** VALID PACKING SAVED ***" % n, flush=True)


if __name__ == "__main__":
    main()
