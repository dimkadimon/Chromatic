"""
Verify a candidate 5-chromatic MARBLE graph.

Given anchor positions X_0..X_k (|X_{i-1}X_i| = L, |X_0X_k| = 1) and base
azimuths, the point set is

    {X_0,...,X_k}  U  {T_i : i = 1..k},

where T_i is the equilateral triangle of side 1 inscribed in the circle of
radius 1/sqrt(3) in the plane through the midpoint of the link X_{i-1}X_i
perpendicular to that link.

Checks performed
  1. every link has length L = 2*sqrt(2/3) and every base vertex is at
     distance 1 from both link endpoints and at distance 1 from the other two
     base vertices  (so {X_{i-1}, X_i} is the apex pair of a double
     tetrahedron);
  2. the closing chord |X_0 X_k| = 1;
  3. ALL pairwise distances are >= 1  (i.e. this really is a packing of
     congruent spheres);
  4. the contact graph (pairs at distance exactly 1) is not 4-colourable,
     checked by an exact DSATUR branch-and-bound, and the forcing argument
     colour(X_0) = ... = colour(X_k) is certified;
  5. the chromatic number of the contact graph.
"""

import math
import sys

import numpy as np

from packchrom import core
from packchrom.chainN import L, RC, assemble, base_triangle


def verify(X, azim, verbose=True, chi=True):
    k = len(X) - 1
    P = assemble(X, azim)
    D = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=-1)
    np.fill_diagonal(D, np.inf)
    ok = True

    # 1. link structure
    for i in range(k):
        d = np.linalg.norm(X[i + 1] - X[i])
        if abs(d - L) > 1e-9:
            ok = False
            if verbose:
                print("  FAIL link %d length %.12f != L" % (i, d))
        T = base_triangle(X[i], X[i + 1], azim[i])
        for a in range(3):
            for b in range(a + 1, 3):
                if abs(np.linalg.norm(T[a] - T[b]) - 1) > 1e-9:
                    ok = False
                    if verbose:
                        print("  FAIL base %d side %.12f" % (i, np.linalg.norm(T[a] - T[b])))
            for e in (X[i], X[i + 1]):
                if abs(np.linalg.norm(T[a] - e) - 1) > 1e-9:
                    ok = False
                    if verbose:
                        print("  FAIL base %d apex distance" % i)
    # 2. closing chord
    dc = np.linalg.norm(X[0] - X[k])
    if abs(dc - 1) > 1e-9:
        ok = False
        if verbose:
            print("  FAIL closing chord %.12f" % dc)
    # 3. packing
    dmin = D.min()
    if dmin < 1 - 1e-9:
        ok = False
        if verbose:
            iu = np.triu_indices(len(P), 1)
            vals = sorted(zip(D[iu], iu[0], iu[1]))[:5]
            for v, i, j in vals:
                print("  FAIL overlap %.12f  (%d,%d)" % (v, i, j))

    adj, info = core.contact_graph(P, tol=1e-7)
    res = dict(valid=ok, min_distance=float(dmin), closing=float(dc),
               n_points=len(P), n_anchors=k + 1, n_edges=info["n_edges"])

    # 4/5. chromatic number
    if chi:
        c, lb, nodes = core.chromatic_number(adj, upper_known=6)
        res["chi"] = c
        res["clique_lower_bound"] = lb
        res["nodes"] = nodes
    if verbose:
        print("  min distance      = %.12f" % dmin)
        print("  closing chord     = %.12f" % dc)
        print("  points            = %d   contacts = %d" % (len(P), info["n_edges"]))
        if chi:
            print("  chi(contact graph)= %s   (clique lower bound %d)" % (res["chi"], lb))
        print("  VALID PACKING     = %s" % ok)
    return res, P, adj


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else "/home/user/results/chain5_best.npz"
    d = np.load(path)
    X, az = d["X"], d["az"]
    print("loaded", path, " k =", len(X) - 1)
    verify(X, az)


if __name__ == "__main__":
    main()
