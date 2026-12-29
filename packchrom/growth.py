"""
Targeted search for unit-sphere packings in R^3 with a high-chromatic
contact graph.

Growth rule: start from one sphere; repeatedly add a new unit sphere that is
tangent to 1, 2 or 3 existing spheres (so the contact graph stays dense) while
keeping every pairwise distance >= 1 (so the packing stays valid).

  * 3 tangencies: the new centre is one of the two apexes of the regular
    tetrahedron erected on an existing triangular face (2 choices).
  * 2 tangencies: the new centre lies on the circle of points at distance 1
    from two existing centres (continuous choice).
  * 1 tangency  : any point on the unit sphere around an existing centre.

The chromatic number of the contact graph is computed exactly (DSATUR
branch-and-bound).  Random restarts + simulated annealing over the growth.
"""

import math
import numpy as np

from . import core


# ---------------------------------------------------------------- geometry
def tet_apices(A, B, C):
    """Two points at distance 1 from each of A,B,C (A,B,C mutually at distance 1)."""
    n = np.cross(B - A, C - A)
    n /= np.linalg.norm(n)
    cen = (A + B + C) / 3.0
    h = math.sqrt(2.0 / 3.0)
    return cen + h * n, cen - h * n


def circle_points(A, B, rng, n=8):
    """Points at distance 1 from both A and B (A,B at distance 1)."""
    mid = (A + B) / 2.0
    u = (B - A) / np.linalg.norm(B - A)
    a = np.array([1.0, 0.0, 0.0])
    if abs(u @ a) > 0.9:
        a = np.array([0.0, 1.0, 0.0])
    e1 = np.cross(u, a)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(u, e1)
    r = math.sqrt(1.0 - 0.25)
    out = []
    for _ in range(n):
        t = rng.uniform(0, 2 * math.pi)
        out.append(mid + r * (math.cos(t) * e1 + math.sin(t) * e2))
    return out


def feasible(P, p, tol=1e-9):
    if len(P) == 0:
        return True
    P = np.asarray(P)
    d = np.linalg.norm(P - p, axis=1)
    return bool(d.min() >= 1.0 - tol)


def contact_graph_of(P):
    adj, info = core.contact_graph(P)
    return adj, info


# ---------------------------------------------------------------- growth
def grow(rng, n_target=22, tries=4000, P=None):
    """Randomly grow a packing by adding tangent spheres."""
    if P is None:
        P = [np.zeros(3)]
    P = [np.asarray(p, float) for p in P]
    steps = 0
    while len(P) < n_target and steps < tries:
        steps += 1
        arr = np.array(P)
        D = core.dist_matrix(arr)
        iu = np.triu_indices(len(P), 1)
        pairs = [(i, j) for (i, j), dd in zip(zip(iu[0], iu[1]), D[iu]) if abs(dd - 1.0) < 1e-9]
        tris = []
        for (i, j) in pairs:
            for k in range(len(P)):
                if k != i and k != j and abs(D[i, k] - 1) < 1e-9 and abs(D[j, k] - 1) < 1e-9:
                    tris.append((i, j, k))
        cands = []
        if tris and rng.random() < 0.75:
            i, j, k = tris[rng.integers(len(tris))]
            a, b = tet_apices(arr[i], arr[j], arr[k])
            cands = [a, b]
        elif pairs and rng.random() < 0.85:
            i, j = pairs[rng.integers(len(pairs))]
            cands = circle_points(arr[i], arr[j], rng, n=6)
        else:
            i = rng.integers(len(P))
            v = rng.normal(size=3)
            v /= np.linalg.norm(v)
            cands = [arr[i] + v]
        ok = [p for p in cands if feasible(P, p)]
        if not ok:
            continue
        P.append(ok[rng.integers(len(ok))])
    return np.array(P)


# ---------------------------------------------------------------- search
def search(n_target=20, restarts=200, seed=0, node_limit=2_000_000):
    rng = np.random.default_rng(seed)
    best = None
    seen = {}
    for r in range(restarts):
        P = grow(rng, n_target=n_target)
        adj, info = core.contact_graph(P)
        if not info["is_packing"]:
            continue
        chi, lb, nodes = core.chromatic_number(adj, node_limit=node_limit)
        if chi is None:
            continue
        key = (chi, info["n_edges"])
        if best is None or key > (best[0], best[1]["n_edges"]):
            best = (chi, info, P.copy())
            print("  restart %3d: n=%d edges=%d chi=%s (new best)" %
                  (r, len(P), info["n_edges"], chi), flush=True)
        seen[chi] = seen.get(chi, 0) + 1
    return best, seen
