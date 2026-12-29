"""
A dimension-independent version of the "apex" construction, for exploring R^d, d >= 4.

Mechanism
---------
In R^d take a clique of d mutually tangent unit spheres (a regular (d-1)-simplex of edge 1).
Its affine span has dimension d-1, so the set of points equidistant from all d centres is a
LINE.  The two points on that line at distance exactly 1 from all of them are the apexes;
apex + clique is a K_{d+1}, the largest clique a congruent-sphere contact graph can contain
in R^d.  This is precisely what fails in R^3, where the locus is a single point at distance
sqrt(6)/4 != 1.

Given a base unit-sphere packing P in R^d we
  1. compute its contact graph,
  2. enumerate its d-cliques,
  3. add the apexes that do not overlap P (distance >= 1 from every point of P),
  4. greedily pick a pairwise compatible subset,
  5. report the exact chromatic number of the resulting contact graph (SAT).
"""

from __future__ import annotations

import itertools

import numpy as np

TOL = 1e-8


# ---------------------------------------------------------------- base packings
def cross_polytope(d):
    """d-cross-polytope, edge length exactly 1: +-e_i/sqrt2.  alpha = 2."""
    P = []
    for i in range(d):
        for s in (1, -1):
            v = np.zeros(d)
            v[i] = s / np.sqrt(2)
            P.append(v)
    return np.array(P)


def demihypercube(d):
    """vertices (+-1/2)^d with an even number of minus signs: min distance 1, alpha = A(d,4)."""
    P = []
    for signs in itertools.product([1, -1], repeat=d):
        if signs.count(-1) % 2 == 0:
            P.append(np.array([s / 2 for s in signs]))
    return np.array(P)


def cube(d):
    """d-cube scaled to edge length 1."""
    return np.array([np.array(s, dtype=float) / 2 for s in itertools.product([1, -1], repeat=d)])


# ---------------------------------------------------------------- geometry
def distances(P):
    D = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=2)
    np.fill_diagonal(D, np.inf)
    return D


def contact_edges(D, tol=TOL):
    n = D.shape[0]
    return [(i, j) for i in range(n) for j in range(i + 1, n) if abs(D[i, j] - 1) < tol]


def cliques(n, E, size):
    """all cliques of exactly `size` in the graph (E) -- Bron-Kerbosch-ish enumeration"""
    adj = [set() for _ in range(n)]
    for i, j in E:
        adj[i].add(j)
        adj[j].add(i)
    out = []

    def ext(R, P, X):
        if len(R) == size:
            out.append(tuple(sorted(R)))
            return
        if len(R) + len(P) < size:
            return
        for v in list(P):
            ext(R | {v}, P & adj[v], X & adj[v])
            P = P - {v}
            X = X | {v}
    # iterative deepening is unnecessary; plain recursion on sorted vertices
    ext(set(), set(range(n)), set())
    return sorted(set(out))


def apexes(clique, P):
    """the two points at distance exactly 1 from all d points of the clique"""
    V = P[list(clique)]
    d = V.shape[1]
    cen = V.mean(axis=0)
    diffs = V - cen
    # null space of the (d x d) span: 1-dimensional
    _, s, Vt = np.linalg.svd(diffs)
    nvec = Vt[-1]
    nvec = nvec / np.linalg.norm(nvec)
    r2 = float(np.sum((V[0] - cen) ** 2))
    h2 = 1.0 - r2
    if h2 <= 0:
        return []
    h = np.sqrt(h2)
    return [cen + h * nvec, cen - h * nvec]


def admissible_apexes(clique_list, P, tol=TOL):
    out = []
    for cl in clique_list:
        for w in apexes(cl, P):
            dd = np.linalg.norm(P - w, axis=1)
            if dd.min() >= 1 - tol:
                con = tuple(int(i) for i in np.where(np.abs(dd - 1) < tol)[0])
                out.append((w, cl, con))
    return out


def greedy_compatible(apex_pts, seed=0):
    m = len(apex_pts)
    if m == 0:
        return []
    X = np.array(apex_pts)
    D = np.linalg.norm(X[:, None, :] - X[None, :, :], axis=2)
    rng = np.random.default_rng(seed)
    order = rng.permutation(m)
    free = np.ones(m, bool)
    chosen = []
    for i in order:
        if not free[i]:
            continue
        chosen.append(int(i))
        free &= D[i] >= 1 - TOL
        free[i] = False
    return chosen


# ---------------------------------------------------------------- colouring
def dsatur(n, E):
    adj = [set() for _ in range(n)]
    for i, j in E:
        adj[i].add(j)
        adj[j].add(i)
    col = {}
    while len(col) < n:
        bv, bk = None, None
        for v in range(n):
            if v in col:
                continue
            k = (len({col[w] for w in adj[v] if w in col}), len(adj[v]))
            if bk is None or k > bk:
                bv, bk = v, k
        used = {col[w] for w in adj[bv] if w in col}
        c = 0
        while c in used:
            c += 1
        col[bv] = c
    return [col[v] for v in range(n)]


def chi_exact(n, E, kmax=None):
    """exact chromatic number by SAT (returns (chi, colouring))"""
    from pysat.solvers import Cadical153
    if kmax is None:
        kmax = max(dsatur(n, E)) + 2

    def cls_for(k):
        def x(v, c):
            return v * k + c + 1
        out = []
        for v in range(n):
            out.append([x(v, c) for c in range(k)])
            for c1 in range(k):
                for c2 in range(c1 + 1, k):
                    out.append([-x(v, c1), -x(v, c2)])
        for (i, j) in E:
            for c in range(k):
                out.append([-x(i, c), -x(j, c)])
        return out

    for k in range(1, kmax + 1):
        with Cadical153(bootstrap_with=cls_for(k)) as s:
            if s.solve():
                pos = set(l for l in s.get_model() if l > 0)
                col = [next(c for c in range(k) if v * k + c + 1 in pos) for v in range(n)]
                return k, col
    return None, None


def alpha_milp(n, E):
    from scipy.optimize import milp, LinearConstraint, Bounds
    if not E:
        return n
    A = np.zeros((len(E), n))
    for k, (i, j) in enumerate(E):
        A[k, i] = 1
        A[k, j] = 1
    r = milp(c=-np.ones(n), constraints=LinearConstraint(A, -np.inf, 1),
             integrality=np.ones(n), bounds=Bounds(0, 1))
    return int(round(-r.fun))


# ---------------------------------------------------------------- one experiment
def experiment(d, base_name, base, verbose=True):
    P0 = np.asarray(base, dtype=float)
    D = distances(P0)
    E0 = contact_edges(D)
    n0 = len(P0)
    chi0, _ = chi_exact(n0, E0) if n0 <= 200 else (None, None)
    report = dict(d=d, base=base_name, n0=n0, m0=len(E0), chi0=chi0, alpha0=alpha_milp(n0, E0))

    cl = cliques(n0, E0, d)
    report["n_cliques"] = len(cl)
    AP = admissible_apexes(cl, P0)[:400]
    report["n_apexes"] = len(AP)
    if AP:
        sel = greedy_compatible([a[0] for a in AP])
        P = np.vstack([P0] + [AP[i][0] for i in sel])
        D2 = distances(P)
        E2 = contact_edges(D2)
        n2 = len(P)
        chi2, _ = chi_exact(n2, E2)
        report.update(n=n2, m=len(E2), chi=chi2, alpha=alpha_milp(n2, E2), n_apex_used=len(sel))
    else:
        report.update(n=n0, m=len(E0), chi=chi0, alpha=report["alpha0"], n_apex_used=0)
    if verbose:
        print(f"d={d:2d} base={base_name:14s} n0={n0:4d} m0={len(E0):5d} chi0={str(chi0):>4s} "
              f"alpha0={report['alpha0']:3d} | cliques={len(cl):4d} apexes={len(AP):4d} -> "
              f"n={report['n']:4d} m={report['m']:5d} alpha={report['alpha']:3d} chi={report['chi']}", flush=True)
    return report


if __name__ == "__main__":
    import sys
    rows = []
    for d in range(3, 9):
        rows.append(experiment(d, "cross-polytope", cross_polytope(d)))
    for d in range(3, 9):
        rows.append(experiment(d, "demihypercube", demihypercube(d)))
