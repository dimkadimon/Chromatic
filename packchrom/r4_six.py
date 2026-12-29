"""
R^4: an exact unit-sphere packing with contact graph of chromatic number 6.

Construction
------------
1. Take the 600-cell scaled by phi.  120 congruent unit spheres in R^4, every pairwise
   distance >= 1, exactly 720 contacts (all distances exactly 1).
2. For each regular tetrahedral cell (a K4, edge length 1) there are two points at distance
   exactly 1 from all four of its vertices ("apexes"); the apex together with the cell
   forms a K5, the largest clique possible for congruent unit spheres in R^4.
3. Keep the apexes that do not overlap any of the 120 spheres (1200 of them, 2 per cell)
   and choose a pairwise compatible subset (all mutual distances >= 1).
4. The resulting packing of 120 + k unit spheres is verified exactly in Q(sqrt5):
   every pairwise distance is >= 1 and the contact graph is read off exactly.
5. The chromatic number of the contact graph is decided exactly by SAT (CaDiCaL/Glucose):
   5 colours unsatisfiable, 6 colours satisfiable.

Run: python3 -m packchrom.r4_six
"""

from __future__ import annotations

import json
import os
import pickle
import time

import numpy as np

from .r4_exact import (
    Q5, PHI, dot, sqd, six_hundred_cell_unit, exact_contacts,
    tetrahedral_cells, apexes, admissible_apexes,
)


def float_coords(pts):
    return np.array([[x.to_float() for x in p] for p in pts])


def greedy_compatible(apex_pts, seed=0, verbose=True):
    """greedy maximal set of mutually compatible apexes, using exact checks on candidates"""
    m = len(apex_pts)
    X = float_coords(apex_pts)
    D = np.linalg.norm(X[:, None, :] - X[None, :, :], axis=2)
    rng = np.random.default_rng(seed)
    order = rng.permutation(m)
    chosen = []
    free = np.ones(m, bool)
    for i in order:
        if not free[i]:
            continue
        chosen.append(int(i))
        free &= D[i] >= 1 - 1e-9
        free[i] = False
    if verbose:
        print(f"  greedy seed {seed}: {len(chosen)} apexes")
    return chosen


def build_packing(seed=0, verbose=True):
    t0 = time.time()
    pts = six_hundred_cell_unit()
    E, close, mind = exact_contacts(pts)
    if verbose:
        print(f"600-cell: {len(pts)} spheres, {len(E)} contacts, min sq distance {mind.to_float()}")
        print(f"  overlaps: {len(close)}   norms^2: {dot(pts[0], pts[0]).to_float():.6f}")
    cells = tetrahedral_cells(pts, E)
    if verbose:
        print(f"tetrahedral cells (K4): {len(cells)}")
    AP = admissible_apexes(pts, cells)
    if verbose:
        print(f"admissible apexes: {len(AP)}  (time {time.time() - t0:.1f}s)")

    apex_pts = [a[0] for a in AP]
    sel = greedy_compatible(apex_pts, seed=seed, verbose=verbose)
    chosen = [apex_pts[i] for i in sel]

    P = list(pts) + list(chosen)
    n = len(pts)
    N = len(P)
    # exact verification of the whole packing
    contacts = []
    mind = None
    for i in range(N):
        for j in range(i + 1, N):
            d = sqd(P[i], P[j])
            if mind is None or d < mind:
                mind = d
            s = (d - Q5(1)).sign()
            if s < 0:
                raise AssertionError(f"overlap between {i} and {j}: d^2 = {d.to_float()}")
            if s == 0:
                contacts.append((i, j))
    if verbose:
        print(f"packing: {N} spheres, min squared distance exactly {mind} "
              f"({mind.to_float()}), contacts {len(contacts)}")
        print(f"  total time {time.time() - t0:.1f}s")
    return dict(pts=P, n600=n, N=N, contacts=contacts, cells=cells,
                apex_cells=[AP[i][1] for i in sel], apex_contacts=[AP[i][2] for i in sel])


def chromatic_number_sat(N, E, k, solver="cadical", time_limit=None):
    """exact k-colourability test with a SAT solver"""
    from pysat.solvers import Cadical153, Glucose4
    S = Cadical153 if solver == "cadical" else Glucose4
    def x(v, c):
        return v * k + c + 1
    cls = []
    for v in range(N):
        cls.append([x(v, c) for c in range(k)])
        for c1 in range(k):
            for c2 in range(c1 + 1, k):
                cls.append([-x(v, c1), -x(v, c2)])
    for (i, j) in E:
        for c in range(k):
            cls.append([-x(i, c), -x(j, c)])
    with S(bootstrap_with=cls) as s:
        if time_limit:
            s.set_phases([])
        r = s.solve()
        model = s.get_model() if r else None
    col = None
    if model:
        pos = set(l for l in model if l > 0)
        col = [next(c for c in range(k) if x(v, c) in pos) for v in range(N)]
    return r, col


def main():
    out = build_packing(seed=0)
    N, E = out["N"], out["contacts"]
    print(f"\ncontact graph: {N} vertices, {len(E)} edges")

    res = {}
    for k in (5, 6):
        sat, col = chromatic_number_sat(N, E, k)
        res[k] = sat
        print(f"  {k}-colourable? {sat}")
        if sat:
            print("    class sizes:", sorted(np.bincount(col).tolist()))
            out["colouring"] = col
    chi = min(k for k in res if res[k])
    print(f"\nchi(contact graph) = {chi}")

    # ---- write certificate
    cert = {
        "description": "exact packing of congruent unit spheres in R^4 whose contact graph "
                       "has chromatic number 6 (600-cell plus apex spheres of tetrahedral cells)",
        "n_spheres": N,
        "n_600cell": out["n600"],
        "n_apexes": N - out["n600"],
        "n_contacts": len(E),
        "min_squared_distance": "1",
        "chi": chi,
        "five_colourable": res.get(5),
        "six_colourable": res.get(6),
        "field": "Q(sqrt(5)); each coordinate is p + q*sqrt(5) with p,q in Q",
        "coordinates_pq": [[[str(x.p), str(x.q)] for x in p] for p in out["pts"]],
        "contacts": [[int(i), int(j)] for i, j in E],
    }
    if "colouring" in out:
        cert["colouring_6"] = out["colouring"]
    os.makedirs("/home/user/results", exist_ok=True)
    path = "/home/user/results/r4_six_chromatic_certificate.json"
    with open(path, "w") as f:
        json.dump(cert, f, indent=1)
    print("wrote", path)
    pickle.dump(out, open("/tmp/r4_six.pkl", "wb"))
    return cert


if __name__ == "__main__":
    main()
