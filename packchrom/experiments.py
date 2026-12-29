"""
Final experiment driver:
  (1) construction battery  - chromatic number of the contact graph of many
      explicit unit-sphere packings in R^3;
  (2) upper-bound stress test - the "order by height" colouring (which proves
      chi <= 9 for every finite unit-ball packing) and the one-sided kissing
      number bound (at most 8 neighbours strictly above a given sphere).
"""

import json
import math
import os
import time

import numpy as np

from . import core, constructions as C, spindle as SP
from .growth import grow

RESULTS = os.path.join(os.path.dirname(__file__), "..", "results")


# ---------------------------------------------------------------- helpers
def analyse(name, P, exact=True, note=""):
    P = np.asarray(P, float)
    adj, info = core.contact_graph(P)
    degs, maxdeg = core.height_degeneracy(P, adj)
    col = core.height_greedy_points(P, adj)
    chi = lb = None
    if exact and len(P) <= 30:
        chi, lb, _ = core.chromatic_number(adj)
    rec = dict(name=name, n=len(P), edges=info["n_edges"],
               min_distance=round(info["min_distance"], 6),
               chi=chi, clique_lower_bound=lb,
               height_greedy_colours=len(set(col)),
               max_higher_neighbours=int(maxdeg),
               is_packing=bool(info["is_packing"]), note=note)
    print("%-40s n=%4d edges=%5d  min_d=%7.4f  chi=%-4s (clique lb %-4s) "
          "greedy=%d  maxHigher=%2d  packing=%s"
          % (name, rec["n"], rec["edges"], rec["min_distance"], rec["chi"],
             rec["clique_lower_bound"], rec["height_greedy_colours"],
             rec["max_higher_neighbours"], rec["is_packing"]))
    return rec


def double_tetrahedron():
    """K4 + the four face-reflections: 8 spheres, 18 contacts, valid packing."""
    s = 1.0 / (2 * math.sqrt(2))
    A = s * np.array([1., 1., 1.]); B = s * np.array([1., -1., -1.])
    C = s * np.array([-1., 1., -1.]); D = s * np.array([-1., -1., 1.])

    def apex(opp, p, q, r):
        cen = (p + q + r) / 3.0
        n = np.cross(q - p, r - p); n /= np.linalg.norm(n)
        return 2 * cen - opp

    X = apex(D, A, B, C); Y = apex(C, A, B, D)
    Z = apex(B, A, C, D); W = apex(A, B, C, D)
    return np.array([A, B, C, D, X, Y, Z, W])


def tetrahelix(n=16):
    """Boerdijk-Coxeter helix: p_i at distance 1 from p_{i-1},p_{i-2},p_{i-3}."""
    def reflect(p, A, B, C):
        nn = np.cross(B - A, C - A); nn /= np.linalg.norm(nn)
        cen = (A + B + C) / 3.0
        return p - 2 * np.dot(p - cen, nn) * nn
    s = 1.0 / (2 * math.sqrt(2))
    p = [s * np.array([1, 1, 1]), s * np.array([1, -1, -1]),
         s * np.array([-1, 1, -1]), s * np.array([-1, -1, 1])]
    for i in range(4, n):
        p.append(reflect(p[i - 4], p[i - 3], p[i - 2], p[i - 1]))
    return np.array(p)


def moser_spindle_2d():
    r3 = math.sqrt(3.0)
    O = np.zeros(2); Y1 = np.array([r3, 0.0])
    th = math.acos(5.0 / 6.0)
    Y2 = np.array([r3 * math.cos(th), r3 * math.sin(th)])
    pts = [O, Y1, Y2]
    for Y in (Y1, Y2):
        u = Y / np.linalg.norm(Y)
        a = np.array([-u[1], u[0]])
        pts += [Y / 2 + 0.5 * a, Y / 2 - 0.5 * a]
    return np.c_[np.array(pts), np.zeros(len(pts))]


# ---------------------------------------------------------------- battery
def battery():
    out = []
    print("--- A. classical / symmetric packings -------------------------------")
    t = (1 + math.sqrt(5)) / 2
    V = np.array([(0, 1, t), (0, -1, t), (0, 1, -t), (0, -1, -t), (1, t, 0), (-1, t, 0),
                  (1, -t, 0), (-1, -t, 0), (t, 0, 1), (t, 0, -1), (-t, 0, 1), (-t, 0, -1)], float)
    V = V / np.linalg.norm(V, axis=1, keepdims=True)
    V = V / np.linalg.norm(V[0] - V[1])                     # edge = 1
    out.append(analyse("icosahedron (edge 1)", V, note="12 spheres"))
    cub = np.array([(x, y, z) for x in (-1, 0, 1) for y in (-1, 0, 1) for z in (-1, 0, 1)
                    if (x, y, z).count(0) == 1], float)
    cub = cub / np.linalg.norm(cub[0] - cub[1])              # edge = 1, radius 1
    out.append(analyse("13-sphere kissing cluster", np.vstack([np.zeros((1, 3)), cub]),
                        note="cuboctahedron + centre"))
    out.append(analyse("tetrahedron K4", np.array([[0, 0, 0], [1, 0, 0], [.5, math.sqrt(3) / 2, 0],
                                                     [.5, math.sqrt(3) / 6, math.sqrt(2 / 3)]])))
    out.append(analyse("double tetrahedron (K4+4 apexes)", double_tetrahedron(),
                        note="8 spheres, 18 contacts"))
    out.append(analyse("tetrahelix (BC helix)", tetrahelix(16),
                        note="chain of tetrahedra"))
    out.append(analyse("FCC 2x2x2", C.fcc_cluster(2)))
    out.append(analyse("FCC 4x4x4", C.fcc_cluster(4), exact=False))
    out.append(analyse("HCP 3x3x3", C.hcp_cluster(3), exact=False))
    out.append(analyse("BCC 2x2x2", C.bcc_cluster(2), exact=False))

    print("--- B. the classical 4-chromatic unit-distance graphs ---------------")
    out.append(analyse("Moser spindle (2D)", moser_spindle_2d(),
                        note="chi=4 but NOT a packing: min distance 1/sqrt(3)"))
    best = None
    for psi in np.linspace(0, 2 * math.pi, 361):
        P = C.moser_spindle_3d(psi)
        d = core.dist_matrix(P)[np.triu_indices(7, 1)]
        if best is None or d.min() > best[0]:
            best = (d.min(), psi)
    print("    3-D Moser spindle: best min distance over the twist = %.6f (need >= 1)" % best[0])
    out.append(analyse("Moser spindle (3D, best twist)", C.moser_spindle_3d(best[1]),
                        note="min distance %.4f" % best[0]))
    P = SP.moser_raiskii_3d()
    adj, info = core.contact_graph(P)
    chi, lb, _ = core.chromatic_number(adj)
    print("    Moser-Raiskii spindle (14 points): chi=%s, min distance=%.4f, packing=%s"
          % (chi, info["min_distance"], info["is_packing"]))
    out.append(dict(name="Moser-Raiskii spindle (3D)", n=len(P), edges=info["n_edges"],
                    min_distance=round(info["min_distance"], 6), chi=chi, clique_lower_bound=lb,
                    height_greedy_colours=None, max_higher_neighbours=None,
                    is_packing=bool(info["is_packing"]),
                    note="5-chromatic unit-DISTANCE graph; not a packing"))

    print("--- C. random dense packings ---------------------------------------")
    rng = np.random.default_rng(0)
    best_chi = 0
    for s in range(12):
        P = grow(rng, n_target=20)
        adj, info = core.contact_graph(P)
        if not info["is_packing"]:
            continue
        chi, lb, _ = core.chromatic_number(adj)
        best_chi = max(best_chi, chi or 0)
        if s < 4:
            out.append(analyse("random grown packing #%d" % s, P))
    print("    best chi over 12 random grown packings: %d" % best_chi)
    return out


# ------------------------------------------------- upper bound stress test
def upper_bound_test(n_trials=300, n_points=40):
    rng = np.random.default_rng(12345)
    worst_deg = 0
    worst_greedy = 0
    worst_clique = 0
    for t in range(n_trials):
        P = grow(rng, n_target=n_points)
        adj, info = core.contact_graph(P)
        if not info["is_packing"]:
            continue
        for _ in range(3):
            d = rng.normal(size=3)
            degs, md = core.height_degeneracy(P, adj, direction=d)
            worst_deg = max(worst_deg, md)
        col = core.height_greedy_points(P, adj, direction=rng.normal(size=3))
        worst_greedy = max(worst_greedy, len(set(col)))
        worst_clique = max(worst_clique, core.max_clique(adj))
    print("    %d random packings, random directions:" % n_trials)
    print("      max number of strictly-higher neighbours of a sphere : %d  (Kertesz: <= 8)" % worst_deg)
    print("      colours used by the height-ordered greedy            : %d  (bound: <= 9)" % worst_greedy)
    print("      largest clique in a contact graph                      : %d  (bound: <= 4)" % worst_clique)
    return dict(worst_higher_neighbours=worst_deg, worst_height_greedy=worst_greedy,
                worst_clique=worst_clique, trials=n_trials)


def main():
    os.makedirs(RESULTS, exist_ok=True)
    t0 = time.time()
    print("=" * 100)
    print("CHROMATIC NUMBER OF CONTACT GRAPHS OF UNIT-SPHERE PACKINGS IN R^3")
    print("=" * 100)
    res = battery()
    print()
    print("--- D. stress test of the upper-bound machinery ---------------------")
    ub = upper_bound_test()
    res.append(dict(name="upper-bound stress test", **ub))
    out = os.path.join(RESULTS, "results.json")
    json.dump(res, open(out, "w"), indent=1)
    print()
    print("wrote %s   (%.1f s)" % (out, time.time() - t0))


if __name__ == "__main__":
    main()
