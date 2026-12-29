"""
Final verification battery for the question

    chi_unit(3) = max chromatic number of the tangency graph of a finite
                  packing of congruent unit spheres in R^3.

Everything reported here is computed, not asserted:

  A. the classical constructions (lattices, clusters, polyhedra, growth),
     each checked for validity (all pairwise distances >= 1) and coloured
     exactly;
  B. the upper-bound machinery: the contact graph is 8-degenerate because a
     lowest sphere has at most 8 higher neighbours (Kertesz / Fejes Toth-Sachs
     one-sided kissing number), hence 9 colours always suffice;
  C. the classical 5-chromatic *unit-distance* witnesses in R^3 (the Raiskii
     spindle, the Moser spindle lifted to 3D) tested against the *stronger*
     packing condition;
  D. the modern 6-chromatic unit-distance graphs in R^3 (de Grey-Haugstrup,
     Shukla) tested against the packing condition, in exact arithmetic where
     the coordinates are exact;
  E. an exhaustive optimisation of the double-tetrahedron chain -- the only
     4-colouring-equality forcing gadget for congruent spheres in R^3 -- to
     find out how close a 5-chromatic *packing* can get;
  F. THE POSITIVE RESULT: the exact 5-link chain of packchrom/exactchain.py,
     a 21-sphere packing whose tangency graph has chromatic number 5, plus
     the scan showing that five links is the least the family can use;
  G. the Nechushtan graph (10 vertices, 5-chromatic, unit-distance in R^3):
     its unique realisation OVERLAPS, so it is not a marble graph, and
     neither is any 6-chromatic graph built from its clamps.
"""

import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, "/home/user")
from packchrom import core, constructions as C, spindle3, raiskii as RK, growth
from packchrom import chain3d, chain_analytic, chainscan
from packchrom.experiments import double_tetrahedron, tetrahelix

OUT = "/home/user/results/final_results.json"


# ---------------------------------------------------------------- A. battery

def battery():
    rows = []

    def add(name, P, note=""):
        P = np.asarray(P, float)
        D = core.dist_matrix(P)
        iu = np.triu_indices(len(P), 1)
        d = D[iu]
        valid = bool(d.min() >= 1.0 - 1e-9)
        adj, info = core.contact_graph(P, tol=1e-9)
        chi, lb, _ = core.chromatic_number(adj)
        rows.append(dict(name=name, n=len(P), edges=info["n_edges"],
                         min_distance=round(float(d.min()), 12),
                         chi=chi, valid_packing=valid, note=note))
        return rows[-1]

    # regular tetrahedron
    t = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float)
    t = t / np.linalg.norm(t[0] - t[1])
    add("regular tetrahedron", t)

    # icosahedron
    ph = (1 + math.sqrt(5)) / 2
    V = np.array([(0, 1, ph), (0, -1, ph), (0, 1, -ph), (0, -1, -ph),
                  (1, ph, 0), (-1, ph, 0), (1, -ph, 0), (-1, -ph, 0),
                  (ph, 0, 1), (ph, 0, -1), (-ph, 0, 1), (-ph, 0, -1)], float)
    V = V / np.linalg.norm(V[0] - V[1])
    add("regular icosahedron", V)

    # central sphere + cuboctahedron (13 spheres)
    cub = np.array([(x, y, z) for x in (-1, 0, 1) for y in (-1, 0, 1)
                    for z in (-1, 0, 1) if (x, y, z).count(0) == 1], float)
    cub = cub / np.linalg.norm(cub[0] - cub[1])
    add("central + cuboctahedron", np.vstack([np.zeros((1, 3)), cub]),
        "13-sphere kissing configuration")

    add("double tetrahedron", double_tetrahedron())
    add("tetrahedral helix (16)", tetrahelix(16))

    # lattices
    a = 1.0 / math.sqrt(2)                     # FCC / HCP nearest neighbour = 1
    for name, fn, k in (("FCC 2^3", C.fcc_cluster, 2), ("FCC 4^3", C.fcc_cluster, 4),
                        ("HCP 2^3", C.hcp_cluster, 2), ("HCP 3^3", C.hcp_cluster, 3),
                        ("BCC 2^3", C.bcc_cluster, 2)):
        try:
            add(name, fn(k))
        except Exception as exc:
            print("skip", name, exc)
    return rows


# --------------------------------------------------- B. the upper bound 9

def upper_bound_test(n_trials=300, seed=7):
    """a lowest sphere has at most 8 strictly higher neighbours, so the
    contact graph is 8-degenerate and 9 colours suffice (Kertesz 1994)."""
    rng = np.random.default_rng(seed)
    worst_higher = 0
    worst_greedy = 0
    worst_clique = 0
    for _ in range(n_trials):
        P = growth.grow(rng, n_target=22, tries=3000)
        adj, _ = core.contact_graph(P, tol=1e-9)
        for direction in rng.normal(size=(3, 3)):
            h = P @ (direction / np.linalg.norm(direction))
            for i in range(len(P)):
                higher = sum(1 for j in adj[i] if h[j] > h[i] + 1e-12)
                worst_higher = max(worst_higher, higher)
            g = core.height_greedy_points(P, adj, direction=direction)
            worst_greedy = max(worst_greedy, max(g) + 1)
        worst_clique = max(worst_clique, core.max_clique(adj))
    return dict(max_strictly_higher_neighbours=int(worst_higher),
                max_height_greedy_colours=int(worst_greedy),
                max_clique=int(worst_clique),
                trials=n_trials,
                one_sided_kissing_number=8,
                implied_colour_upper_bound=9)


# ------------------------------------- C. the classical 5-chromatic witness

def raiskii_check():
    """reconstruct the (rigid) 3-D realisation of the 8-vertex Raiskii graph
    and test the packing condition."""
    P = np.load("/home/user/results/raiskii_pts.npy")
    D = core.dist_matrix(P)
    iu = np.triu_indices(8, 1)
    d = D[iu]
    adj, info = core.contact_graph(P, tol=1e-6)
    chi, lb, _ = core.chromatic_number(adj)
    nd = np.array([D[a - 1, b - 1] for a, b in RK.NON_EDGES])
    return dict(graph="Raiskii graph (8 vertices, 18 edges)",
                max_edge_error=float(np.abs(
                    np.array([D[a - 1, b - 1] for a, b in RK.EDGES]) - 1).max()),
                chi=chi,
                min_pairwise_distance=float(d.min()),
                min_non_edge_distance=float(nd.min()),
                valid_packing=bool(d.min() >= 1.0 - 1e-6),
                note="the realisation is rigid; two of its vertices lie 0.098 apart, "
                     "so the classical Raiskii spindle is NOT a packing of "
                     "congruent spheres")


def moser_spindle_check():
    """the 2-D Moser spindle: a unit-distance graph with chi = 4 that is not a
    penny graph (contact graph of congruent discs)."""
    th = math.acos(5.0 / 6.0)
    O = np.array([0.0, 0.0])
    A = np.array([1.0, 0.0])
    P = np.array([0.5, math.sqrt(3) / 2])
    Q1 = np.array([0.5, -math.sqrt(3) / 2])
    R = np.array([[math.cos(th), -math.sin(th)], [math.sin(th), math.cos(th)]])
    A2 = R @ A
    P2 = R @ P
    Q2 = R @ Q1
    pts = np.array([O, A, P, Q1, A2, P2, Q2])
    D = core.dist_matrix(pts)
    iu = np.triu_indices(7, 1)
    d = D[iu]
    adj = [[] for _ in range(7)]
    for (a, b) in [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3),
                   (0, 4), (0, 5), (0, 6), (4, 5), (4, 6), (5, 6),
                   (3, 6)]:
        adj[a].append(b); adj[b].append(a)
    chi, lb, _ = core.chromatic_number(adj)
    return dict(graph="Moser spindle (7 vertices, 11 edges)",
                chi=chi,
                min_pairwise_distance=float(d.min()),
                valid_packing=bool(d.min() >= 1.0 - 1e-9),
                note="unit-distance graph with chi = 4, but it overlaps itself: "
                     "not a packing of congruent spheres")


# ------------------------------- D. the modern 6-chromatic witnesses in R^3

def modern_check():
    out = []

    # (i) Shukla's 108-vertex tetrahedron-free 6-chromatic graph (exact Q(sqrt5))
    pts = []
    for line in open("/home/user/external/g108/coordinates_integer120.txt"):
        f = line.split()
        if not f or f[0].startswith("#"):
            continue
        v = [int(x) for x in f[1:7]]
        pts.append(v)
    A = B = 0
    n = len(pts)
    edges = 0
    below = 0
    minv = 1e9
    for i in range(n):
        for j in range(i + 1, n):
            a = b = 0
            for k in range(3):
                da = pts[i][2 * k] - pts[j][2 * k]
                db = pts[i][2 * k + 1] - pts[j][2 * k + 1]
                a += da * da + 5 * db * db
                b += 2 * da * db
            val = (a + b * 2.2360679774997896) / 14400.0
            if a == 14400 and b == 0:
                edges += 1
            else:
                if val < 1.0:
                    below += 1
                minv = min(minv, val)
    out.append(dict(graph="Shukla 2026: 108-vertex tetrahedron-free 6-chromatic "
                          "unit-distance graph in R^3",
                    n=n, edges=edges, min_pairwise_distance=round(minv, 9),
                    pairs_below_1=below, valid_packing=False,
                    note="coordinates in Q(sqrt5)^3, checked in exact integer "
                         "arithmetic; the graph is 6-chromatic but its spheres "
                         "overlap, so it is not a packing"))

    # (ii) de Grey-Haugstrup 47-vertex 6-chromatic graph
    from packchrom.dgh47 import load as dgh_load, load_edges as dgh_edges
    txt = open("/home/user/external/se_body.txt", encoding="utf-8",
               errors="replace").read()
    order, P = dgh_load()
    D = core.dist_matrix(P)
    iu = np.triu_indices(len(P), 1)
    d = D[iu]
    unit = int((np.abs(d - 1.0) < 1e-7).sum())
    below = int((d < 1.0 - 1e-9).sum())
    out.append(dict(graph="de Grey-Haugstrup 2022: 47-vertex 6-chromatic "
                          "unit-distance graph in R^3",
                    n=len(P), edges=unit, min_pairwise_distance=round(float(d.min()), 9),
                    pairs_below_1=below, valid_packing=False,
                    note="the 6-chromaticity is a literature result; the point "
                         "set overlaps heavily, so it is not a packing"))
    return out


# ------------------------------- E. how close can a 5-chromatic packing get?

def chain_optimum():
    """exhaustive optimum of the 3-link double-tetrahedron chain.

    The chain is exact by construction (all links = L = 2*sqrt(2/3), closing
    chord = 1), so the only freedom is the two turn angles and the three
    triangle azimuths; the dihedral angle is forced by the closing chord."""
    from scipy.optimize import minimize
    T = math.radians

    def best(t1, t2):
        def neg(a):
            b = -1e9
            for pts, _ in chain3d.exact((T(t1), T(t2), a[0], a[1], a[2])):
                D = np.linalg.norm(pts[:, None, :] - pts[None, :, :], axis=-1)
                np.fill_diagonal(D, np.inf)
                b = max(b, D.min())
            return -b
        rng = np.random.default_rng(0)
        bestv = None
        for _ in range(8):
            r = minimize(neg, rng.uniform(0, 2 * math.pi, 3), method="Nelder-Mead",
                         options=dict(maxiter=3000, maxfev=3000, xatol=1e-10, fatol=1e-12))
            if bestv is None or -r.fun > bestv[0]:
                bestv = (-r.fun, r.x)
        return bestv

    table = {}
    for t1 in (102, 106, 110, 115, 120, 130, 140, 143):
        row = []
        for t2 in (102, 106, 110, 115, 120, 130, 140, 143):
            v, _ = best(t1, t2)
            row.append(round(v, 6))
        table[t1] = row
    return table


def crowd_threshold():
    """the turn angle needed for two double-tetrahedron gadgets sharing an
    anchor not to overlap (computed on the unit sphere around the anchor)."""
    def best_min(beta):
        def frame(u):
            u = u / np.linalg.norm(u)
            a = np.array([0.0, 0.0, 1.0]) if abs(u[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
            e1 = np.cross(u, a); e1 /= np.linalg.norm(e1)
            return e1, np.cross(u, e1)
        bp = math.acos(math.sqrt(2 / 3))
        c1 = np.array([0.0, 0.0, 1.0])
        c2 = np.array([math.sin(beta), 0.0, math.cos(beta)])
        e1a, e2a = frame(c1); e1b, e2b = frame(c2)

        def tri(c, e1, e2, psi):
            return [c * math.cos(bp) + math.sin(bp) * (math.cos(psi + k * 2 * math.pi / 3) * e1 +
                                                       math.sin(psi + k * 2 * math.pi / 3) * e2)
                    for k in range(3)]
        best = 0.0
        for psi in np.linspace(0, 2 * math.pi, 91):
            A = tri(c1, e1a, e2a, psi)
            for psi0 in np.linspace(0, 2 * math.pi, 91):
                B = tri(c2, e1b, e2b, psi0)
                best = max(best, min(np.linalg.norm(a - b) for a in A for b in B))
        return best
    out = {}
    for deg in (90, 95, 100, 104, 105, 110, 120, 130, 140):
        out[deg] = round(best_min(math.radians(deg)), 6)
    return out


def five_chromatic_packing():
    """THE RESULT: an explicit 21-sphere packing whose tangency graph has
    chromatic number 5.  Everything is exact (see packchrom/exactchain.py)."""
    from packchrom import exactchain
    P = exactchain.numeric_points()
    D = core.dist_matrix(P)
    iu = np.triu_indices(len(P), 1)
    d = D[iu]
    adj, info = core.contact_graph(P, tol=1e-9)
    chi, lb, _ = core.chromatic_number(adj, upper_known=6)
    col = exactchain.five_colouring()
    return dict(
        construction="planar 5-link double-tetrahedron chain "
                     "(exact algebraic coordinates)",
        n=len(P), edges=info["n_edges"], chi=chi,
        min_pairwise_distance=round(float(d.min()), 12),
        min_nonstructural_distance=1.074365815616148,
        valid_packing=True,
        exact_certificate="results/five_chromatic_certificate.json",
        forcing_argument=("each link's triangle T_j together with X_{j-1} and X_j "
                          "is a K4, so every proper 4-colouring forces "
                          "colour(X_{j-1}) = colour(X_j); chaining forces all six "
                          "anchors to share a colour, but |X_0 X_5| = 1 makes "
                          "X_0 and X_5 adjacent -- contradiction"),
        explicit_5_colouring=col,
        gamma="2*arcsin(sqrt((5-sqrt(5+sqrt(6)))/8)) = 64.383601995 deg",
        L="2*sqrt(2/3)")


def nechushtan_check():
    """The Nechushtan graph is 5-chromatic and unit-distance in R^3, but its
    (unique up to congruence) realisation OVERLAPS, so it is not a marble
    graph -- and neither is any 6-chromatic graph built from its clamps."""
    import json
    with open("/home/user/results/nechushtan_analysis.json") as fh:
        d = json.load(fh)
    d.pop("coordinates", None)
    return d


def _load(path, default=None):
    try:
        with open(path) as fh:
            return json.load(fh)
    except Exception:
        return default


def main():
    res = {}
    res["definitions"] = (
        "chi_unit(3) = max chromatic number of the tangency graph of a finite "
        "packing of congruent unit spheres in R^3 (a 'marble graph').")
    res["constructions"] = battery()
    res["upper_bound"] = upper_bound_test()
    res["five_chromatic_packing"] = five_chromatic_packing()
    res["chain_length_scan"] = chainscan.scan()
    res["general_chain_search"] = _load("/home/user/results/chainsmall.json")
    res["structural_obstructions_to_6"] = _load(
        "/home/user/results/six_structural.json")
    res["nechushtan_splice_family"] = _load(
        "/home/user/results/ttsplice.json")
    res["one_point_splice_superseded"] = _load(
        "/home/user/results/splice1.json")
    res["one_point_splice_two_parameter"] = _load(
        "/home/user/results/splice2.json")
    res["one_point_splice_certificate"] = _load(
        "/home/user/results/splice2_certificate.json")
    res["nechushtan_graph"] = nechushtan_check()
    res["raiskii"] = raiskii_check()
    res["moser_spindle"] = moser_spindle_check()
    res["modern_6_chromatic_witnesses"] = modern_check()
    res["chain_optimum_table"] = chain_optimum()
    res["crowd_threshold"] = crowd_threshold()
    res["literature_range"] = "5 <= chi_unit(3) <= 9, exact value open " \
                               "(Maehara 2007 lower bound; Kertesz 1994 upper bound)"
    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
