"""
Explore structured marble configurations built from unit tetrahedra and their
"face apexes".

Basic facts used:
  * a unit tetrahedron {q1,q2,q3,q4} (all pairwise distances 1) is a K4;
  * the points at distance 1 from three vertices of a unit triangle are
    exactly the two "face apexes" (distance 2*sqrt(2/3) apart);
  * no point can be at distance 1 from all four vertices of a unit
    tetrahedron (the only equidistant point is the circumcentre, at distance
    sqrt(3/8) < 1).

For every candidate configuration we compute the contact graph, its exact
chromatic number, and whether all pairwise distances are >= 1.
"""

import itertools
import math

import numpy as np

from packchrom import core


def tet_vertices():
    a = 1.0 / (2 * math.sqrt(2))
    return np.array([
        [a, a, a],
        [a, -a, -a],
        [-a, a, -a],
        [-a, -a, a],
    ])


def face_apexes(Q, face, sign):
    """the two points at distance 1 from the three vertices of `face`."""
    p = Q[list(face)]
    c = p.mean(axis=0)
    n = np.cross(p[1] - p[0], p[2] - p[0])
    n = n / np.linalg.norm(n)
    h = math.sqrt(1.0 - 1.0 / 3.0)
    return c + sign * h * n


def report(P, name, chi=True):
    D = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=-1)
    np.fill_diagonal(D, np.inf)
    dmin = float(D.min())
    adj, info = core.contact_graph(P, tol=1e-7)
    line = "%-34s n=%2d contacts=%3d min_d=%.6f" % (name, len(P), info["n_edges"], dmin)
    if chi:
        c, lb, _ = core.chromatic_number(adj, upper_known=6)
        line += "  chi=%s" % c
    line += "  PACKING=%s" % (dmin >= 1 - 1e-9)
    print(line)
    return adj, dmin


def config_tet_apexes():
    Q = tet_vertices()
    pts = [Q[i] for i in range(4)]
    names = ["q%d" % i for i in range(4)]
    for f in itertools.combinations(range(4), 3):
        for s in (1, -1):
            pts.append(face_apexes(Q, f, s))
            names.append("apex%s%s" % ("".join(map(str, f)), "+" if s > 0 else "-"))
    return np.array(pts), names


def config_outward_apexes():
    Q = tet_vertices()
    pts = [Q[i] for i in range(4)]
    for f in itertools.combinations(range(4), 3):
        # outward direction = away from the centroid
        p = Q[list(f)]
        c = p.mean(axis=0)
        n = np.cross(p[1] - p[0], p[2] - p[0])
        n = n / np.linalg.norm(n)
        if np.dot(n, c) < 0:
            n = -n
        h = math.sqrt(1.0 - 1.0 / 3.0)
        pts.append(c + h * n)
    return np.array(pts), None


def main():
    print("=== structural configurations ===")
    P, names = config_tet_apexes()
    adj, dmin = report(P, "tetrahedron + 8 face apexes")
    # pairwise distances
    D = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=-1)
    iu = np.triu_indices(len(P), 1)
    print("   smallest distances:")
    for v, i, j in sorted(zip(D[iu], iu[0], iu[1]))[:12]:
        print("      %.6f  %s %s" % (v, names[i], names[j]))

    P2, _ = config_outward_apexes()
    report(P2, "tetrahedron + 4 outward apexes")

    print()
    print("=== chain gadget (5 links) ===")
    d = np.load("/home/user/results/chain5_best.npz")
    from packchrom.chainN import assemble
    P3 = assemble(d["X"], d["az"])
    report(P3, "chain5_best")

    print()
    print("=== the 9-point 3-link chain, optimised ===")
    optimise_3link()


def optimise_3link():
    """3 anchors X0,X1,X2 with |X0X1|=|X1X2|=L and |X0X2|=1; base triangles
    T0 (over X0X1) and T1 (over X1X2).  Free: torsion + 2 azimuths."""
    from scipy.optimize import minimize
    L = 2 * math.sqrt(2 / 3)

    def build(p):
        tau, a0, a1 = p
        # X0 at origin, X1 = (L,0,0)
        X0 = np.zeros(3)
        X1 = np.array([L, 0.0, 0.0])
        # X2 at distance L from X1 and distance 1 from X0
        # place X2 = X1 + L*(cos th * (cos tau, sin tau, 0) ... ) solve numerically
        # |X2| = 1, |X2 - X1| = L  ->  X2 on intersection of spheres
        # angle at X1 between X0 and X2: cos = (L^2 + 1 - L^2)/(2 L *1)?? use law of cosines in triangle X0 X1 X2:
        # |X0X1| = L, |X0X2| = 1, |X1X2| = L  ->  cos(angle at X1) = (L^2 + L^2 - 1)/(2 L^2)
        ca = (2 * L * L - 1) / (2 * L * L)
        sa = math.sqrt(max(0.0, 1 - ca * ca))
        d = np.array([math.cos(tau), math.sin(tau), 0.0])
        e = np.array([0.0, 0.0, 1.0])
        X2 = X1 + L * (sa * d + ca * e)
        X = np.array([X0, X1, X2])
        az = np.array([a0, a1])
        from packchrom.chainN import base_triangle
        pts = list(X)
        pts += list(base_triangle(X[0], X[1], a0))
        pts += list(base_triangle(X[1], X[2], a1))
        return np.array(pts)

    def neg(p):
        P = build(p)
        D = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=-1)
        np.fill_diagonal(D, np.inf)
        return -float(D.min())

    rng = np.random.default_rng(0)
    best = None
    for _ in range(200):
        p0 = np.array([rng.uniform(0, 2 * math.pi), rng.uniform(0, 2 * math.pi),
                       rng.uniform(0, 2 * math.pi)])
        r = minimize(neg, p0, method="Nelder-Mead",
                     options=dict(maxiter=4000, xatol=1e-12, fatol=1e-14))
        if best is None or -r.fun > best[0]:
            best = (-r.fun, r.x)
    print("   best min distance = %.9f  params %s" % (best[0], np.round(best[1], 6)))
    P = build(best[1])
    report(P, "3-link chain (optimised)")


if __name__ == "__main__":
    main()
