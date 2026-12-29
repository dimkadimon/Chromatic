"""
Analytic reduction of the double-tetrahedron chain to a tiny parameter space.

For n = 3 links (anchors P0..P3, triangles T0,T1,T2) the whole configuration
is fixed by
    t1, t2  : the two turn angles of the chain (at P1 and P2)
    psi     : the dihedral angle between the two chain planes
    a0,a1,a2 : the azimuth of each equilateral triangle around its link
subject to the single closure equation |L*(u1+u2+u3)| = 1, which determines
psi from (t1,t2).  So the search space is only 5 dimensional and can be
gridded exhaustively.
"""

import math

import numpy as np

L = 2.0 * math.sqrt(2.0 / 3.0)
R = 1.0 / math.sqrt(3.0)


def equator(p, q, azimuth):
    p = np.asarray(p, float)
    q = np.asarray(q, float)
    mid = (p + q) / 2.0
    u = q - p
    u = u / np.linalg.norm(u)
    a = np.array([0.0, 0.0, 1.0]) if abs(u[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    e1 = np.cross(u, a); e1 /= np.linalg.norm(e1)
    e2 = np.cross(u, e1)
    return np.array([mid + R * (math.cos(azimuth + k * 2 * math.pi / 3) * e1 +
                                math.sin(azimuth + k * 2 * math.pi / 3) * e2)
                     for k in range(3)])


def psi_from_turns(t1, t2):
    """dihedral angle that closes the 3-link chain to endpoint distance 1"""
    c1, c2 = math.cos(t1), math.cos(t2)
    num = 1.0 / (L * L) - 3.0 - 2 * c1 - 2 * c2 - 2 * c1 * c2
    den = 2 * math.sin(t1) * math.sin(t2)
    if den == 0:
        return None
    v = num / den
    if abs(v) > 1.0:
        return None
    return math.acos(v)


def build_chain(t1, t2, psi, sign=1.0):
    u1 = np.array([1.0, 0.0, 0.0])
    u2 = np.array([math.cos(t1), math.sin(t1), 0.0])
    w = np.array([-math.sin(t1), math.cos(t1), 0.0])
    z = np.array([0.0, 0.0, 1.0])
    u3 = math.cos(t2) * u2 + math.sin(t2) * (sign * (math.cos(psi) * w + math.sin(psi) * z))
    P = [np.zeros(3), L * u1, L * u1 + L * u2, L * u1 + L * u2 + L * u3]
    return P


def points(P, azim):
    pts = [p for p in P]
    for i in range(len(P) - 1):
        pts += list(equator(P[i], P[i + 1], azim[i]))
    return np.array(pts)


def min_distance(pts):
    D = np.linalg.norm(pts[:, None, :] - pts[None, :, :], axis=-1)
    np.fill_diagonal(D, np.inf)
    return D.min()


def pairs_below(pts, thr=1.0):
    n = len(pts)
    D = np.linalg.norm(pts[:, None, :] - pts[None, :, :], axis=-1)
    iu = np.triu_indices(n, 1)
    bad = [(int(a), int(b), float(D[a, b])) for a, b in zip(iu[0], iu[1]) if D[a, b] < thr]
    return bad


def feasible_turn_range():
    lo, hi = None, None
    for d in range(90, 180):
        t = math.radians(d)
        if psi_from_turns(t, t) is not None:
            if lo is None:
                lo = d
            hi = d
    return lo, hi
