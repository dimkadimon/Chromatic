"""
Realisation of the Raiskii graph (8 vertices, 18 edges, chi = 5) in R^3 and
the test of whether it is a valid *equal-sphere packing*.

Graph (from the MathWorld notebook):  1-2 1-5 1-6 1-7 | 2-3 2-6 2-7 2-8 |
3-4 3-7 3-8 | 4-5 4-7 4-8 | 5-6 5-7 | 6-7 | 7-8.
    {1,2,6,7} and {1,5,6,7} are both K4's sharing the edge 1-6, so the
    "base" 1,2,5,6,7 is rigid: 2 and 5 are the two apexes of the tetrahedron
    on the triangle 1,6,7.
    3 and 8 are both at distance 1 from 2 and 7 and at distance 1 from each
    other, so they sit on the circle of points at distance 1 from 2 and 7,
    70.53 deg apart.
    4 is at distance 1 from 3, 5, 7, 8.
"""

import math

import numpy as np

EDGES = [(1, 2), (1, 5), (1, 6), (1, 7), (2, 3), (2, 6), (2, 7), (2, 8),
         (3, 4), (3, 7), (3, 8), (4, 5), (4, 7), (4, 8), (5, 6), (5, 7),
         (6, 7), (7, 8)]

GAMMA = 2.0 * math.asin(1.0 / math.sqrt(3.0))     # 70.5288 deg
R3 = math.sqrt(3.0) / 2.0                         # radius of the unit circle


def nonedge_pairs():
    E = set(tuple(sorted(e)) for e in EDGES)
    return [(i, j) for i in range(1, 9) for j in range(i + 1, 9)
            if (i, j) not in E]


NON_EDGES = nonedge_pairs()


def circle(centre, normal, rad):
    """(centre, normal, radius) of the circle of points at distance 1 from
    two points at distance 1 from each other"""
    return (np.asarray(centre, float), np.asarray(normal, float),
            np.sqrt(1.0 - 0.25))


def circ_point(c, n, ang, rad):
    n = n / np.linalg.norm(n)
    t = np.array([0.0, 0.0, 1.0]) if abs(n[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    e1 = np.cross(n, t); e1 /= np.linalg.norm(e1)
    e2 = np.cross(n, e1)
    return c + rad * (math.cos(ang) * e1 + math.sin(ang) * e2)


def circle_circle(c1, n1, r1, c2, n2, r2):
    """intersection of two circles in R^3 (each a point on a sphere + plane)"""
    n1 = n1 / np.linalg.norm(n1)
    n2 = n2 / np.linalg.norm(n2)
    # plane 1: (p-c1).n1 = 0 ; plane 2: (p-c2).n2 = 0
    A = np.array([n1, n2])
    b = np.array([np.dot(n1, c1), np.dot(n2, c2)])
    if abs(np.linalg.det(A @ A.T)) < 1e-16:
        return []
    p0 = A.T @ np.linalg.solve(A @ A.T, b)
    # direction of the intersection line
    d = np.cross(n1, n2)
    dn = np.linalg.norm(d)
    if dn < 1e-10:
        return []
    d = d / dn
    # find centre of the chord of circle 1 on the line
    # point on line: p0 + s d ; |p0 + s d - c1|^2 = r1^2 and (p-c1).n1 = 0
    q = p0 - np.dot(p0 - c1, n1) * n1          # projection of p0 into plane 1
    qq = q - np.dot(q - c1, n1) * n1
    # solve |q + s d - c1|^2 = r1^2
    f = q - c1
    aa = 1.0
    bb = 2 * np.dot(f, d)
    cc = np.dot(f, f) - r1 * r1
    disc = bb * bb - 4 * aa * cc
    if disc < -1e-12:
        return []
    disc = max(0.0, disc)
    out = []
    for s in ((-bb + math.sqrt(disc)) / 2, (-bb - math.sqrt(disc)) / 2):
        p = q + s * d
        if abs(np.linalg.norm(p - c2) - r2) < 1e-7:
            out.append(p)
    return out


def base(s2=1, s5=-1):
    """vertices 1,2,5,6,7 (rigid): 1,6,7 fixed, 2 and 5 the two apexes"""
    p1 = np.array([0.0, 0.0, 0.0])
    p6 = np.array([1.0, 0.0, 0.0])
    p7 = np.array([0.5, R3, 0.0])
    p2 = np.array([0.5, R3 * math.cos(s2 * GAMMA), R3 * math.sin(s2 * GAMMA)])
    p5 = np.array([0.5, R3 * math.cos(s5 * GAMMA), R3 * math.sin(s5 * GAMMA)])
    return p1, p2, p5, p6, p7


def all_realisations(s2=1, s5=-1, off8=GAMMA, nt=721):
    """enumerate the (generically isolated) unit-distance realisations"""
    p1, p2, p5, p6, p7 = base(s2, s5)
    c1, n1, r1 = circle((p2 + p7) / 2.0, p7 - p2, R3)
    c2, n2, r2 = circle((p5 + p7) / 2.0, p7 - p5, R3)
    out = []
    for t in np.linspace(0.0, 2 * math.pi, nt, endpoint=False):
        p3 = circ_point(c1, n1, t, r1)
        p8 = circ_point(c1, n1, t + off8, r1)
        c3, n3, r3 = circle((p3 + p8) / 2.0, p8 - p3, R3)
        for p4 in circle_circle(c3, n3, r3, c2, n2, r2):
            P = np.array([p1, p2, p3, p4, p5, p6, p7, p8])
            ed = np.array([np.linalg.norm(P[a - 1] - P[b - 1]) for a, b in EDGES])
            if np.abs(ed - 1.0).max() > 1e-7:
                continue
            out.append(P)
    return out


def packing_stats(P):
    ed = np.array([np.linalg.norm(P[a - 1] - P[b - 1]) for a, b in EDGES])
    nd = np.array([np.linalg.norm(P[a - 1] - P[b - 1]) for a, b in NON_EDGES])
    return float(np.abs(ed - 1.0).max()), nd
