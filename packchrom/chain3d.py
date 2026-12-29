"""
Analytic (and exact) parametrisation of the 3-link double-tetrahedron chain.

Anchors P0..P3, |P_{i-1}P_i| = L = 2*sqrt(2/3) for i = 1,2,3, and the
closing chord |P0 P3| = 1.  The chain is described by the two turn angles
t1, t2 (at P1 and P2) and the dihedral angle psi between the two link planes;
the closing chord determines cos(psi) explicitly:

    |u1+u2+u3|^2 = 3 + 2(cos t1 + cos t2 + cos t1 cos t2
                            + sin t1 sin t2 cos psi) = 1/L^2 .

Each link additionally carries the azimuth of its equilateral triangle of
spheres, so the whole configuration is 5-dimensional (t1, t2, a0, a1, a2) and
every constraint is satisfied by construction.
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


def cos_psi(t1, t2):
    num = 1.0 / (L * L) - 3.0 - 2 * math.cos(t1) - 2 * math.cos(t2) \
        - 2 * math.cos(t1) * math.cos(t2)
    den = 2 * math.sin(t1) * math.sin(t2)
    if den == 0:
        return None
    v = num / den
    return v if -1.0 <= v <= 1.0 else None


def build(t1, t2, psi, sign, azim):
    u1 = np.array([1.0, 0.0, 0.0])
    u2 = np.array([math.cos(t1), math.sin(t1), 0.0])
    w = np.array([-math.sin(t1), math.cos(t1), 0.0])
    z = np.array([0.0, 0.0, 1.0])
    u3 = math.cos(t2) * u2 + math.sin(t2) * sign * (math.cos(psi) * w + math.sin(psi) * z)
    P = [np.zeros(3), L * u1, L * u1 + L * u2, L * u1 + L * u2 + L * u3]
    pts = [p for p in P]
    for i in range(3):
        pts += list(equator(P[i], P[i + 1], azim[i]))
    return np.array(pts), P


def objective(params):
    """params = [t1, t2, a0, a1, a2]; returns -(min pairwise distance)"""
    t1, t2, a0, a1, a2 = params
    c = cos_psi(t1, t2)
    if c is None:
        return 10.0
    psi = math.acos(c)
    best = None
    for sign in (1.0, -1.0):
        pts, P = build(t1, t2, psi, sign, (a0, a1, a2))
        D = np.linalg.norm(pts[:, None, :] - pts[None, :, :], axis=-1)
        np.fill_diagonal(D, np.inf)
        m = D.min()
        if best is None or m > best:
            best = m
    return -best


def exact(params):
    t1, t2, a0, a1, a2 = params
    c = cos_psi(t1, t2)
    psi = math.acos(c)
    out = []
    for sign in (1.0, -1.0):
        pts, P = build(t1, t2, psi, sign, (a0, a1, a2))
        out.append((pts, P))
    return out
