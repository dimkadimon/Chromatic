"""
Moser-Raiskii style "double tetrahedron chain" in R^3 -- exact parametrisation.

Forcing gadget (the double tetrahedron):
    a triangle T = {t1,t2,t3} of three mutually tangent unit spheres plus two
    apices P_{i-1}, P_i, each tangent to all of T.  Because T is a triangle
    (three different colours) and both apices are adjacent to all of T, in
    every 4-colouring the two apices must carry the SAME colour.

    Geometrically: the set of points at distance 1 from all three vertices of
    a unit equilateral triangle is exactly two points (the two apexes of the
    tetrahedron on that triangle), at distance L := 2*sqrt(2/3) from each
    other.  A gadget is therefore rigid: |P_{i-1} P_i| = L.

Chain:
    anchors P_0 = A, P_1, ..., P_n with |P_{i-1} P_i| = L (one gadget per
    link) and a closing chord |P_0 P_n| = 1.
    The gadgets force P_0 = P_1 = ... = P_n, but P_0 and P_n are tangent, so
    the contact graph is NOT 4-colourable: chi >= 5.

Parametrisation (exact -- no constraint can be violated):
    the chain is a sequence of unit link directions u_1..u_n with
    |L*(u_1+...+u_n)| = 1.
    u_1..u_{n-1} are given by spherical angles (so |u_i| = 1 automatically);
    u_n is then forced: writing w = L*sum_{i<n} u_i, the condition
    |w + L u_n| = 1 cuts the unit sphere by a plane, a circle, so u_n is a
    one-parameter family.
    Each link additionally carries a free azimuth for its equilateral
    triangle of spheres.
"""

import math

import numpy as np

L = 2.0 * math.sqrt(2.0 / 3.0)          # distance between the two apices
R = 1.0 / math.sqrt(3.0)                # radius of the apex circle


# --------------------------------------------------------------------------
# geometry
# --------------------------------------------------------------------------

def equator(p, q, azimuth):
    """the 3 spheres tangent to both p and q (equilateral triangle, side 1)"""
    p = np.asarray(p, float)
    q = np.asarray(q, float)
    mid = (p + q) / 2.0
    u = q - p
    u = u / np.linalg.norm(u)
    a = np.array([0.0, 0.0, 1.0]) if abs(u[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    e1 = np.cross(u, a); e1 /= np.linalg.norm(e1)
    e2 = np.cross(u, e1)
    out = []
    for k in range(3):
        ang = azimuth + k * 2 * math.pi / 3
        out.append(mid + R * (math.cos(ang) * e1 + math.sin(ang) * e2))
    return out


def dir_from_angles(theta, phi):
    """unit vector from spherical angles (polar theta, azimuth phi)"""
    return np.array([math.sin(theta) * math.cos(phi),
                     math.sin(theta) * math.sin(phi),
                     math.cos(theta)])


def last_direction(u_free, alpha):
    """unit direction u_n completing the chain so that |L*sum u_i| = 1"""
    w = L * np.sum(np.asarray(u_free, float), axis=0)
    nw = np.linalg.norm(w)
    if nw < 1e-9:
        return None
    c = (1.0 - nw * nw - L * L) / (2.0 * L)
    if abs(c) > nw:
        return None                        # no such direction exists
    h = math.sqrt(max(0.0, 1.0 - (c / nw) ** 2))
    wn = w / nw
    a = np.array([0.0, 0.0, 1.0]) if abs(wn[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    e1 = np.cross(wn, a); e1 /= np.linalg.norm(e1)
    e2 = np.cross(wn, e1)
    return (c / nw) * wn + h * (math.cos(alpha) * e1 + math.sin(alpha) * e2)


# --------------------------------------------------------------------------
# parameters -> configuration
# --------------------------------------------------------------------------
#
# layout of the parameter vector (length 3n-1):
#   u_1 .. u_{n-1} : 2 angles each          -> 2(n-1)
#   alpha          : closing direction      -> 1
#   azimuths       : one per link (n)       -> n

def unpack(params, n):
    u_free = []
    for i in range(n - 1):
        th = params[2 * i]
        ph = params[2 * i + 1]
        u_free.append(dir_from_angles(th, ph))
    alpha = params[2 * (n - 1)]
    azim = params[2 * (n - 1) + 1: 2 * (n - 1) + 1 + n]
    return u_free, alpha, azim


def chain_from_params(params, n):
    u_free, alpha, azim = unpack(params, n)
    u_last = last_direction(u_free, alpha)
    if u_last is None:
        return None, None
    P = [np.zeros(3)]
    for i in range(n - 1):
        P.append(P[-1] + L * u_free[i])
    P.append(P[-1] + L * u_last)
    return P, azim


def all_points(P, azim):
    pts = [p for p in P]
    for i in range(len(P) - 1):
        pts += equator(P[i], P[i + 1], azim[i])
    return np.array(pts)


def min_distance(pts):
    D = np.linalg.norm(pts[:, None, :] - pts[None, :, :], axis=-1)
    np.fill_diagonal(D, np.inf)
    return D.min()


def params_to_points(params, n):
    P, azim = chain_from_params(params, n)
    if P is None:
        return None, None
    return all_points(P, azim), P


# --------------------------------------------------------------------------
# helpers for the optimiser / verification
# --------------------------------------------------------------------------

def structure_ok(P, azim, tol=1e-9):
    """check that the gadget geometry is exact"""
    if P is None:
        return False
    for i in range(len(P) - 1):
        if abs(np.linalg.norm(P[i + 1] - P[i]) - L) > tol:
            return False
        for t in equator(P[i], P[i + 1], azim[i]):
            if abs(np.linalg.norm(t - P[i]) - 1.0) > tol:
                return False
            if abs(np.linalg.norm(t - P[i + 1]) - 1.0) > tol:
                return False
    return abs(np.linalg.norm(P[-1] - P[0]) - 1.0) <= tol


def random_params(rng, n):
    p = []
    for _ in range(n - 1):
        p.append(float(rng.uniform(0.05, math.pi - 0.05)))
        p.append(float(rng.uniform(0, 2 * math.pi)))
    p.append(float(rng.uniform(0, 2 * math.pi)))
    p.extend([float(a) for a in rng.uniform(0, 2 * math.pi, size=n)])
    return np.array(p, dtype=float)


def zfold_params(n, theta_deg):
    """
    symmetric 'Z' chain: u_1 and u_{n-1} mirror in the x-axis, the interior
    links along +x.  Only well defined for small n; used as a seed.
    """
    raise NotImplementedError
