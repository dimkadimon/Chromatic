"""
Explicit constructions of unit-sphere packings in R^3.
Every constructor returns a (N,3) numpy array of CENTRES of unit spheres with
all pairwise distances >= 1 (so the packing is valid).
"""

import math
import numpy as np

TAU = 2 * math.pi


# --------------------------------------------------------------------------
# helper: orthonormal frame perpendicular to a direction
# --------------------------------------------------------------------------
def _perp_frame(u):
    u = np.asarray(u, float)
    u = u / np.linalg.norm(u)
    a = np.array([1.0, 0.0, 0.0])
    if abs(u @ a) > 0.9:
        a = np.array([0.0, 1.0, 0.0])
    e1 = np.cross(u, a)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(u, e1)
    return u, e1, e2


# --------------------------------------------------------------------------
# 1. Moser spindle (7 points) embedded in 3-space
# --------------------------------------------------------------------------
def moser_spindle_3d(psi=0.0):
    """The Moser spindle: two 'diamonds' K4-e sharing one tip O, with the two
    other tips joined by an edge.  chi = 4 in the plane; in 3-space the hinge
    of each diamond can be rotated about the O-Y axis (free parameter psi)."""
    r3 = math.sqrt(3.0)
    O = np.zeros(3)
    Y1 = np.array([r3, 0.0, 0.0])
    theta = math.acos(5.0 / 6.0)                       # |Y1-Y2| = 1
    Y2 = np.array([r3 * math.cos(theta), 0.0, r3 * math.sin(theta)])
    pts = [O, Y1, Y2]
    for (Y, ph) in ((Y1, 0.0), (Y2, psi)):
        u, e1, e2 = _perp_frame(Y)
        m = Y / 2.0
        a = m + 0.5 * (math.cos(ph) * e1 + math.sin(ph) * e2)
        b = m - 0.5 * (math.cos(ph) * e1 + math.sin(ph) * e2)
        pts += [a, b]
    return np.array(pts)


# --------------------------------------------------------------------------
# 2. "Tetrahedral reflection spindle" (9 points) -- candidate 5-chromatic
#    unit packing
# --------------------------------------------------------------------------
def _tetrahedron_gadget(apex_pair):
    """Return (D, X, A, B, C): D and X are the two opposite apexes of a
    tetrahedron A B C D (unit edges); X is the reflection of D in plane ABC.
    So |A-B|=|A-C|=|B-C|=|A-D|=...=1, |X-A|=|X-B|=|X-C|=1, |X-D| = 2*sqrt(2/3).
    """
    s = 1.0 / (2 * math.sqrt(2))
    A = s * np.array([1.0, 1.0, 1.0])
    B = s * np.array([1.0, -1.0, -1.0])
    C = s * np.array([-1.0, 1.0, -1.0])
    D = s * np.array([-1.0, -1.0, 1.0])
    c = (A + B + C) / 3.0
    X = 2 * c - D
    return D, X, A, B, C


def spindle9(phi=0.0, psi=0.0):
    """9-point configuration:

        gadget 1:  A,B,C,D1  = unit tetrahedron, X1 = reflection of D1 in ABC
        gadget 2:  A',B',C',X1 = unit tetrahedron, X2 = reflection of X1 in A'B'C'
        extra edge D1-X2  (distance 1)

    In every 4-colouring gadget 1 forces colour(X1) = colour(D1) and gadget 2
    forces colour(X2) = colour(X1) = colour(D1); but D1 and X2 are adjacent,
    contradiction.  Hence chi >= 5.

    phi   : rotation of X2 around the D1-X1 axis
    psi   : rotation of the triangle A'B'C' around the X1-X2 axis
    """
    D1, X1, A, B, C = _tetrahedron_gadget(None)

    # ---- place X2: |X2-X1| = 2*sqrt(2/3)  and  |X2-D1| = 1
    h = math.sqrt(2.0 / 3.0)
    u, e1, e2 = _perp_frame(X1 - D1)
    mid = (X1 + D1) / 2.0
    # solve on the circle of points at distance 1 from D1 and 2h from X1
    # centre = D1 + t*u  with |t| chosen from the two-sphere intersection
    t = (4 * h * h - 1.0) / (2 * (2 * h)) * 0  # placeholder, replaced below
    # |Y-D1|=1, |Y-X1|=2h ; let Y = mid + s*e + c*u
    # solve: |Y-D1|^2 = |mid + s*e + c*u - D1|^2 = (h)^2 + s^2 + (c-h)^2 ... easier: use
    # Y = D1 + n, |n| = 1, and |Y - X1| = 2h  =>  |n - (X1-D1)|^2 = 4h^2
    # 1 + 4h^2 - 2 n.(X1-D1) = 4h^2  =>  n.(X1-D1) = 1/2
    # so n = (1/2)/(2h) * u_hat + perp part with |perp| = sqrt(1 - 1/(16h^2))
    X1D1 = X1 - D1
    L = np.linalg.norm(X1D1)
    uhat = X1D1 / L
    a = 0.5 / L
    rho = math.sqrt(max(0.0, 1.0 - a * a))
    pe1, pe2 = _perp_frame(uhat)[1], _perp_frame(uhat)[2]
    X2 = D1 + a * uhat + rho * (math.cos(phi) * pe1 + math.sin(phi) * pe2)

    # ---- triangle A'B'C' : equilateral side 1 on the circle of radius 1/sqrt3
    #      centred at midpoint(X1,X2), in the plane perpendicular to X1X2
    u2, f1, f2 = _perp_frame(X2 - X1)
    m2 = (X1 + X2) / 2.0
    r = math.sqrt(1.0 / 3.0)
    tri = []
    for k in range(3):
        ang = psi + k * TAU / 3.0
        tri.append(m2 + r * (math.cos(ang) * f1 + math.sin(ang) * f2))
    A2, B2, C2 = tri
    return np.array([A, B, C, D1, X1, A2, B2, C2, X2])


# --------------------------------------------------------------------------
# 3. 13-sphere kissing configuration (12 + centre)
# --------------------------------------------------------------------------
def icosahedron_kissing():
    """12 unit spheres kissing a central unit sphere: contact graph = the
    icosahedral graph plus a universal hub."""
    t = (1.0 + math.sqrt(5.0)) / 2.0
    v = [(0, 1, t), (0, -1, t), (0, 1, -t), (0, -1, -t),
         (1, t, 0), (-1, t, 0), (1, -t, 0), (-1, -t, 0),
         (t, 0, 1), (t, 0, -1), (-t, 0, 1), (-t, 0, -1)]
    V = np.array(v, float)
    V /= np.linalg.norm(V, axis=1, keepdims=True)      # circumradius 1
    return np.vstack([np.zeros((1, 3)), V])


# --------------------------------------------------------------------------
# 4. lattice clusters
# --------------------------------------------------------------------------
def fcc_cluster(n=3):
    """D3 lattice {x+y+z even} scaled so nearest neighbour distance = 1."""
    rng = range(-(n // 2), n // 2 + 1)
    pts = [(i, j, k) for i in rng for j in rng for k in rng if (i + j + k) % 2 == 0]
    P = np.array(pts, float) / math.sqrt(2.0)
    return P


def hcp_cluster(n=3):
    """Close-packed hexagonal layers (ABAB...), nearest neighbour = 1."""
    a = 1.0
    h = math.sqrt(2.0 / 3.0)
    layers = []
    for L in range(n):
        shift = (0.0, 0.0) if L % 2 == 0 else (a / 2.0, a * math.sqrt(3) / 6.0)
        layer = []
        for i in range(-(n // 2), n // 2 + 1):
            for j in range(-(n // 2), n // 2 + 1):
                x = a * (i + j / 2.0) + shift[0]
                y = a * j * math.sqrt(3.0) / 2.0 + shift[1]
                z = L * h
                layer.append((x, y, z))
        layers += layer
    return np.array(layers, float)


def bcc_cluster(n=3):
    """Body-centred cubic, scaled so nearest neighbour = 1."""
    s = 2.0 / math.sqrt(3.0)      # cube edge so that body-centre distance = 1
    rng = range(-(n // 2), n // 2 + 1)
    pts = [(i * s, j * s, k * s) for i in rng for j in rng for k in rng]
    pts += [(i * s + s / 2, j * s + s / 2, k * s + s / 2)
            for i in rng for j in rng for k in rng]
    return np.array(pts, float)


# --------------------------------------------------------------------------
# 5. random packings
# --------------------------------------------------------------------------
def random_pack(n=40, box=6.0, seed=0, tries=200000):
    """Rejection sampling of a random packing (RSA) with min distance >= 1."""
    rng = np.random.default_rng(seed)
    pts = []
    for _ in range(tries):
        if len(pts) >= n:
            break
        p = rng.uniform(0, box, 3)
        if all(np.linalg.norm(p - q) >= 1.0 for q in pts):
            pts.append(p)
    return np.array(pts)


def random_jammed_cluster(n=60, seed=1):
    """Random cluster grown by adding spheres that touch an existing sphere
    (gives dense, high-contact packings)."""
    rng = np.random.default_rng(seed)
    pts = [np.zeros(3)]
    while len(pts) < n:
        base = pts[rng.integers(len(pts))]
        for _ in range(200):
            v = rng.normal(size=3)
            v /= np.linalg.norm(v)
            p = base + v
            if all(np.linalg.norm(p - q) >= 1.0 - 1e-9 for q in pts):
                pts.append(p)
                break
        else:
            break
    return np.array(pts)
