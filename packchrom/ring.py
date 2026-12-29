"""
Ring of double tetrahedra: a search for a 5-chromatic unit-sphere packing.

Structure (21 spheres).  Five "double tetrahedra" are arranged in a closed ring.
A double tetrahedron = two regular tetrahedra glued on a common face; the two
apexes of that face are then forced to carry the same colour in every
4-colouring of the contact graph.

    gadget i has anchors X_{i-1}, X_i (distance L = 2*sqrt(2/3)) and a face
    F_i = {three spheres tangent to both anchors};  the two K4's
    {X_{i-1}} u F_i  and  {X_i} u F_i  force  X_{i-1} == X_i.

    gadget 1 additionally has a second apex A (tangent to F_1), so
    A == X_1 == X_2 == ... == X_5.

If A is tangent to one of the anchors (say X_3) the packing is 5-chromatic:
the whole class {A, X_1..X_5} would have to be one colour, yet A and X_3
touch.

The five anchors form a closed pentagon of side L, A hangs off X_1 at distance
L, and the tangency A-X_3 closes the colour argument.
"""

import math
import numpy as np

L = 2.0 * math.sqrt(2.0 / 3.0)
R = 1.0 / math.sqrt(3.0)


def faces_of(anchor_pair, azimuths):
    """three points at distance 1 from both anchors (a circle of radius 1/sqrt3)."""
    p, q = anchor_pair
    mid = (p + q) / 2.0
    u = q - p
    u = u / np.linalg.norm(u)
    a = np.array([0.0, 0.0, 1.0]) if abs(u[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    e1 = np.cross(u, a); e1 /= np.linalg.norm(e1)
    e2 = np.cross(u, e1)
    out = []
    for az in azimuths:
        for k in range(3):
            ang = az + k * 2 * math.pi / 3
            out.append(mid + R * (math.cos(ang) * e1 + math.sin(ang) * e2))
    return out


def softmin(d, k=60.0):
    d = np.asarray(d)
    m = d.min()
    return -(m - np.log(np.sum(np.exp(-k * (d - m)))) / k)


def build(x):
    """x = [X1..X5 (15), A (3)] -> point list"""
    X = x[:15].reshape(5, 3)
    A = x[15:18]
    pts = []
    pts += list(X)
    pts.append(A)
    # faces: gadget 1 = (A, X1); gadgets 2..5 = (X_{i-1}, X_i)
    for i in range(5):
        if i == 0:
            pair = (A, X[0])
        else:
            pair = (X[i - 1], X[i])
        pts += faces_of(pair, [0.0])[0:3]
    return np.array(pts), X, A


def constraints(x):
    X = x[:15].reshape(5, 3)
    A = x[15:18]
    c = []
    for i in range(5):
        j = (i + 1) % 5
        c.append(np.linalg.norm(X[i] - X[j]) - L)     # ring sides
    c.append(np.linalg.norm(A - X[0]) - L)             # A hangs off X1
    c.append(np.linalg.norm(A - X[2]) - 1.0)           # the closing tangency
    return np.array(c)


def objective(x):
    """minimise: violations + penalty for distances below 1"""
    pts, X, A = build(x)
    n = len(pts)
    D = np.linalg.norm(pts[:, None, :] - pts[None, :, :], axis=-1)
    iu = np.triu_indices(n, 1)
    d = D[iu]
    viol = 1e4 * np.sum(np.abs(constraints(x)) ** 2)
    short = np.sum(np.maximum(0.0, 1.0 - d) ** 2)
    return viol + 1e3 * short + softmin(d)


def initial_regular_pentagon():
    ang = np.linspace(0, 2 * np.pi, 5, endpoint=False) + math.pi / 2
    Rr = L / (2 * math.sin(math.pi / 5))
    X = np.array([[Rr * math.cos(a), Rr * math.sin(a), 0.0] for a in ang])
    # A at distance L from X1 and distance 1 from X3: solve numerically on the sphere
    d = X[2] - X[0]
    dd = np.linalg.norm(d)
    a_ = (dd * dd + 1.0 - L * L) / (2 * dd)
    foot = X[0] + a_ * d / dd
    rho2 = 1.0 - a_ * a_
    if rho2 < 0:
        A = X[0] + np.array([0, 0, L])
    else:
        u = d / dd
        e1 = np.cross(u, np.array([0.0, 0.0, 1.0]))
        if np.linalg.norm(e1) < 1e-9:
            e1 = np.array([1.0, 0.0, 0.0])
        e1 /= np.linalg.norm(e1)
        e2 = np.cross(u, e1)
        A = foot + math.sqrt(rho2) * (math.cos(1.0) * e1 + math.sin(1.0) * e2)
    return np.concatenate([X.ravel(), A])
