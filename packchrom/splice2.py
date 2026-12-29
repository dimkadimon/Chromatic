"""
THE ONE-POINT SPLICE, CORRECTLY PARAMETRISED: A TWO-PARAMETER FAMILY
=====================================================================

WHY THIS FILE EXISTS
--------------------
`../splice1.py` scanned the one-point tritetrahedral splice and concluded the
family "never yields a packing".  That conclusion was based on an INCOMPLETE
parametrisation, and this file repairs it.

The error.  In a tritetrahedral gadget the four outer vertices lie on a circle
of radius R = sqrt(3)/2 and the shared edge is the diameter through the centre
of that circle, perpendicular to it.  When the two gadgets share only the
SINGLE sphere 6, the centre m of the second gadget's outer circle only has to
satisfy

        |m - 6| = |m - 3| = R,

i.e. m lies on the CIRCLE of radius h = sqrt(R^2 - (L/2)^2) = sqrt(3)/6
around the midpoint of 6 and 3 -- a one-parameter set, not two points.
`splice1.py` froze m to the two points obtained from a single reference
vector, which explores only a ONE-PARAMETER SLICE of the real family.

The full family is therefore TWO-dimensional:

        alpha : azimuth of the arm 6->3 on the cone about the arm 6->4
                (fixed by |4-3| = 1: cos(theta0) = 13/16)
        psi   : position of m on the circle of radius h around mid(6,3)
                (equivalently: the rotation of gadget B's outer plane about
                the axis 6->3)

This file searches that full family, computes for each member the minimum
distance between two spheres that are NOT supposed to touch (the quantity
that decides whether the configuration is a packing), the extra tangencies
that the realisation creates, and the chromatic number of the realised
contact graph.

Run:  python3 -m packchrom.splice2
"""

import itertools
import json
import math

import numpy as np
from scipy.optimize import differential_evolution, minimize

from packchrom import core

# ----------------------------------------------------------------- constants
SQ2 = math.sqrt(2.0)
SQ3 = math.sqrt(3.0)
SQ23 = math.sqrt(23.0)
SQ46 = math.sqrt(46.0)

R_CIRCLE = SQ3 / 2.0
H_CENTRE = SQ3 / 6.0                 # sqrt(R^2 - (L/2)^2)
L = 2.0 * math.sqrt(2.0 / 3.0)      # two steps of the outer arc
COS_STEP = 1.0 / 3.0
SIN_STEP = 2.0 * SQ2 / 3.0
COS_3STEP = -23.0 / 27.0
SIN_3STEP = -10.0 * SQ2 / 27.0
COS_T0 = 13.0 / 16.0
SIN_T0 = math.sqrt(87.0) / 16.0

LABELS = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11]
IDX = {l: i for i, l in enumerate(LABELS)}

# gadget A, in exact radicals (this is the Nechushtan gadget
# {1,4,5,6,8,9}; every listed edge has length exactly 1)
A = np.array([
    [-0.5, -0.5, 0.0],
    [0.5, -0.5, 0.0],
    [0.0, -1.0 / 8.0 + SQ46 / 16.0, -SQ23 / 8.0 + 3.0 * SQ2 / 16.0],
    [-5.0 / 6.0, 0.0, -SQ23 / 6.0],
    [0.0, -1.0 / 8.0 - SQ46 / 16.0, -SQ23 / 8.0 - 3.0 * SQ2 / 16.0],
    [5.0 / 6.0, 0.0, -SQ23 / 6.0],
])                          # rows: 1, 4, 5, 6, 8, 9

A_EDGES = [(1, 5), (1, 6), (1, 8), (5, 6), (5, 8), (6, 8),
            (1, 4), (4, 5), (4, 8), (4, 9), (5, 9), (8, 9)]
B_EDGES = [(2, 3), (2, 7), (2, 10), (3, 7), (3, 10), (7, 10),
            (6, 2), (6, 7), (6, 10), (3, 11), (7, 11), (10, 11)]
CONTRA = (3, 4)

STRUCT = set()
for e in A_EDGES + B_EDGES + [CONTRA]:
    STRUCT.add(tuple(sorted(e)))
NONSTRUCT = [(i, j) for i, j in itertools.combinations(LABELS, 2)
             if tuple(sorted((i, j))) not in STRUCT]


def structural_pairs():
    return STRUCT


# ------------------------------------------------------------------ geometry
def frame(v):
    """unit vector perpendicular to v (v is a unit vector)."""
    tmp = np.array([1.0, 0.0, 0.0])
    if abs(v @ tmp) > 0.9:
        tmp = np.array([0.0, 1.0, 0.0])
    e = np.cross(v, tmp)
    return e / np.linalg.norm(e)


def gadget_b(pc, p6, psi):
    """Given the third outer vertex pc of gadget B and the shared point p6,
    return (b, d, p7, p10) for the rigid tritetrahedral gadget whose outer
    path is p6 - b - pc - d.

    The centre m of the outer circle satisfies |m-p6| = |m-pc| = R and is
    therefore NOT determined by (p6, pc): it ranges over the circle of radius
    H_CENTRE about mid(p6,pc).  `psi` is the angle of m on that circle.
    """
    axis = (pc - p6) / np.linalg.norm(pc - p6)
    # the reference vector W_HAT is never parallel to the axis (the angle
    # between them is theta0), so this frame varies smoothly with alpha
    e1 = np.cross(axis, W_HAT)
    e1 = e1 / np.linalg.norm(e1)
    e2 = np.cross(axis, e1)
    mid = (p6 + pc) / 2.0
    m = mid + H_CENTRE * (math.cos(psi) * e1 + math.sin(psi) * e2)
    u = (p6 - m) / R_CIRCLE
    nvec = np.cross(p6 - m, pc - m)
    nvec = nvec / np.linalg.norm(nvec)
    v = np.cross(nvec, u)
    wu = (pc - m) / R_CIRCLE
    ang = math.atan2(wu @ v, wu @ u)
    s = 1.0 if ang > 0 else -1.0
    b = m + R_CIRCLE * (COS_STEP * u + s * SIN_STEP * v)
    d = m + R_CIRCLE * (COS_3STEP * u + s * SIN_3STEP * v)
    p7 = m + nvec / 2.0
    p10 = m - nvec / 2.0
    return b, d, p7, p10


P6 = A[3].copy()
P4 = A[1].copy()
W_HAT = (P4 - P6) / np.linalg.norm(P4 - P6)
E1 = frame(W_HAT)
E2 = np.cross(W_HAT, E1)


def point3(alpha):
    """the third outer vertex 3 of gadget B, on the cone about the arm 6->4"""
    w = (COS_T0 * W_HAT
         + SIN_T0 * (math.cos(alpha) * E1 + math.sin(alpha) * E2))
    return P6 + L * w


def assemble(alpha, psi):
    pts = np.zeros((11, 3))
    pts[IDX[1]] = A[0]
    pts[IDX[4]] = A[1]
    pts[IDX[5]] = A[2]
    pts[IDX[6]] = A[3]
    pts[IDX[8]] = A[4]
    pts[IDX[9]] = A[5]
    pc = point3(alpha)
    b, d, p7, p10 = gadget_b(pc, P6, psi)
    pts[IDX[2]] = b
    pts[IDX[3]] = pc
    pts[IDX[7]] = p7
    pts[IDX[10]] = p10
    pts[IDX[11]] = d
    return pts


def min_nonstructural(pts):
    best = 9.0
    worst = None
    for i, j in NONSTRUCT:
        dd = float(np.linalg.norm(pts[IDX[i]] - pts[IDX[j]]))
        if dd < best:
            best = dd
            worst = (i, j)
    return best, worst


def contacts(pts, tol=1e-7):
    """the contact graph of the realisation (all pairs at distance 1)"""
    adj = [[] for _ in LABELS]
    edges = []
    for i, j in itertools.combinations(LABELS, 2):
        dd = float(np.linalg.norm(pts[IDX[i]] - pts[IDX[j]]))
        if abs(dd - 1.0) < tol:
            adj[IDX[i]].append(IDX[j])
            adj[IDX[j]].append(IDX[i])
            edges.append((i, j))
    return adj, edges


def objective(x):
    """maximise the minimum non-structural distance"""
    alpha, psi = x[0] % (2 * math.pi), x[1] % (2 * math.pi)
    pts = assemble(alpha, psi)
    return -min_nonstructural(pts)[0]


def main():
    print("=" * 74)
    print("THE ONE-POINT SPLICE -- THE FULL TWO-PARAMETER FAMILY")
    print("=" * 74)
    print("  alpha : azimuth of the arm 6->3 on the cone (cos theta0 = 13/16)")
    print("  psi   : position of gadget B's outer-circle centre on the circle")
    print("          of radius sqrt(3)/6 about mid(6,3)")

    # ---------------------------------------------------------- coarse grid
    NA, NP = 240, 120
    best = None
    hist = []
    for ia in range(NA):
        alpha = 2 * math.pi * ia / NA
        for ip in range(NP):
            psi = 2 * math.pi * ip / NP
            pts = assemble(alpha, psi)
            mn, worst = min_nonstructural(pts)
            if best is None or mn > best[0]:
                best = (mn, alpha, psi, worst, pts.copy())
    print("\n  coarse grid %d x %d : best minimum non-structural distance "
          "= %.9f" % (NA, NP, best[0]))
    print("    at alpha = %.6f, psi = %.6f, worst pair %s"
          % (best[1], best[2], best[3]))

    # ------------------------------------------------------- global refine
    res = differential_evolution(objective, [(0, 2 * math.pi), (0, 2 * math.pi)],
                                 tol=1e-12, maxiter=400, popsize=40,
                                 seed=7, polish=True)
    alpha, psi = res.x[0] % (2 * math.pi), res.x[1] % (2 * math.pi)
    pts = assemble(alpha, psi)
    mn, worst = min_nonstructural(pts)
    print("\n  differential evolution : alpha = %.9f, psi = %.9f" % (alpha, psi))
    print("    minimum non-structural distance = %.12f  (worst pair %s)"
          % (mn, worst))
    if mn > best[0]:
        best = (mn, alpha, psi, worst, pts.copy())
    print("  BEST OVERALL: %.12f" % best[0])

    # ------------------------------------------------------- contact analysis
    mn, alpha, psi, worst, pts = best
    adj, edges = contacts(pts)
    extra = [e for e in edges if tuple(sorted(e)) not in STRUCT]
    chi, lb, _ = core.chromatic_number(adj, upper_known=7)
    print("\n  realised contact graph: %d contacts (of which %d extra), "
          "chi = %s" % (len(edges), len(extra), chi))
    if extra:
        print("    extra tangencies:", extra)
    print("  VALID PACKING: %s" % (mn >= 1.0))
    print("  6-CHROMATIC MARBLE GRAPH: %s"
          % (mn >= 1.0 and chi == 6))

    with open("/home/user/results/splice2.json", "w") as fh:
        json.dump(dict(best_min_nonstructural=mn, alpha=alpha, psi=psi,
                       worst_pair=list(worst), chi=chi,
                       n_contacts=len(edges),
                       extra_contacts=[list(e) for e in extra],
                       valid=bool(mn >= 1.0),
                       coordinates=[[float(x) for x in row] for row in pts],
                       labels=LABELS,
                       edges=[list(e) for e in edges]), fh, indent=1)
    print("  results/splice2.json")


if __name__ == "__main__":
    main()
