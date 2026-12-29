"""
Optimisation of the "tetrahedral chain" that would give a 5-chromatic
unit-sphere packing.

Structure (11 spheres).  In every 4-colouring a regular tetrahedron of four
mutually tangent spheres uses all four colours, so the sphere erected on one of
its faces is forced to take the colour of the dropped sphere:

    T1 = {X1, A, B, C}  (K4)  with X1 the apex over face ABC   =>  X1 == A
    T2 = {X1, P, Q, R}  (K4)  with X2 the apex over face PQR   =>  X2 == X1
    T3 = {X2, S, T, U}  (K4)  with X3 the apex over face STU   =>  X3 == X2

so A == X1 == X2 == X3.  If in addition A and X3 are tangent, the packing is
5-chromatic.  Each apex sits at distance 2*sqrt(2/3) = 1.63299 from the
"anchor" vertex of its K4, and the three face spheres of a K4 lie on the
circle of radius 1/sqrt(3) around the midpoint of the anchor-apex segment.

We optimise the 5 free angles (directions of the two chain axes and the
azimuths of the three faces) so that *all* pairwise distances are >= 1 while
|A - X3| = 1.
"""

import math
import numpy as np

L = 2.0 * math.sqrt(2.0 / 3.0)      # 1.63299... apex-to-anchor distance
BETA = math.acos(math.sqrt(2.0 / 3.0))   # 35.264 deg polar angle of a face
R = 1.0 / math.sqrt(3.0)            # radius of the face circle


def _frame(u):
    u = np.asarray(u, float)
    u = u / np.linalg.norm(u)
    a = np.array([0.0, 0.0, 1.0]) if abs(u[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    e1 = np.cross(u, a); e1 /= np.linalg.norm(e1)
    e2 = np.cross(u, e1)
    return u, e1, e2


def _face(mid, axis, azim):
    """Three points at distance 1 from both ends of the segment [0,axis*L]."""
    u, e1, e2 = _frame(axis)
    c = mid
    return [c + R * (math.cos(azim + k * 2 * math.pi / 3) * e1 +
                     math.sin(azim + k * 2 * math.pi / 3) * e2)
            for k in range(3)]


def build(params):
    alpha, phi1, phi2, psi, phi3 = params
    X1 = np.zeros(3)
    cA = np.array([0.0, 0.0, 1.0])
    # axis of the first chain segment (X1 -> A)
    c2 = np.array([math.sin(alpha), 0.0, math.cos(alpha)])
    # X3 : distance L from X2 and distance 1 from A  ->  circle of solutions
    A = L * cA
    X2 = L * c2
    d = X2 - A
    dd = np.linalg.norm(d)
    # |X3 - X2| = L , |X3 - A| = 1  ->  X3 lies on a circle
    a_ = (dd * dd + 1.0 - L * L) / (2 * dd)      # A -> foot, along A->X2
    foot = A + a_ * d / dd
    rho2 = 1.0 - a_ * a_                         # radius of that circle
    if rho2 <= 0:
        return None
    rho = math.sqrt(rho2)
    u, e1, e2 = _frame(d)
    X3 = foot + rho * (math.cos(psi) * e1 + math.sin(psi) * e2)

    ABC = _face(A / 2.0, cA, phi1)
    PQR = _face(X2 / 2.0, c2, phi2)
    c3 = (X3 - X2)
    STU = _face((X2 + X3) / 2.0, c3, phi3)
    return np.array([X1, A, ABC[0], ABC[1], ABC[2], X2,
                     PQR[0], PQR[1], PQR[2], X3,
                     STU[0], STU[1], STU[2]])


def min_distance(P):
    n = len(P)
    D = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=-1)
    iu = np.triu_indices(n, 1)
    return float(D[iu].min())


def objective(params):
    P = build(params)
    if P is None:
        return 10.0
    return -min_distance(P)
