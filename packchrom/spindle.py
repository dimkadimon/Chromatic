"""
Moser-Raiskii spindle (Larman-Rogers, Lemma 1 & 2) in E^3.

Lemma 1 (spindle formation).  Let C be a configuration of M points on an
(n-1)-sphere of radius r in E^n with critical distance d and critical number D.
Assume r <= sqrt(4/3) d.  Then there is a configuration S ("the spindle on C")
of M^2 + 2DM - D^2 points in E^{n+1} with critical distance d and critical
number DM.

Construction (as printed in Larman-Rogers 1972):
  * pi_1, pi_2 : hyperplanes at distances sqrt(d^2-r^2) and sqrt(4d^2-5r^2)
    from the origin O.
  * C_1, C_2   : copies of C on the (n-1)-spheres of radius r in pi_1, pi_2
    centred at the feet of the perpendiculars from O.
  * x*         : reflection of O in pi_1  (so |x*-O| = 2 sqrt(d^2-r^2) and
    |x* - c| = d for every c in C_1).
  * x_1..x_M   : the points of C_2 (all at distance 2 sqrt(d^2-r^2) from O).
  * Omega_i    : any orthogonal transformation carrying x* onto x_i.
  * S          = { O (repeated D(M-D) times) } + { each point of C_2 repeated D
    times } + { Omega_i C_1 : i = 1..M }.

Lemma 2: the n vertices of a regular simplex of dimension n-1 with edge 1 form
a configuration with critical distance 1 and critical number 1, lying on an
(n-2)-sphere of radius sqrt((n-1)/2n).  Applying Lemma 1 gives the
Moser-Raiskii spindle: n^2+2n-1 points in E^n, critical distance 1, critical
number n.

For n = 3 that is 14 points (13 distinct positions) with critical number 3, so
every 4 of them contain a pair at distance 1: the unit-distance graph has
alpha <= 3 and hence chromatic number >= 5.
"""

import math
import numpy as np

TAU = 2 * math.pi


# ---------------------------------------------------------------- rotations
def rot_axis(v, angle):
    """Rotation matrix about the line spanned by v (through the origin)."""
    v = np.asarray(v, float)
    v = v / np.linalg.norm(v)
    K = np.array([[0.0, -v[2], v[1]],
                  [v[2], 0.0, -v[0]],
                  [-v[1], v[0], 0.0]])
    return np.eye(3) + math.sin(angle) * K + (1 - math.cos(angle)) * (K @ K)


def carry(v, w, twist=0.0):
    """Orthogonal Q with Q v = w; `twist` rotates about the axis w."""
    v = np.asarray(v, float)
    w = np.asarray(w, float)
    nv, nw = np.linalg.norm(v), np.linalg.norm(w)
    v, w = v / nv, w / nw
    axis = np.cross(v, w)
    if np.linalg.norm(axis) < 1e-12:
        Q = np.eye(3) if np.dot(v, w) > 0 else -np.eye(3)
    else:
        axis /= np.linalg.norm(axis)
        ang = math.acos(max(-1.0, min(1.0, np.dot(v, w))))
        Q = rot_axis(axis, ang)
    return rot_axis(w, twist) @ Q


# ------------------------------------------------------------- the spindle
def moser_raiskii_3d(twists=(0.0, 0.0, 0.0), plane_angle=0.0, spin1=0.0,
                     spin2=0.0):
    """The 3-dimensional Moser-Raiskii spindle.

    twists      : the three free rotation angles of Omega_1, Omega_2, Omega_3
    plane_angle : angle between the normals of pi_1 and pi_2
    spin1/spin2 : rotation of C_1 inside pi_1 and of C_2 inside pi_2
    """
    d, M, D = 1.0, 3, 1
    r = math.sqrt((M - 1) / (2.0 * M))          # circumradius of unit triangle
    h1 = math.sqrt(d * d - r * r)              # = sqrt(2/3)
    h2 = math.sqrt(4 * d * d - 5 * r * r)      # = sqrt(7/3)

    # ---- C_1 : unit equilateral triangle in the plane z = h1
    C1 = []
    for k in range(3):
        a = spin1 + k * TAU / 3
        C1.append(np.array([r * math.cos(a), r * math.sin(a), h1]))
    C1 = np.array(C1)

    # ---- pi_2 : plane at distance h2 whose normal makes angle `plane_angle`
    #      with the z axis
    n2 = np.array([math.sin(plane_angle), 0.0, math.cos(plane_angle)])
    foot2 = h2 * n2
    e1 = np.array([0.0, 1.0, 0.0])
    e2 = np.cross(n2, e1)
    C2 = []
    for k in range(3):
        a = spin2 + k * TAU / 3
        C2.append(foot2 + r * (math.cos(a) * e1 + math.sin(a) * e2))
    C2 = np.array(C2)

    # ---- x* = reflection of O in pi_1
    xstar = np.array([0.0, 0.0, 2 * h1])

    # ---- S
    pts = []
    for _ in range(D * (M - D)):                # O repeated D(M-D) times
        pts.append(np.zeros(3))
    for p in C2:                               # each point of C_2 repeated D times
        for _ in range(D):
            pts.append(p.copy())
    for i, x in enumerate(C2):
        Om = carry(xstar, x, twist=twists[i])
        for c in C1:
            pts.append(Om @ c)
    return np.array(pts)
