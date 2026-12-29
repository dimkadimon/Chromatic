"""
A candidate 5-chromatic MARBLE graph in R^3.

Idea (the 3-D analogue of the Moser spindle, but using the only 4-colouring
equality gadget that congruent spheres allow).

Forcing gadget.   A double tetrahedron: a triangle T = {a,b,c} of three
mutually tangent spheres together with the two tetrahedral apexes X, Y, each
tangent to all of T.  Since T is a K_3 it uses three colours, and both X and
Y are adjacent to all three, so in ANY proper 4-colouring X and Y get the
same (fourth) colour.

Assembly.         Take two double tetrahedra that SHARE one apex:
      gadget 1:  base {a,b,c}, apexes X, Y
      gadget 2:  base {d,e,f}, apexes X, Y'
Then gadget 1 forces colour(X) = colour(Y) and gadget 2 forces
colour(X) = colour(Y'), hence colour(Y) = colour(Y').  If Y and Y' are also
tangent (distance 1) we have a contradiction, i.e. the graph is not
4-colourable: chi >= 5.

Geometry.         Put X at the origin.  The six points a,b,c,d,e,f all lie on
the unit sphere around X, and {a,b,c} and {d,e,f} are equilateral triangles
of side 1 (chord 1 = 60 degrees).  The other apex over {a,b,c} is the
reflection Y of the origin in the plane of {a,b,c}; likewise Y'.  Writing
g1, g2 for the centroid directions of the two triangles,

        Y  = 2*sqrt(2/3) * g1 ,     Y' = 2*sqrt(2/3) * g2 ,

and |Y - Y'| = 1 fixes the angle between g1 and g2.  What is left is the
relative rotation of the two triangles -- a 3-parameter family which this
module searches exhaustively.
"""

import itertools
import math

import numpy as np

PSEUDO = math.acos(math.sqrt(2.0 / 3.0))      # polar angle of a triangle vertex
HGT = math.sqrt(2.0 / 3.0)                    # tetrahedron height
ALPHA0 = 2.0 * math.asin(1.0 / (4.0 * HGT))   # angle(g1, g2) forced by |Y-Y'|=1


def frame(g):
    """orthonormal basis e1,e2 perpendicular to the unit vector g."""
    g = g / np.linalg.norm(g)
    a = np.array([0.0, 0.0, 1.0]) if abs(g[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    e1 = np.cross(g, a)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(g, e1)
    return e1, e2


def tri(g, phase):
    """the three points of an equilateral (side 1) triangle on the unit
    sphere, with centroid direction g and azimuthal offset `phase`."""
    e1, e2 = frame(g)
    out = []
    for k in range(3):
        th = phase + 2 * math.pi * k / 3
        out.append(math.cos(PSEUDO) * g
                   + math.sin(PSEUDO) * (math.cos(th) * e1 + math.sin(th) * e2))
    return out


def build(phase1, beta, phase2, alpha0=ALPHA0):
    """returns the 9 points  X,a,b,c,d,e,f,Y,Y'."""
    g1 = np.array([0.0, 0.0, 1.0])
    g2 = np.array([math.sin(alpha0) * math.cos(beta),
                   math.sin(alpha0) * math.sin(beta),
                   math.cos(alpha0)])
    a, b, c = tri(g1, phase1)
    d, e, f = tri(g2, phase2)
    X = np.zeros(3)
    Y = 2 * HGT * g1
    Yp = 2 * HGT * g2
    return np.array([X, a, b, c, d, e, f, Y, Yp])


def edges():
    """the 16 edges of the intended graph (indices into `build` output)."""
    E = []
    # base triangles
    E += [(1, 2), (2, 3), (3, 1)]
    E += [(4, 5), (5, 6), (6, 4)]
    # X to every base vertex
    E += [(0, 1), (0, 2), (0, 3), (0, 4), (0, 5), (0, 6)]
    # Y to a,b,c ; Y' to d,e,f
    E += [(7, 1), (7, 2), (7, 3)]
    E += [(8, 4), (8, 5), (8, 6)]
    # the closing edge
    E += [(7, 8)]
    return E


def analyse(P, tol=1e-7):
    D = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=-1)
    n = len(P)
    iu = np.triu_indices(n, 1)
    d = D[iu]
    # forced edges must be at distance 1
    err = max(abs(D[u, v] - 1.0) for u, v in edges())
    # non-edges (pairs that are not forced tangencies) must be >= 1
    forced = {tuple(sorted(e)) for e in edges()}
    bad = []
    for i, j in zip(*iu):
        if (i, j) in forced:
            continue
        if D[i, j] < 1.0 - 1e-9:
            bad.append((i, j, float(D[i, j])))
    return float(d.min()), float(err), bad, D


def brute(n=48):
    """coarse exhaustive grid over the three free parameters."""
    best = None
    for p1 in np.linspace(0, 2 * math.pi, n, endpoint=False):
        for beta in np.linspace(0, 2 * math.pi, n, endpoint=False):
            for p2 in np.linspace(0, 2 * math.pi, n, endpoint=False):
                P = build(p1, beta, p2)
                D = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=-1)
                np.fill_diagonal(D, 9.0)
                m = D.min()
                if best is None or m > best[0]:
                    best = (m, p1, beta, p2)
    return best


def main():
    print("PSEUDO  =", math.degrees(PSEUDO))
    print("ALPHA0 =", math.degrees(ALPHA0))
    m, p1, beta, p2 = brute(36)
    print("coarse grid best min distance = %.6f at (%.3f, %.3f, %.3f)"
          % (m, p1, beta, p2))
    P = build(p1, beta, p2)
    mind, err, bad, D = analyse(P)
    print("edge error = %.3e   #short non-edges = %d" % (err, len(bad)))
    for t in sorted(bad, key=lambda z: z[2])[:10]:
        print("   short pair", t)


if __name__ == "__main__":
    main()
