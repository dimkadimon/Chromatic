"""
A 5-chromatic marble graph candidate: TWO FANS SHARING AN ANCHOR.

Forcing gadget.  A double tetrahedron -- a triangle of three mutually tangent
spheres plus the two tetrahedral apexes -- forces its two apexes to have the
SAME colour in every proper 4-colouring.

The fan.  Fix a tangent pair {a,b} (|ab| = 1).  The points at distance 1 from
both a and b form a circle Gamma of radius sqrt(3)/2.  For c on Gamma the
triangle {a,b,c} is equilateral, and its two apexes are the two points of
Gamma at chord-distance 1 from c, i.e. at angular distance
      d = 2*arcsin(1/sqrt(3)) = 70.5288 deg
on either side of c.  So if c_0,...,c_4 sit on Gamma at steps of d, then

      base {a,b,c_1}  has apexes c_0 , c_2     =>  colour(c_0) = colour(c_2)
      base {a,b,c_3}  has apexes c_2 , c_4     =>  colour(c_2) = colour(c_4)

and hence c_0 , c_2 , c_4 all carry the same colour in any 4-colouring.

Two fans.  Take a second tangent pair {a,d} with its own circle Gamma' and
anchor the second fan at the SAME point p = c_2 = e_2.  Then the second fan
forces colour(e_0) = colour(e_2) = colour(e_4) = colour(p) as well.  So all
five points {c_0, c_4, e_0, e_4, p} share one colour.  If ANY two of them are
at distance exactly 1 we have a contradiction and the graph is 5-chromatic.

This module searches the one-parameter family (the position of d relative to
the first fan) for a configuration in which
  * one cross distance is exactly 1, and
  * every other pairwise distance is at least 1.
"""

import math

import numpy as np

D = 2.0 * math.asin(1.0 / math.sqrt(3.0))     # 70.5288 deg
R3 = math.sqrt(3.0) / 2.0


def fan(a, b, anchor, sign=+1):
    """Return (c0, c1, c3, c4) of the fan built on the tangent pair (a,b),
    with `anchor` playing the role of c2."""
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    M = (a + b) / 2.0
    n = b / np.linalg.norm(b)                # normal of the circle's plane
    u1 = (anchor - M)
    u1 /= np.linalg.norm(u1)
    u2 = np.cross(n, u1) * sign

    def pt(t):
        return M + R3 * (math.cos(t) * u1 + math.sin(t) * u2)
    return pt(-2 * D), pt(-D), pt(D), pt(2 * D)


def build(phi, sign1=+1, sign2=+1):
    a = np.array([0.0, 0.0, 0.0])
    p = np.array([1.0, 0.0, 0.0])
    b = np.array([0.5, R3, 0.0])
    d = np.array([0.5, R3 * math.cos(phi), R3 * math.sin(phi)])
    c0, c1, c3, c4 = fan(a, b, p, sign1)
    e0, e1, e3, e4 = fan(a, d, p, sign2)
    pts = np.array([a, p, b, d, c0, c1, c3, c4, e0, e1, e3, e4])
    names = ["a", "p", "b", "d", "c0", "c1", "c3", "c4", "e0", "e1", "e3", "e4"]
    return pts, names


def distances(P):
    return np.linalg.norm(P[:, None, :] - P[None, :, :], axis=-1)


def report(P, names):
    Dm = distances(P)
    n = len(P)
    print("   pairs:")
    for i in range(n):
        for j in range(i + 1, n):
            d = Dm[i, j]
            flag = "EDGE" if abs(d - 1) < 1e-9 else ("OVERLAP" if d < 1 - 1e-9 else "")
            if flag:
                print("      %-3s %-3s  %.6f  %s" % (names[i], names[j], d, flag))


def scan(n=20000):
    best = []
    for s1 in (+1, -1):
        for s2 in (+1, -1):
            for k in range(n):
                phi = 2 * math.pi * k / n
                P, names = build(phi, s1, s2)
                Dm = distances(P)
                # the even class = {c0(4), c4(7), e0(8), e4(11)}
                ev = [4, 7, 8, 11]
                cross = []
                for i in range(len(ev)):
                    for j in range(i + 1, len(ev)):
                        cross.append((Dm[ev[i], ev[j]], ev[i], ev[j]))
                cross.sort()
                d0 = cross[0][0]
                # objective: make the smallest even-class distance as close to 1
                # as possible from ABOVE (it must be exactly 1 for an edge)
                best.append((abs(d0 - 1.0), phi, s1, s2, d0, cross))
    best.sort(key=lambda z: z[0])
    return best


def refine(phi0, s1, s2):
    """golden-section / Newton style refinement of |c_i e_j| - 1 in phi."""
    from scipy.optimize import brentq

    def f(phi):
        P, names = build(phi, s1, s2)
        Dm = distances(P)
        ev = [4, 7, 8, 11]
        return min(Dm[ev[i], ev[j]] for i in range(4) for j in range(i + 1, 4)) - 1.0

    # sample for sign changes
    xs = np.linspace(0, 2 * math.pi, 4000)
    vals = [f(x) for x in xs]
    roots = []
    for i in range(len(xs) - 1):
        if vals[i] == 0:
            roots.append(xs[i])
        elif vals[i] * vals[i + 1] < 0:
            try:
                roots.append(brentq(f, xs[i], xs[i + 1], xtol=1e-14, rtol=1e-15))
            except Exception:
                pass
    out = []
    for r in roots:
        P, names = build(r, s1, s2)
        Dm = distances(P)
        iu = np.triu_indices(len(P), 1)
        dmin = Dm[iu].min()
        out.append((r, dmin, P, names))
    return out


def main():
    print("d = %.6f deg" % math.degrees(D))
    print("\n--- coarse scan of the even-class distances ---")
    b = scan(4000)
    for t in b[:8]:
        print("  |d-1| = %.6f   phi = %.6f  signs %+d %+d  dmin_even = %.6f"
              % (t[0], t[1], t[2], t[3], t[4]))
    print("\n--- refinement: solve even-class distance = 1 exactly ---")
    good = []
    for s1 in (+1, -1):
        for s2 in (+1, -1):
            for r, dmin, P, names in refine(0.0, s1, s2):
                print("  phi = %.6f  signs %+d %+d  ->  min pairwise distance = %.6f"
                      % (r, s1, s2, dmin))
                if dmin >= 1.0 - 1e-9:
                    good.append((r, s1, s2, P, names))
    if good:
        r, s1, s2, P, names = good[0]
        print("\n*** VALID CANDIDATE ***")
        report(P, names)
        np.save("/home/user/results/fan2_pts.npy", P)
        with open("/home/user/results/fan2_names.txt", "w") as fh:
            fh.write("\n".join(names) + "\n")
        print("saved /home/user/results/fan2_pts.npy")
    else:
        print("\nno valid candidate in this family")


if __name__ == "__main__":
    main()
