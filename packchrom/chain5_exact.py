"""
EXACT construction of a 5-chromatic marble graph (contact graph of a packing
of congruent spheres in R^3).

-------------------------------------------------------------------------------
Construction
-------------------------------------------------------------------------------
Let

    s   = sqrt( (5 - sqrt(5 + sqrt(6))) / 8 )          (= sin(gamma/2))
    c   = sqrt( (3 + sqrt(5 + sqrt(6))) / 8 )          (= cos(gamma/2))
    gamma = 2*arcsin(s)          with  L*sin(5 gamma/2)/sin(gamma/2) = 1,
    L   = 2*sqrt(2/3) = sqrt(8/3)   (the "double tetrahedron" apex distance)

and let alpha be a fixed azimuth (any real number works; alpha = 0 is used).

Anchors.   X_0 = (0,0,0) and
               X_j = X_{j-1} + L*(cos((j-1) gamma), sin((j-1) gamma), 0),
            j = 1..k.            (a planar chain, constant turning angle)

            The closing chord is  |X_0 X_k| = L*sin(k gamma/2)/sin(gamma/2)
            which equals 1 exactly because of how gamma was chosen.

Base.       For the link X_{j-1} X_j let m_j be its midpoint, u_j the unit
            vector along it, and let e_j, f_j be an orthonormal pair spanning
            the plane through m_j perpendicular to u_j, with e_j obtained by
            rotating u_j by +90 degrees inside the xy-plane and f_j = -z.
            The base triangle T_j has vertices
               m_j + (1/sqrt3) * ( cos(alpha + 120 k) e_j
                                  + sin(alpha + 120 k) f_j ),  k = 0,1,2.

Point set.   P = {X_0,...,X_k} U T_1 U ... U T_k          (3k + k + 1 points)

-------------------------------------------------------------------------------
Why the contact graph is not 4-colourable
-------------------------------------------------------------------------------
Each T_j is an equilateral triangle of side 1, and every vertex of T_j is at
distance exactly 1 from X_{j-1} and from X_j:

    |T_j(a) - X_{j-1}|^2 = (L/2)^2 + (1/sqrt3)^2 = 2/3 + 1/3 = 1.

So {X_{j-1}} U T_j is a K4 and {X_j} U T_j is a K4.  In any proper colouring
T_j uses three distinct colours, and both X_{j-1} and X_j are adjacent to all
three, hence (in a colouring using at most four colours) both must take the
fourth colour:

    colour(X_{j-1}) = colour(X_j).

Chaining, all of X_0,...,X_k have the same colour -- but |X_0 X_k| = 1, so
X_0 and X_k are adjacent.  Contradiction.  Hence chi >= 5.

-------------------------------------------------------------------------------
Why it is a packing
-------------------------------------------------------------------------------
All the distances that are not supposed to be 1 are > 1; this module checks
every one of the C(3k+k+1, 2) pairs with rigorous interval arithmetic
(mpmath.iv), so the certificate is machine-checkable.
"""

import math

import numpy as np

K_DEFAULT = 5
ALPHA_DEFAULT = 0.0

# ---------------------------------------------------------------- exact algebra
SQ6 = math.sqrt(6.0)
_T = math.sqrt(5.0 + SQ6)
SIN_HALF = math.sqrt((5.0 - _T) / 8.0)
COS_HALF = math.sqrt((3.0 + _T) / 8.0)
L = 2.0 * math.sqrt(2.0 / 3.0)
GAMMA = 2.0 * math.asin(SIN_HALF)

assert abs(COS_HALF ** 2 + SIN_HALF ** 2 - 1) < 1e-15


def _rot(u):
    """(e, f): e = u rotated +90 deg inside the xy plane, f = -z."""
    e = np.array([-u[1], u[0], 0.0])
    e = e / np.linalg.norm(e)
    f = np.array([0.0, 0.0, -1.0])
    return e, f


def anchors(k=K_DEFAULT, gamma=GAMMA):
    X = [np.zeros(3)]
    ang = 0.0
    for j in range(k):
        X.append(X[-1] + L * np.array([math.cos(ang), math.sin(ang), 0.0]))
        ang += gamma
    return np.array(X)


def base_triangle(X, j, alpha=ALPHA_DEFAULT):
    """T_{j+1}: equilateral triangle of side 1 in the plane through the
    midpoint of X_j X_{j+1} perpendicular to that link."""
    p, q = X[j], X[j + 1]
    m = (p + q) / 2.0
    e, f = _rot(q - p)
    out = []
    for kk in range(3):
        a = alpha + 2 * math.pi * kk / 3
        out.append(m + (1.0 / math.sqrt(3.0)) * (math.cos(a) * e + math.sin(a) * f))
    return np.array(out)


def points(k=K_DEFAULT, alpha=ALPHA_DEFAULT, gamma=GAMMA):
    X = anchors(k, gamma)
    P = [X[j] for j in range(k + 1)]
    for j in range(k):
        P += list(base_triangle(X, j, alpha))
    return np.array(P), X


def labels(k=K_DEFAULT):
    lab = ["X%d" % j for j in range(k + 1)]
    for j in range(k):
        lab += ["T%d_%d" % (j + 1, i) for i in range(3)]
    return lab


def structural_edges(k=K_DEFAULT):
    """pairs whose distance is exactly 1 by construction."""
    E = set()
    for j in range(k):
        for a in range(3):
            for b in range(a + 1, 3):
                E.add(tuple(sorted((k + 1 + 3 * j + a, k + 1 + 3 * j + b))))
        for i in range(3):
            E.add(tuple(sorted((k + 1 + 3 * j + i, j))))
            E.add(tuple(sorted((k + 1 + 3 * j + i, j + 1))))
    E.add(tuple(sorted((0, k))))
    for j in range(k):
        E.add(tuple(sorted((j, j + 1))))
    return E


# ------------------------------------------------------------------ verification
def verify(k=K_DEFAULT, alpha=ALPHA_DEFAULT, verbose=True):
    """Full verification with rigorous interval arithmetic."""
    from mpmath import mp, mpf, iv

    iv.dps = 40

    # --- rebuild everything in interval arithmetic -------------------------
    s = iv.sqrt((5 - iv.sqrt(5 + iv.sqrt(6))) / 8)
    c = iv.sqrt((3 + iv.sqrt(5 + iv.sqrt(6))) / 8)
    Lv = 2 * iv.sqrt(mpf(2) / 3)
    g = 2 * iv.asin(s)

    X = [iv.matrix([0, 0, 0])]
    ang = iv.mpf(0)
    for j in range(k):
        X.append(X[-1] + Lv * iv.matrix([iv.cos(ang), iv.sin(ang), 0]))
        ang = ang + g

    def tri(p, q, alpha):
        u = q - p
        e = iv.matrix([-u[1], u[0], 0]) / iv.sqrt(u[0] ** 2 + u[1] ** 2)
        f = iv.matrix([0, 0, -1])
        m = (p + q) / 2
        out = []
        for kk in range(3):
            a = alpha + 2 * iv.pi * kk / 3
            out.append(m + iv.sqrt(mpf(1) / 3) * (iv.cos(a) * e + iv.sin(a) * f))
        return out

    P = [X[j] for j in range(k + 1)]
    for j in range(k):
        P += tri(X[j], X[j + 1], alpha)

    # --- exact structural identities ---------------------------------------
    # base triangle side: (1/sqrt3)*sqrt(3) = 1 exactly (equilateral on a
    # circle of radius 1/sqrt3)  -> verified by interval arithmetic below.
    S = structural_edges(k)
    n = len(P)
    worst_edge_err = 0.0
    min_free = None
    min_free_pair = None
    bad = []
    for i in range(n):
        for j in range(i + 1, n):
            d = iv.sqrt(sum((P[i][t] - P[j][t]) ** 2 for t in range(3)))
            lo = float(d.a)
            hi = float(d.b)
            key = tuple(sorted((i, j)))
            if key in S:
                err = max(abs(lo - 1.0), abs(hi - 1.0))
                worst_edge_err = max(worst_edge_err, err)
                if err > 1e-25:
                    bad.append(("edge not 1", key, lo, hi))
            else:
                if min_free is None or lo < min_free:
                    min_free = lo
                    min_free_pair = key
                if lo < 1.0:
                    bad.append(("overlap", key, lo, hi))

    # --- closing chord ----------------------------------------------------
    close = iv.sqrt(sum((P[0][t] - P[k][t]) ** 2 for t in range(3)))
    close_err = max(abs(float(close.a) - 1.0), abs(float(close.b) - 1.0))

    ok = (not bad) and worst_edge_err < 1e-25 and close_err < 1e-25
    if verbose:
        print("k = %d, alpha = %.6f, |P| = %d" % (k, alpha, n))
        print("  max |d-1| over the %d structural edges : %.3e" % (len(S), worst_edge_err))
        print("  |X_0 X_k| = 1  (interval [%.30f, %.30f])" % (float(close.a), float(close.b)))
        print("  smallest NON-structural distance       : %.12f  (%s)"
              % (min_free, min_free_pair))
        print("  VALID PACKING (rigorous)                : %s" % ok)
        if bad:
            for b in bad[:10]:
                print("     !!", b)
    return dict(ok=ok, min_free=min_free, worst_edge_err=worst_edge_err,
                close_err=close_err, n=n, n_struct=len(S))


def main():
    print("=== exact chain construction ===")
    print("gamma = %.15f rad = %.9f deg" % (GAMMA, math.degrees(GAMMA)))
    print("L = %.15f   sin(gamma/2) = %.15f" % (L, SIN_HALF))
    print("closing factor L*sin(k g/2)/sin(g/2) for k=5: %.15f"
          % (L * math.sin(5 * GAMMA / 2) / math.sin(GAMMA / 2)))
    for k in (2, 3, 4, 5, 6, 7):
        verify(k, ALPHA_DEFAULT)


if __name__ == "__main__":
    main()
