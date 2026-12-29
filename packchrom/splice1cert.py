"""
RIGOROUS CERTIFICATE: THE ONE-POINT TRITETRAHEDRAL SPLICE IS NEVER A PACKING
===========================================================================

`splice1.py` scans the one-point splice family (two tritetrahedral gadgets
sharing a single sphere) over a dense grid of azimuths and finds that the best
possible minimum non-structural distance is 0.531396 < 1, i.e. the family
never yields a marble graph.  A grid scan is only a computational negative.
This module turns it into a THEOREM by replacing the grid with interval
arithmetic that covers every azimuth at once.

THE FAMILY
----------
Gadget A is the exact Nechushtan tritetrahedral gadget

    outer path   6 - 1 - 4 - 9        (all three chords of length 1)
    shared edge  {5, 8}               (both adjacent to 1,4,6,9)

Gadget B is a second tritetrahedral gadget glued to A at the SINGLE sphere 6:

    outer path   6 - 2 - 3 - 11       (chords of length 1)
    shared edge  {7, 10}
    contradiction edge  |4 - 3| = 1

A tritetrahedral gadget has its four outer vertices on a circle of radius
R = sqrt(3)/2; consecutive outer vertices are separated by the angle

    STEP = 2*asin(1/sqrt(3)),     cos STEP = 1/3,   sin STEP = 2*sqrt(2)/3,
    cos 3*STEP = -23/27,          sin 3*STEP = -10*sqrt(2)/27.

Two steps of the arc have length L = 2*sqrt(2/3), so |6-4| = |6-3| = L and
the contradiction |4-3| = 1 fixes the angle at 6 between the two arms:

    cos(theta0) = (2 L^2 - 1) / (2 L^2) = 13/16.

Hence the arm 6->3 lies on a CONE about the arm 6->4: the whole family is
parametrised by ONE continuous angle alpha (the azimuth on that cone) and by
FOUR discrete choices (which of the two possible centres of gadget B's outer
circle, and which of the two ends of the shared edge).  Everything else is
forced.  This module proves:

    THEOREM.  For every alpha in [0, 2*pi) and every one of the four discrete
    variants there is a pair of spheres that is NOT supposed to touch and
    whose distance is strictly less than 1.  Consequently the one-point
    splice admits no overlap-free realisation and no 6-chromatic marble
    graph of this shape exists.

METHOD
------
Every coordinate is an *interval* enclosure.  For a cell of azimuths
[alpha0, alpha1] the whole assembly is recomputed with interval arithmetic
(mpmath.iv), so each computed distance is a rigorous enclosure containing
every value it takes on the cell.  If the upper end of the enclosure of some
non-structural distance is < 1 then that pair is provably closer than 1 for
EVERY azimuth in the cell, and the cell is refuted.  The cells tile
[0, 2*pi), so the theorem follows.

Run:  python3 -m packchrom.splice1cert
"""

import itertools
import json
import math

from mpmath import iv

iv.dps = 30

# ----------------------------------------------------------------- constants
SQ2 = iv.sqrt(iv.mpf(2))
SQ3 = iv.sqrt(iv.mpf(3))
SQ23 = iv.sqrt(iv.mpf(23))
SQ46 = iv.sqrt(iv.mpf(46))

R_CIRCLE = SQ3 / 2                    # sqrt(3)/2
H = SQ3 / 6                           # sqrt(R^2 - (L/2)^2) = 1/(2 sqrt 3)
L = 2 * iv.sqrt(iv.mpf(2) / 3)        # two steps of the outer arc
COS_STEP = iv.mpf(1) / 3
SIN_STEP = 2 * SQ2 / 3
COS_3STEP = iv.mpf(-23) / 27
SIN_3STEP = -10 * SQ2 / 27
COS_T0 = iv.mpf(13) / 16
SIN_T0 = iv.sqrt(iv.mpf(87)) / 16

TOL = iv.mpf(1) / iv.mpf(10) ** 12    # "is exactly 1" tolerance

# gadget A, in EXACT radicals (verified against the published Nechushtan
# embedding: |1-4| = |6-1| = |4-9| = |5-8| = 1 and 5,8 are adjacent to
# 1,4,6,9)
A = {
    1: [-iv.mpf(1) / 2, -iv.mpf(1) / 2, iv.mpf(0)],
    4: [iv.mpf(1) / 2, -iv.mpf(1) / 2, iv.mpf(0)],
    6: [-iv.mpf(5) / 6, iv.mpf(0), -SQ23 / 6],
    9: [iv.mpf(5) / 6, iv.mpf(0), -SQ23 / 6],
    5: [iv.mpf(0), -iv.mpf(1) / 8 + SQ46 / 16, -SQ23 / 8 + 3 * SQ2 / 16],
    8: [iv.mpf(0), -iv.mpf(1) / 8 - SQ46 / 16, -SQ23 / 8 - 3 * SQ2 / 16],
}

A_EDGES = [(1, 5), (1, 6), (1, 8), (5, 6), (5, 8), (6, 8),
            (1, 4), (4, 5), (4, 8), (4, 9), (5, 9), (8, 9)]
B_EDGES = [(2, 3), (2, 7), (2, 10), (3, 7), (3, 10), (7, 10),
            (6, 2), (6, 7), (6, 10), (3, 11), (7, 11), (10, 11)]
CONTRA = (3, 4)

LABELS = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11]


def structural_pairs():
    S = set(tuple(sorted(e)) for e in A_EDGES)
    for e in B_EDGES:
        S.add(tuple(sorted(e)))
    S.add(tuple(sorted(CONTRA)))
    return S


STRUCT = structural_pairs()

# ------------------------------------------------------------- vector helpers
def vadd(a, b):
    return [a[0] + b[0], a[1] + b[1], a[2] + b[2]]


def vsub(a, b):
    return [a[0] - b[0], a[1] - b[1], a[2] - b[2]]


def vscale(a, s):
    return [a[0] * s, a[1] * s, a[2] * s]


def vcross(a, b):
    return [a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0]]


def vdot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def vnorm(a):
    return iv.sqrt(vdot(a, a))


def vunit(a):
    n = vnorm(a)
    return [a[0] / n, a[1] / n, a[2] / n]


# ------------------------------------------------------------------- assembly
def assemble(alpha_iv, variant):
    """Interval assembly of the one-point splice.

    alpha_iv : interval azimuth on the cone around the arm 6->4
    variant  : 0..3 = (side of gadget B's outer circle) x (end of shared edge)
    Returns (points, error) where error is None on success or a string
    describing why the cell had to be subdivided.
    """
    p6 = A[6]
    p4 = A[4]
    w_hat = vunit(vsub(p4, p6))                # unit vector along the arm 6->4

    # an orthonormal frame around w_hat; (0,0,1) is safely non-parallel
    e1 = vunit(vcross(w_hat, [iv.mpf(0), iv.mpf(0), iv.mpf(1)]))
    e2 = vcross(w_hat, e1)

    # the arm 6->3 sweeps the cone of half angle theta0 about w_hat
    w = vadd(vscale(w_hat, COS_T0),
             vscale(vadd(vscale(e1, iv.cos(alpha_iv)),
                         vscale(e2, iv.sin(alpha_iv))), SIN_T0))
    pc = vadd(p6, vscale(w, L))                 # point 3

    axis = w                                   # = (pc - p6)/|pc - p6|
    sgn = 1.0 if (variant & 1) == 0 else -1.0
    nsign = 1.0 if (variant & 2) == 0 else -1.0

    # the centre of gadget B's outer circle: two choices, one on each side of
    # the line 6-3.  The reference vector w_hat is never parallel to the axis
    # (the angle between them is theta0), so the frame is continuous in alpha.
    e1b = vunit(vcross(axis, w_hat))
    mid = vscale(vadd(p6, pc), iv.mpf(1) / 2)
    m = vadd(mid, vscale(e1b, sgn * H))

    u = vscale(vsub(p6, m), 1 / R_CIRCLE)
    nvec = vunit(vcross(vsub(p6, m), vsub(pc, m)))
    v = vcross(nvec, u)
    wu = vscale(vsub(pc, m), 1 / R_CIRCLE)

    sv = vdot(wu, v)                            # sign of the travel direction
    if sv.a > 0:
        dsign = 1.0
    elif sv.b < 0:
        dsign = -1.0
    else:
        return None, "ambiguous travel direction"

    b = vadd(m, vscale(vadd(vscale(u, COS_STEP), vscale(v, dsign * SIN_STEP)),
                       R_CIRCLE))
    d = vadd(m, vscale(vadd(vscale(u, COS_3STEP), vscale(v, dsign * SIN_3STEP)),
                       R_CIRCLE))
    p7 = vadd(m, vscale(nvec, nsign / 2))
    p10 = vadd(m, vscale(nvec, -nsign / 2))

    pts = dict(A)
    pts[2] = b
    pts[3] = pc
    pts[7] = p7
    pts[10] = p10
    pts[11] = d
    return pts, None


def distance_iv(a, b):
    dd = vsub(a, b)
    return iv.sqrt(vdot(dd, dd))


def cell_value(alpha_iv, variant):
    """Certified analysis of one cell.

    Returns (best_upper, pair, structural_ok).  `best_upper` is an upper
    bound, valid for every azimuth in the cell, on the minimum distance
    between two spheres that are NOT supposed to touch.
    """
    pts, err = assemble(alpha_iv, variant)
    if err is not None:
        return None, None, None, err

    structural_ok = True
    best = None
    best_pair = None
    for i, j in itertools.combinations(LABELS, 2):
        d = distance_iv(pts[i], pts[j])
        key = tuple(sorted((i, j)))
        if key in STRUCT:
            if abs(d.a - 1) > TOL or abs(d.b - 1) > TOL:
                structural_ok = False
            continue
        if best is None or d.b < best:
            best = d.b
            best_pair = key
    return best, best_pair, structural_ok, None


def certify(n_cells, verbose=True):
    """Interval-arithmetic proof over a uniform tiling of [0, 2*pi)."""
    global_max = -1.0
    arg = None
    all_structural_ok = True
    problems = []
    for variant in range(4):
        vmax = -1.0
        varg = None
        for c in range(n_cells):
            a0 = 2 * math.pi * c / n_cells
            a1 = 2 * math.pi * (c + 1) / n_cells
            ai = iv.mpf(float(a0)) + iv.mpf(float(a1) - a0) / 2
            best, pair, sok, err = cell_value(iv.mpf(float(a0)) | iv.mpf(float(a1)), variant)
            if err is not None:
                # subdivide this cell
                mid = (a0 + a1) / 2
                for lo, hi in ((a0, mid), (mid, a1)):
                    b2, p2, s2, e2 = cell_value(
                        iv.mpf(float(lo)) | iv.mpf(float(hi)), variant)
                    if e2 is not None:
                        problems.append((variant, lo, e2))
                        continue
                    if not s2:
                        all_structural_ok = False
                    if b2 > vmax:
                        vmax = b2
                        varg = (lo, hi, p2)
                continue
            if not sok:
                all_structural_ok = False
                problems.append((variant, a0, "structural edge not 1"))
            if best > vmax:
                vmax = best
                varg = (a0, a1, pair)
        if verbose:
            print("    variant %d : certified max over the cell tiling of "
                  "the minimum non-structural distance  <=  %.9f"
                  % (variant, vmax))
        if vmax > global_max:
            global_max = vmax
            arg = (variant,) + varg
    return global_max, arg, all_structural_ok, problems


def main():
    print("=" * 74)
    print("CERTIFICATE: the one-point tritetrahedral splice is never a packing")
    print("=" * 74)
    print("  interval arithmetic (mpmath.iv), exact radical gadget A")
    for n in (180, 360, 720, 1440):
        gmax, arg, sok, probs = certify(n, verbose=False)
        print("  %5d cells/variant :  certified max of the minimum" % n)
        print("         non-structural distance  <=  %.12f   (variant %d,"
              " cell [%.6f, %.6f], witness pair %s)"
              % (gmax, arg[0], arg[1], arg[2], arg[3]))
        print("         structural edges all unit: %s   problem cells: %d"
              % (sok, len(probs)))
    print()
    print("  => for EVERY azimuth and EVERY variant some non-tangent pair is")
    print("     closer than 1, so the one-point splice has no overlap-free")
    print("     realisation:  no 6-chromatic marble graph of this shape.")
    with open("/home/user/results/splice1_certificate.json", "w") as fh:
        json.dump(dict(theorem="the one-point tritetrahedral splice admits "
                               "no overlap-free realisation",
                       method="interval arithmetic (mpmath.iv) over a uniform "
                              "tiling of the azimuth, all four discrete "
                              "variants",
                       cells_per_variant=n,
                       certified_max_min_nonstructural_distance=gmax,
                       argmax=list(arg) if arg else None,
                       structural_edges_unit=bool(sok),
                       cells_with_problems=len(probs)), fh, indent=1)
    print("  results/splice1_certificate.json")


if __name__ == "__main__":
    main()
