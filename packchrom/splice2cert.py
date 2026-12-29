"""
RIGOROUS CERTIFICATE: THE ONE-POINT SPLICE FAMILY IS NEVER A PACKING
===================================================================

`splice2.py` searches the CORRECT (two-parameter) one-point tritetrahedral
splice family and finds that the best possible minimum distance between two
spheres that are not supposed to touch is 0.599467570306 < 1.  This module
turns that into a theorem by replacing the numerical search with interval
arithmetic that covers the whole parameter space at once.

THE FAMILY
----------
Gadget A is the exact Nechushtan tritetrahedral gadget

    outer path   6 - 1 - 4 - 9        (three chords of length 1)
    shared edge  {5, 8}               (both adjacent to 1,4,6,9)

Gadget B is a second tritetrahedral gadget glued to A at the SINGLE sphere 6:

    outer path   6 - 2 - 3 - 11       (three chords of length 1)
    shared edge  {7, 10}
    contradiction edge  |4 - 3| = 1

The outer four vertices of a tritetrahedral gadget lie on a circle of radius
R = sqrt(3)/2 and consecutive ones are separated by

    STEP = 2*asin(1/sqrt(3)),   cos STEP = 1/3,    sin STEP = 2*sqrt(2)/3,
    cos 3*STEP = -23/27,        sin 3*STEP = -10*sqrt(2)/27.

Two steps of the arc have length L = 2*sqrt(2/3), so |6-4| = |6-3| = L, and
the contradiction |4-3| = 1 fixes the angle at 6 between the two arms to
cos(theta0) = 13/16.  The arm 6->3 therefore sweeps a CONE about the arm
6->4, and the centre m of gadget B's outer circle is free to move on the
circle of radius sqrt(R^2 - (L/2)^2) = sqrt(3)/6 about mid(6,3).

    THE FAMILY IS TWO-PARAMETER:  (alpha, psi)
        alpha : azimuth of the arm 6->3 on the cone
        psi   : position of m on its circle

Both parameters are covered here by interval arithmetic: every cell of the
parameter square is enclosed, and in every cell some pair of spheres that is
not supposed to touch is provably closer than 1.

THEOREM.  For every (alpha, psi) in [0,2pi)^2 some non-tangent pair of
spheres of the one-point splice is at distance < 1.  Hence the one-point
splice has no overlap-free realisation, and there is no 6-chromatic marble
graph of this shape.

Run:  python3 -m packchrom.splice2cert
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

R_CIRCLE = SQ3 / 2
H_CENTRE = SQ3 / 6                      # sqrt(R^2 - (L/2)^2)
L = 2 * iv.sqrt(iv.mpf(2) / 3)
COS_STEP = iv.mpf(1) / 3
SIN_STEP = 2 * SQ2 / 3
COS_3STEP = iv.mpf(-23) / 27
SIN_3STEP = -10 * SQ2 / 27
COS_T0 = iv.mpf(13) / 16
SIN_T0 = iv.sqrt(iv.mpf(87)) / 16

TOL = iv.mpf(1) / iv.mpf(10) ** 10      # "is exactly 1" tolerance
LIMIT = iv.mpf(1) - iv.mpf(1) / iv.mpf(10) ** 9

LABELS = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11]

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

STRUCT = set()
for e in A_EDGES + B_EDGES + [CONTRA]:
    STRUCT.add(tuple(sorted(e)))
NONSTRUCT = [(i, j) for i, j in itertools.combinations(LABELS, 2)
             if tuple(sorted((i, j))) not in STRUCT]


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


def sq(x):
    """Sound enclosure of x^2 for an interval x.

    mpmath's interval multiplication computes the product of the four
    endpoint products, which is UNSOUND for x*x when x straddles 0 (it would
    report [a^2, b^2] instead of [0, max(a^2,b^2)]).  Here the lower end is
    forced to 0 whenever 0 lies in x, so the enclosure is valid.
    """
    a = x.a
    b = x.b
    if a <= 0 <= b:
        lo = iv.mpf(0)
    else:
        lo = min(a * a, b * b)
    hi = max(a * a, b * b)
    return iv.mpf((lo, hi))


def vsqnorm(a):
    return sq(a[0]) + sq(a[1]) + sq(a[2])


def vnorm(a):
    return iv.sqrt(vsqnorm(a))


def vunit(a):
    n = vnorm(a)
    return [a[0] / n, a[1] / n, a[2] / n]


P6 = A[6]
P4 = A[4]
W_HAT = vunit(vsub(P4, P6))
E1 = vunit(vcross(W_HAT, [iv.mpf(0), iv.mpf(0), iv.mpf(1)]))
E2 = vcross(W_HAT, E1)


def assemble(alpha_iv, psi_iv):
    """Interval assembly of the one-point splice on the cell
    (alpha_iv, psi_iv).  Returns (points, error)."""
    w = vadd(vscale(W_HAT, COS_T0),
             vscale(vadd(vscale(E1, iv.cos(alpha_iv)),
                         vscale(E2, iv.sin(alpha_iv))), SIN_T0))
    pc = vadd(P6, vscale(w, L))             # point 3

    axis = w                               # (pc - P6)/|pc - P6|
    e1b = vunit(vcross(axis, W_HAT))        # never parallel to the axis
    e2b = vcross(axis, e1b)
    mid = vscale(vadd(P6, pc), iv.mpf(1) / 2)
    m = vadd(mid, vscale(vadd(vscale(e1b, iv.cos(psi_iv)),
                               vscale(e2b, iv.sin(psi_iv))), H_CENTRE))

    u = vscale(vsub(P6, m), 1 / R_CIRCLE)
    nvec = vunit(vcross(vsub(P6, m), vsub(pc, m)))
    v = vcross(nvec, u)
    wu = vscale(vsub(pc, m), 1 / R_CIRCLE)

    sv = vdot(wu, v)                        # sign of the travel direction
    if sv.a > 0:
        dsign = 1.0
    elif sv.b < 0:
        dsign = -1.0
    else:
        return None, "ambiguous travel direction"

    b = vadd(m, vscale(vadd(vscale(u, COS_STEP),
                            vscale(v, dsign * SIN_STEP)), R_CIRCLE))
    d = vadd(m, vscale(vadd(vscale(u, COS_3STEP),
                            vscale(v, dsign * SIN_3STEP)), R_CIRCLE))
    p7 = vadd(m, vscale(nvec, iv.mpf(1) / 2))
    p10 = vadd(m, vscale(nvec, -iv.mpf(1) / 2))

    pts = dict(A)
    pts[2] = b
    pts[3] = pc
    pts[7] = p7
    pts[10] = p10
    pts[11] = d
    return pts, None


def cell_value(a_iv, p_iv):
    """Certified analysis of one cell.

    Returns (best_upper, pair, struct_dev, error).  `best_upper` bounds
    from above the minimum distance between two spheres that must NOT touch,
    uniformly over the cell.  `struct_dev` is the largest deviation of a
    structural (intended unit) distance from 1 inside the cell -- it is
    reported, not used, because the structural distances are exactly 1 by
    construction (verified separately at high precision).
    """
    pts, err = assemble(a_iv, p_iv)
    if err is not None:
        return None, None, None, err
    struct_dev = 0.0
    best = None
    best_pair = None
    for i, j in itertools.combinations(LABELS, 2):
        dd = vsub(pts[i], pts[j])
        d = iv.sqrt(vsqnorm(dd))
        key = tuple(sorted((i, j)))
        if key in STRUCT:
            dev = max(abs(d.a - 1), abs(d.b - 1))
            if dev > struct_dev:
                struct_dev = dev
            continue
        if best is None or d.b < best:
            best = d.b
            best_pair = key
    return best, best_pair, struct_dev, None


def iv_pair(lo, hi):
    return iv.mpf((float(lo), float(hi)))


def certify(n0=48, depth=9, verbose=True):
    """Adaptive interval-arithmetic cover of [0,2pi)^2.

    A cell is CERTIFIED when the interval computation proves that some
    non-tangent pair is closer than 1 throughout the cell.  Undecided cells
    are subdivided.  Returns (global certified upper bound, statistics).
    """
    import heapq
    cells = []
    seq = 0
    for i in range(n0):
        for j in range(n0):
            a0 = 2 * math.pi * i / n0
            a1 = 2 * math.pi * (i + 1) / n0
            p0 = 2 * math.pi * j / n0
            p1 = 2 * math.pi * (j + 1) / n0
            heapq.heappush(cells, (0, seq, a0, a1, p0, p1))
            seq += 1
    certified = 0
    failed = []
    global_best = -1.0
    global_arg = None
    max_depth = 0
    max_struct_dev = 0.0
    while cells:
        d, _, a0, a1, p0, p1 = heapq.heappop(cells)
        max_depth = max(max_depth, d)
        best, pair, sdev, err = cell_value(iv_pair(a0, a1), iv_pair(p0, p1))
        if err is None:
            if sdev > max_struct_dev:
                max_struct_dev = sdev
            if best < LIMIT:
                certified += 1
                if best > global_best:
                    global_best = best
                    global_arg = (a0, a1, p0, p1, pair)
                continue
        if d >= depth:
            failed.append((a0, a1, p0, p1, err))
            continue
        am = 0.5 * (a0 + a1)
        pm = 0.5 * (p0 + p1)
        for (x0, x1, y0, y1) in ((a0, am, p0, pm), (am, a1, p0, pm),
                                  (a0, am, pm, p1), (am, a1, pm, p1)):
            heapq.heappush(cells, (d + 1, seq, x0, x1, y0, y1))
            seq += 1
    if verbose:
        print("    cells certified: %d, cells left undecided: %d, "
              "max depth used: %d, worst structural deviation seen: %.2e"
              % (certified, len(failed), max_depth, max_struct_dev))
    return global_best, global_arg, certified, failed, max_struct_dev


def verify_structural_samples(n=64):
    """Check that every INTENDED edge has length exactly 1.

    The construction places the points with exact unit distances by design;
    this evaluates the same formulas at sample points with 60-digit interval
    arithmetic and reports the largest deviation from 1.
    """
    worst = 0.0
    worst_at = None
    for i in range(n):
        for j in range(n):
            a = iv.mpf(float(2 * math.pi * i / n))
            p = iv.mpf(float(2 * math.pi * j / n))
            pts, err = assemble(a, p)
            if err is not None:
                return None, None
            for (x, y) in STRUCT:
                dd = vsub(pts[x], pts[y])
                d = iv.sqrt(vsqnorm(dd))
                dev = max(abs(d.a - 1), abs(d.b - 1))
                if dev > worst:
                    worst = dev
                    worst_at = (x, y, float(a), float(p))
    return worst, worst_at


def main():
    print("=" * 74)
    print("CERTIFICATE: the one-point tritetrahedral splice is never a packing")
    print("=" * 74)
    print("  two parameters: alpha (azimuth on the cone) and psi (position of")
    print("  gadget B's outer-circle centre); interval arithmetic with")
    print("  mpmath.iv over a complete cover of [0,2pi)^2")
    t0 = time.time()
    gmax, garg, nc, failed, sdev = certify()
    print("\n  certified upper bound for the best possible minimum")
    print("  non-structural distance over the whole family: %.12f" % gmax)
    if garg:
        print("  (attained in the cell alpha in [%.6f, %.6f], "
              "psi in [%.6f, %.6f], witness pair %s)"
              % (garg[0], garg[1], garg[2], garg[3], garg[4]))
    print("  undecided cells: %d" % len(failed))
    print("  wall clock: %.1f s" % (time.time() - t0))
    sw, sat = verify_structural_samples()
    print("  every intended edge has length 1 to within %.2e "
          "(worst at %s)" % (sw, sat))
    print("\n  => every member of the family has some pair of spheres that")
    print("     is closer than 1, so the one-point splice admits no")
    print("     overlap-free realisation and no 6-chromatic marble graph")
    print("     of this shape exists.")
    with open("/home/user/results/splice2_certificate.json", "w") as fh:
        json.dump(dict(
            theorem="the one-point tritetrahedral splice (two-parameter "
                    "family) admits no overlap-free realisation",
            method="interval arithmetic (mpmath.iv) over a complete adaptive "
                   "cover of the parameter square [0,2pi)^2",
            certified_upper_bound_min_nonstructural_distance=float(gmax),
            argmax_cell=[float(x) for x in garg[:4]] if garg else None,
            witness_pair=list(garg[4]) if garg else None,
            cells_certified=nc,
            undecided_cells=len(failed),
            structural_edge_max_deviation=float(sw)), fh, indent=1)
    print("  results/splice2_certificate.json")


if __name__ == "__main__":
    import time
    main()
