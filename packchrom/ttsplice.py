"""
THE TRITETRAHEDRAL SPLICE: A SMALLER 5-CHROMATIC MARBLE GRAPH
===============================================================

The Nechushtan graph (10 vertices, chi = 5) is two *tritetrahedral* gadgets
that share the non-adjacent pair {6,9}:

    gadget A:  K4's {1,5,6,8}, {1,4,5,8}, {4,5,8,9}   (shared edge {5,8})
    gadget B:  K4's {2,3,7,10}, {2,6,7,10}, {3,7,9,10} (shared edge {7,10})

In a proper 4-colouring, gadget A (whose outer vertices form the 3-edge path
6-1-4-9) forces colour(6) = colour(4), and gadget B (outer path 6-2-3-9) forces
colour(6) = colour(3).  Since 3 and 4 are adjacent, there is no proper
4-colouring -- the graph is 5-chromatic.

In the published embedding BOTH {3,4} and {1,2} happen to be unit-distance
pairs, and the whole assembly is rigid: Khalladi (2026) proves every
realisation is congruent up to relabeling, and this one OVERLAPS (seven
non-edge pairs below 1, minimum 0.586302).

THE KEY OBSERVATION.  If only ONE of the two contradiction pairs is required
to be a tangency, the assembly is NOT rigid:

    * gadget A is rigid and fixes the vertices 1,4,5,6,8,9;
    * gadget B must have its outer path 6-2-3-9 inscribed in a circle of
      radius sqrt(3)/2 whose centre m satisfies |m-6| = |m-9| = sqrt(3)/2.
      Since |6-9| = 5/3, the locus of m is a CIRCLE -- a one-parameter family.
    * the shared edge {7,10} then runs along the axis through m.

So the assembly has ONE free parameter, and the contradiction edge |3-4| = 1 is
ONE equation on it.  The Nechushtan realisation is the (over-determined)
solution where both |3-4| = 1 and |1-2| = 1 hold; but the solutions of
|3-4| = 1 alone are DIFFERENT graphs which are still 5-chromatic -- and they
may well be overlap-free.

This module searches that family.

Run:  python3 -m packchrom.ttsplice
"""

import itertools
import json
import math

import numpy as np

from packchrom import core

# --- gadget A, taken verbatim from the exact Nechushtan embedding ----------
SQ3 = math.sqrt(3.0)
R_CIRCLE = SQ3 / 2.0          # radius of a tritetrahedral outer circle
STEP = 2 * math.asin(1.0 / (2 * R_CIRCLE))     # 70.5288 degrees

A = {
    1: (-0.5, -0.5, 0.0),
    4: (0.5, -0.5, 0.0),
    5: (0.0, 0.29889562394532926, -0.3343138974691346),
    6: (-0.8333333333333334, 0.0, -0.7993052538854531),
    8: (0.0, -0.5488956239453293, -0.8646439833590452),
    9: (0.8333333333333334, 0.0, -0.7993052538854531),
}


def build_family(phi):
    """Assemble the 10 points for a parameter value phi.

    Returns (points dict, centre m of gadget B's outer circle)."""
    p6 = np.array(A[6])
    p9 = np.array(A[9])
    mid = (p6 + p9) / 2
    axis = p9 - p6
    axis = axis / np.linalg.norm(axis)
    # orthonormal basis of the plane perpendicular to the 6-9 axis
    tmp = np.array([1.0, 0.0, 0.0])
    if abs(axis @ tmp) > 0.9:
        tmp = np.array([0.0, 1.0, 0.0])
    e1 = np.cross(axis, tmp)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(axis, e1)
    # the locus of m: |m-6| = |m-9| = sqrt(3)/2  ->  circle of radius
    # sqrt(3/4 - (|6-9|/2)^2) about the midpoint, in the plane perpendicular to 6-9
    r_m = math.sqrt(R_CIRCLE ** 2 - (np.linalg.norm(p9 - p6) / 2.0) ** 2)
    m = mid + r_m * (math.cos(phi) * e1 + math.sin(phi) * e2)

    # axis of gadget B: perpendicular to the plane of its outer circle,
    # which must contain 6 and 9
    n = np.cross(p6 - m, p9 - m)
    n /= np.linalg.norm(n)
    u = (p6 - m) / R_CIRCLE            # unit vector from m to 6 in the plane
    v = np.cross(n, u)                 # in-plane perpendicular

    # angular position of 9 relative to 6, measured in the (u,v) frame
    w = (p9 - m) / R_CIRCLE
    ang = math.atan2(w @ v, w @ u)      # in (-pi, pi]
    # the outer path 6-2-3-9 must run monotonically around the circle with
    # three chords of STEP; pick the orientation that actually lands on 9
    best = None
    for s in (+1.0, -1.0):
        q2 = m + R_CIRCLE * (math.cos(s * STEP) * u + math.sin(s * STEP) * v)
        q3 = m + R_CIRCLE * (math.cos(s * 2 * STEP) * u + math.sin(s * 2 * STEP) * v)
        err = abs(np.linalg.norm(q3 - p9) - 1.0) + abs(np.linalg.norm(q2 - p9) - 1.0)
        if best is None or err < best[0]:
            best = (err, q2, q3)
    _, p2, p3 = best
    p7 = m + n / 2
    p10 = m - n / 2

    pts = dict(A)
    pts.update({2: tuple(p2), 3: tuple(p3), 7: tuple(p7), 10: tuple(p10)})
    return pts, m


def analyse(pts):
    """Return (min pairwise distance, unit-distance pairs, list of <1 pairs)."""
    labels = sorted(pts)
    P = np.array([pts[l] for l in labels])
    D = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=-1)
    unit = []
    below = []
    for i, j in itertools.combinations(range(len(labels)), 2):
        d = D[i, j]
        if abs(d - 1.0) < 1e-7:
            unit.append((labels[i], labels[j]))
        elif d < 1.0 - 1e-9:
            below.append((labels[i], labels[j], d))
    return float(D[np.triu_indices(len(labels), 1)].min()), unit, below, D, labels


def chi_of(unit, labels):
    idx = {l: i for i, l in enumerate(labels)}
    adj = [[] for _ in labels]
    for a, b in unit:
        adj[idx[a]].append(idx[b])
        adj[idx[b]].append(idx[a])
    return core.chromatic_number(adj, upper_known=7)


def main():
    print("=" * 74)
    print("THE TRITETRAHEDRAL SPLICE: a 10-vertex 5-chromatic MARBLE graph?")
    print("=" * 74)

    # sanity: the published Nechushtan realisation is one point of the family
    best = None
    scan = []
    N = 20000
    for i in range(N):
        phi = 2 * math.pi * i / N
        pts, m = build_family(phi)
        mind, unit, below, D, labels = analyse(pts)
        d34 = D[labels.index(3), labels.index(4)]
        scan.append((phi, d34, mind, len(below)))
        if best is None or mind > best[2]:
            best = (phi, d34, mind, len(below), pts, unit, below)

    # roots of |3-4| = 1
    roots = []
    for i in range(N):
        phi, d34, mind, nb = scan[i]
        phi2, d342, mind2, nb2 = scan[(i + 1) % N]
        if (d34 - 1.0) * (d342 - 1.0) < 0:
            lo, hi = phi, phi2
            for _ in range(200):
                mid = 0.5 * (lo + hi)
                pts, _ = build_family(mid)
                _, _, _, D, labels = analyse(pts)
                d = D[labels.index(3), labels.index(4)]
                if (d - 1.0) * (scan[i][1] - 1.0) > 0:
                    lo = mid
                else:
                    hi = mid
            roots.append(0.5 * (lo + hi))

    print("\n  roots of |3-4| = 1 in the family: %d" % len(roots))
    results = []
    for phi in roots:
        pts, m = build_family(phi)
        mind, unit, below, D, labels = analyse(pts)
        chi, lb, _ = chi_of(unit, labels)
        print("  phi = %8.5f rad : min distance %.9f, %d unit pairs, "
              "%d pairs below 1, chi = %s"
              % (phi, mind, len(unit), len(below), chi))
        for a, b, d in below:
            print("        overlap %s-%s = %.9f" % (a, b, d))
        results.append(dict(phi=phi, min_distance=mind, n_unit=len(unit),
                            n_below=len(below), chi=chi,
                            overlaps=[[a, b, d] for a, b, d in below]))

    ok = [r for r in results if r["n_below"] == 0 and r["chi"] == 5]
    print("\n  overlap-free AND 5-chromatic solutions: %d" % len(ok))
    with open("/home/user/results/ttsplice.json", "w") as fh:
        json.dump(dict(results=results, n_roots=len(roots)), fh, indent=1)
    print("  results/ttsplice.json")


if __name__ == "__main__":
    main()
