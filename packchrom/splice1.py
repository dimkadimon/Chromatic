"""
A SMALLER 5-CHROMATIC MARBLE GRAPH: THE ONE-POINT SPLICE
==========================================================

The Nechushtan graph splices two *tritetrahedral* gadgets together and then
OVERLAPS (min separation 0.586302); Khalladi (2026) proves its realisation is
unique up to congruence, so it can never be repaired.

But the splice itself can be changed.  A tritetrahedral gadget is three K4's
around a common edge; its outer four vertices form a 3-edge path a-b-c-d (all
chords of length 1) on a circle of radius sqrt(3)/2, and in every proper
4-colouring it forces

        colour(a) = colour(c)      and      colour(b) = colour(d).

Nechushtan uses gadget A (path 6-1-4-9, shared edge {5,8}) and gadget B
(path 6-2-3-9, shared edge {7,10}) sharing the *pair* {6,9}; then
colour(6)=colour(4) from A and colour(6)=colour(3) from B, and the tangency
3-4 gives the contradiction.

Here the two gadgets share only the SINGLE point 6:

    gadget A : path 6-1-4-9,  shared edge {5,8}   -> forces colour(6)=colour(4)
    gadget B : path 6-b-c-d,  shared edge {7,10}  -> forces colour(6)=colour(c)
    contradiction edge: |4 - c| = 1

Both |6-4| and |6-c| equal L = 2*sqrt(2/3) (they are two steps apart on a
tritetrahedral outer circle), so |4-c| = 1 forces the angle at 6 between the
two arms to be arccos(13/16) = 35.6578 degrees.  Hence the arm 6->c lies on
a CONE around the arm 6->4: ONE continuous parameter.  Given the arm, gadget B
is rigid up to finitely many discrete choices (which side of the chord its
outer circle centre sits on, which way round the path runs, which way its
shared edge points).  So the whole family can be scanned EXHAUSTIVELY.

Run:  python3 -m packchrom.splice1
"""

import itertools
import json
import math

import numpy as np

from packchrom import core

SQ3 = math.sqrt(3.0)
R_CIRCLE = SQ3 / 2.0
STEP = 2 * math.asin(1.0 / (2 * R_CIRCLE))          # 70.5288 degrees
L = 2.0 * math.sqrt(2.0 / 3.0)

# gadget A, taken verbatim from the exact Nechushtan embedding
A = {
    1: (-0.5, -0.5, 0.0),
    4: (0.5, -0.5, 0.0),
    5: (0.0, 0.29889562394532926, -0.3343138974691346),
    6: (-0.8333333333333334, 0.0, -0.7993052538854531),
    8: (0.0, -0.5488956239453293, -0.8646439833590452),
    9: (0.8333333333333334, 0.0, -0.7993052538854531),
}

A_EDGES = [(1, 5), (1, 6), (1, 8), (5, 6), (5, 8), (6, 8),
            (1, 4), (4, 5), (4, 8), (4, 9), (5, 9), (8, 9)]

LABELS = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11]
# 2 = b, 3 = c, 11 = d of gadget B; 7,10 = its shared edge


def structural_pairs():
    S = set(tuple(sorted(e)) for e in A_EDGES)
    B_EDGES = [(2, 3), (2, 7), (2, 10), (3, 7), (3, 10), (7, 10),
               (6, 2), (6, 7), (6, 10), (3, 11), (7, 11), (10, 11)]
    for e in B_EDGES:
        S.add(tuple(sorted(e)))
    S.add(tuple(sorted((3, 4))))            # the contradiction edge
    return S


def gadget_B(pts6, pc):
    """All rigid placements of gadget B whose outer path starts at pts6 and
    whose third vertex is pc (|pts6-pc| = L)."""
    out = []
    # centre m: |m - pts6| = |m - pc| = R_CIRCLE  -> two choices
    mid = (pts6 + pc) / 2
    axis = pc - pts6
    axis = axis / np.linalg.norm(axis)
    h = math.sqrt(R_CIRCLE ** 2 - (np.linalg.norm(pc - pts6) / 2.0) ** 2)
    tmp = np.array([1.0, 0.0, 0.0])
    if abs(axis @ tmp) > 0.9:
        tmp = np.array([0.0, 1.0, 0.0])
    e1 = np.cross(axis, tmp)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(axis, e1)
    for sgn in (+1.0, -1.0):
        m = mid + sgn * h * e1
        u = (pts6 - m) / R_CIRCLE
        n = np.cross(pts6 - m, pc - m)
        n /= np.linalg.norm(n)
        v = np.cross(n, u)
        # direction of travel around the circle, fixed by where pc sits
        w = (pc - m) / R_CIRCLE
        ang = math.atan2(w @ v, w @ u)
        dsign = 1.0 if ang > 0 else -1.0
        b = m + R_CIRCLE * (math.cos(STEP) * u + dsign * math.sin(STEP) * v)
        d = m + R_CIRCLE * (math.cos(3 * STEP) * u
                            + dsign * math.sin(3 * STEP) * v)
        for nsign in (+1.0, -1.0):
            out.append(dict(b=b, c=pc, d=d,
                            p7=m + nsign * n / 2, p10=m - nsign * n / 2))
    return out


def assemble(alpha, variant):
    """alpha : azimuth of gadget B's arm on the cone around the arm 6->4."""
    p6 = np.array(A[6])
    p4 = np.array(A[4])
    w_hat = (p4 - p6) / np.linalg.norm(p4 - p6)
    tmp = np.array([0.0, 0.0, 1.0])
    if abs(w_hat @ tmp) > 0.9:
        tmp = np.array([0.0, 1.0, 0.0])
    e1 = np.cross(w_hat, tmp)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(w_hat, e1)
    theta0 = math.acos(13.0 / 16.0)            # angle at 6 between the arms
    w = (math.cos(theta0) * w_hat
         + math.sin(theta0) * (math.cos(alpha) * e1 + math.sin(alpha) * e2))
    pc = p6 + L * w
    variants = gadget_B(p6, pc)
    B = variants[variant]
    pts = dict(A)
    pts.update({2: tuple(B["b"]), 3: tuple(B["c"]), 7: tuple(B["p7"]),
                10: tuple(B["p10"]), 11: tuple(B["d"])})
    return pts


def analyse(pts):
    P = np.array([pts[l] for l in LABELS])
    D = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=-1)
    S = structural_pairs()
    unit = []
    below = []
    mind = 9.0
    worst = None
    for i, j in itertools.combinations(range(len(LABELS)), 2):
        d = D[i, j]
        key = tuple(sorted((LABELS[i], LABELS[j])))
        if abs(d - 1.0) < 1e-7:
            unit.append(key)
        if key not in S:
            if d < mind:
                mind = d
                worst = key
        elif abs(d - 1.0) > 1e-7:
            below.append((key, d))
    idx = {l: i for i, l in enumerate(LABELS)}
    adj = [[] for _ in LABELS]
    for a, b in unit:
        adj[idx[a]].append(idx[b])
        adj[idx[b]].append(idx[a])
    chi, lb, _ = core.chromatic_number(adj, upper_known=7)
    return mind, worst, unit, chi, P, below


def main():
    print("=" * 74)
    print("THE ONE-POINT SPLICE: an 11-vertex 5-chromatic MARBLE graph?")
    print("=" * 74)
    N = 3600
    best = None
    for v in range(4):
        for i in range(N):
            alpha = 2 * math.pi * i / N
            pts = assemble(alpha, v)
            mind, worst, unit, chi, P, below = analyse(pts)
            if below:
                continue
            if best is None or mind > best[0]:
                best = (mind, alpha, v, worst, unit, chi, P.copy())
                if mind > 0.7:
                    print("  variant %d  alpha = %8.5f : min non-structural "
                          "= %.9f (worst %s)  chi = %s"
                          % (v, alpha, mind, worst, chi))
    mind, alpha, v, worst, unit, chi, P = best
    print("\n  BEST over the whole family: min non-structural distance = %.12f"
          % mind)
    print("  worst pair %s, chromatic number %s, unit pairs %d"
          % (worst, chi, len(unit)))
    print("  alpha = %.9f rad, variant %d" % (alpha, v))
    ok = mind >= 1.0 and chi == 5
    print("  VALID 5-CHROMATIC MARBLE GRAPH: %s" % ok)
    with open("/home/user/results/splice1.json", "w") as fh:
        json.dump(dict(best_min_nonstructural=mind,
                       worst_pair=list(worst), chi=chi, alpha=alpha,
                       variant=v, valid=bool(ok),
                       coordinates=[[float(x) for x in row] for row in P],
                       labels=LABELS,
                       unit_pairs=[list(e) for e in unit]), fh, indent=1)
    print("  results/splice1.json")


if __name__ == "__main__":
    main()
