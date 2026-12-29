"""
The 47-vertex 6-chromatic unit-distance graph of de Grey & Haugstrup (2022),
with the explicit coordinates published on MathOverflow 4509123.

Question answered here: is the point set a *packing* of unit spheres, i.e. is
every pairwise distance >= 1?  A unit-distance graph only guarantees that the
non-adjacent pairs are at distance != 1; for an equal-sphere packing they must
be strictly greater than 1.
"""

import re

import numpy as np

BASE = "/home/user/external/se_body.txt"

NAMES = ([chr(ord('A') + i) for i in range(11)] +
         ["Q_%d" % i for i in range(1, 10)] +
         ["R_%d" % i for i in range(1, 10)] +
         ["U_%d" % i for i in range(1, 10)] +
         ["T_%d" % i for i in range(1, 10)])


def load():
    txt = open(BASE, encoding="utf-8", errors="replace").read()
    pts = {}
    marks = [(m.group(1), m.start(), m.end())
             for m in re.finditer(r"([A-Z](?:_\d+)?)\s*:", txt)]
    for k, (name, s0, e0) in enumerate(marks):
        s1 = marks[k + 1][1] if k + 1 < len(marks) else len(txt)
        seg = txt[e0:s1]
        groups = re.findall(r"\(([^()]*)\)", seg)
        for g in reversed(groups):
            nums = re.findall(r"[-+]?\d*\.\d+", g)
            if len(nums) >= 3:
                pts[name] = [float(x) for x in nums[:3]]
                break
    # A..K are given symbolically in the post
    import sympy as sp
    r2 = sp.sqrt(2)
    exact = {
        "A": (5 / (3 * r2), 0, 0),
        "B": (0, 5 / (3 * r2), 0),
        "C": (0, 0, 5 / (3 * r2)),
        "D": (2 * r2 / 9, 2 * r2 / 9, -5 / (9 * r2)),
        "E": (2 * r2 / 9, -5 / (9 * r2), 2 * r2 / 9),
        "F": (-5 / (9 * r2), 2 * r2 / 9, 2 * r2 / 9),
        "G": (2 * r2 / 3, 2 * r2 / 3, 1 / (3 * r2)),
        "H": (2 * r2 / 3, 1 / (3 * r2), 2 * r2 / 3),
        "I": (1 / (3 * r2), 2 * r2 / 3, 2 * r2 / 3),
        "J": (1 / (3 * r2), 1 / (3 * r2), 1 / (3 * r2)),
        "K": (7 / (9 * r2), 7 / (9 * r2), 7 / (9 * r2)),
    }
    for k, v in exact.items():
        pts[k] = [float(sp.N(c)) for c in v]
    order = [n for n in NAMES if n in pts]
    return order, np.array([pts[n] for n in order])


def load_edges(txt):
    i = txt.find("The 146 edges:")
    body = txt[i:]
    body = body[body.find("{", body.find("{")):]
    pairs = re.findall(r"\{\s*([A-Z](?:_\d+)?)\s*,\s*([A-Z](?:_\d+)?)\s*\}", body)
    return [(a, b) for a, b in pairs]


def main():
    txt = open(BASE, encoding="utf-8", errors="replace").read()
    order, P = load()
    print("vertices parsed:", len(order))
    edges = load_edges(txt)
    print("edges parsed   :", len(edges))
    idx = {n: i for i, n in enumerate(order)}

    D = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=-1)
    iu = np.triu_indices(len(P), 1)
    d = D[iu]
    print()
    print("min pairwise distance : %.12f" % d.min())
    print("max pairwise distance : %.12f" % d.max())
    unit = np.abs(d - 1.0) < 1e-7
    print("pairs at distance 1   : %d" % int(unit.sum()))
    below = d[(d < 1.0 - 1e-9)]
    print("pairs BELOW 1 (overlap): %d" % len(below))
    if len(below):
        vals = np.sort(d)[:12]
        print("  smallest distances:", np.round(vals, 8))
    # is the given edge list exactly the unit-distance graph?
    listed = set()
    for a, b in edges:
        if a in idx and b in idx:
            listed.add((min(idx[a], idx[b]), max(idx[a], idx[b])))
    computed = set()
    for k, (i, j) in enumerate(zip(*iu)):
        if unit[k]:
            computed.add((i, j))
    print()
    print("listed edges == computed unit pairs:", listed == computed)
    print("  listed but not unit:", len(listed - computed), " computed but not listed:", len(computed - listed))
    if listed - computed:
        for e in list(listed - computed)[:8]:
            print("   ", order[e[0]], order[e[1]], "d=%.9f" % D[e[0], e[1]])
    # chromatic number of the unit-distance graph
    import sys
    sys.path.insert(0, "/home/user")
    from packchrom import core
    adj = [[] for _ in range(len(P))]
    for (i, j) in computed:
        adj[i].append(j); adj[j].append(i)
    chi, lb, cert = core.chromatic_number(adj)
    print()
    print("chromatic number of the unit-distance graph : %s  (lower bound %s)" % (chi, lb))
    print("IS IT A VALID PACKING (all distances >= 1)?  ->", bool(d.min() >= 1.0 - 1e-9))
    np.save("/home/user/results/dgh47_pts.npy", P)
    with open("/home/user/results/dgh47_names.txt", "w") as fh:
        fh.write("\n".join(order))


if __name__ == "__main__":
    main()
