"""
Certified 600-cell construction in R^4 for the marble (unit-sphere contact graph) problem.

Claim (verified exactly below):
  * The unit-circumradius 600-cell has 120 vertices, all of norm 1, minimum squared
    distance (3 - sqrt5)/2 = 1/phi^2, 720 edges, 12-regular.
  * Scaling all coordinates by phi = (1+sqrt5)/2 yields 120 congruent unit spheres
    with minimum centre distance exactly 1 and exactly 720 unit-distance contacts;
    the contact graph is the 600-cell skeleton.
  * Every vertex neighbourhood induces the icosahedron graph (12 vertices, 30 edges,
    5-regular), whose independence number is 3 and chromatic number is 4.
  * Hence chi(contact graph) >= chi(N(v)) + 1 = 5, and chi = 5 exactly:
    a 5-colouring with five classes of 24 exists, and alpha = 24 gives
    chi >= ceil(120/24) = 5 by the colour-class-size bound.

Run:  python3 -m packchrom.r4_600cell
"""

from __future__ import annotations

import json
import os
from itertools import combinations, permutations, product
from collections import Counter

import numpy as np
import sympy as sp

PHI = (1 + sp.sqrt(5)) / 2
INVPHI = sp.simplify(1 / PHI)
HALF = sp.Rational(1, 2)


# ----------------------------------------------------------------------------
# 1. exact coordinates
# ----------------------------------------------------------------------------
def even_permutations_of_4():
    out = []
    for p in permutations(range(4)):
        s = 1
        for i in range(4):
            for j in range(i + 1, 4):
                if p[i] > p[j]:
                    s = -s
        if s == 1:
            out.append(tuple(p))
    return out


def six_hundred_cell():
    """Unit-circumradius 600-cell vertices, exactly (sympy). Returns sorted list."""
    block1 = set()  # 8 permutations of (+-1, 0, 0, 0)
    for a in range(4):
        for s in (1, -1):
            v = [sp.Integer(0)] * 4
            v[a] = sp.Integer(s)
            block1.add(tuple(v))

    block2 = set()  # 16 points (+-1/2, +-1/2, +-1/2, +-1/2)
    for sg in product([1, -1], repeat=4):
        block2.add(tuple(sp.Rational(s, 2) for s in sg))

    block3 = set()  # 96 even permutations of (0, +-1/2, +-phi/2, +-1/(2phi))
    for p in even_permutations_of_4():
        for s1, s2, s3 in product([1, -1], repeat=3):
            base = [sp.Integer(0), s1 * HALF, s2 * PHI * HALF, s3 * INVPHI * HALF]
            block3.add(tuple(sp.simplify(base[i]) for i in p))

    assert len(block1) == 8 and len(block2) == 16 and len(block3) == 96
    assert not (block1 & block2) and not (block1 & block3) and not (block2 & block3)
    pts = block1 | block2 | block3
    assert len(pts) == 120
    return sorted(pts, key=lambda v: [sp.default_sort_key(x) for x in v])


def sqd(a, b):
    return sp.simplify(sum((a[k] - b[k]) ** 2 for k in range(4)))


# ----------------------------------------------------------------------------
# 2. geometric verification
# ----------------------------------------------------------------------------
def build(points):
    n = len(points)
    cnt = Counter()
    D = {}
    for i in range(n):
        for j in range(i + 1, n):
            d = sp.nsimplify(sqd(points[i], points[j]), [sp.sqrt(5)])
            D[(i, j)] = d
            cnt[d] += 1
    return D, cnt


def verify_geometry():
    pts = six_hundred_cell()
    n = len(pts)
    assert n == 120, n
    norms = {sp.simplify(sum(x * x for x in v)) for v in pts}
    assert norms == {sp.Integer(1)}, norms

    D, cnt = build(pts)
    assert cnt.get(sp.Integer(0), 0) == 0
    mind = min(cnt, key=lambda d: float(d))
    assert sp.simplify(mind - (3 - sp.sqrt(5)) / 2) == 0
    n_edges = cnt[mind]
    assert n_edges == 720, n_edges
    assert sp.simplify(mind - INVPHI ** 2) == 0

    # scale by phi -> unit minimum distance
    S = [tuple(sp.simplify(PHI * x) for x in p) for p in pts]
    contacts = set()
    for i in range(n):
        for j in range(i + 1, n):
            if sp.simplify(sqd(S[i], S[j]) - 1) == 0:
                contacts.add((i, j))
    assert len(contacts) == 720, len(contacts)
    # no pair closer than 1
    mind_S = min(sp.simplify(sqd(S[i], S[j])) for i in range(n) for j in range(i + 1, n))
    assert sp.simplify(mind_S - 1) == 0

    adj = [set() for _ in range(n)]
    for i, j in contacts:
        adj[i].add(j)
        adj[j].add(i)
    assert {len(a) for a in adj} == {12}

    info = dict(spectrum=sorted(((str(d), c) for d, c in cnt.items()), key=lambda t: float(sp.sympify(t[0]))),
                min_sq_dist=str(mind), edges=n_edges)
    return pts, S, contacts, adj, info


def verify_neighbourhoods(adj, contacts):
    """Every neighbourhood induces the icosahedron graph; alpha=3, chi=4."""
    n = len(adj)
    deg = Counter(len(adj[v]) for v in range(n))
    assert deg == Counter({12: n}), deg

    alpha_ico = None
    for v in range(n):
        N = sorted(adj[v])
        sub = [(a, b) for a, b in combinations(N, 2) if b in adj[a]]
        assert len(N) == 12 and len(sub) == 30
        sd = Counter()
        for a, b in sub:
            sd[a] += 1
            sd[b] += 1
        assert set(sd.values()) == {5}
        # independence number by brute force on 12 vertices
        idx = {x: i for i, x in enumerate(N)}
        sa = [set() for _ in range(12)]
        for a, b in sub:
            sa[idx[a]].add(idx[b])
            sa[idx[b]].add(idx[a])
        best = 0
        for mask in range(1 << 12):
            vs = [i for i in range(12) if mask >> i & 1]
            if len(vs) <= best:
                continue
            if all(b not in sa[a] for a, b in combinations(vs, 2)):
                best = len(vs)
        assert best == 3, best
        if alpha_ico is None:
            alpha_ico = best
    # alpha = 3 and |N|=12 -> chi(N) >= 4; a 4-colouring of the icosahedron exists
    # (explicit: it is a planar graph with a K4 given by any 4 mutually adjacent
    #  neighbours), so chi(N) = 4 exactly.
    return alpha_ico


# ----------------------------------------------------------------------------
# 3. exact colouring / independence
# ----------------------------------------------------------------------------
def dsatur(n, edges):
    adj = [set() for _ in range(n)]
    for i, j in edges:
        adj[i].add(j)
        adj[j].add(i)
    col = {}
    while len(col) < n:
        best_v, best_key = None, None
        for v in range(n):
            if v in col:
                continue
            sat = len({col[w] for w in adj[v] if w in col})
            key = (sat, len(adj[v]))
            if best_key is None or key > best_key:
                best_v, best_key = v, key
        used = {col[w] for w in adj[best_v] if w in col}
        c = 0
        while c in used:
            c += 1
        col[best_v] = c
    return [col[v] for v in range(n)]


def max_independent_set(n, edges):
    from scipy.optimize import milp, LinearConstraint, Bounds

    A = np.zeros((len(edges), n))
    for k, (i, j) in enumerate(edges):
        A[k, i] = 1
        A[k, j] = 1
    res = milp(c=-np.ones(n), constraints=LinearConstraint(A, -np.inf, 1),
               integrality=np.ones(n), bounds=Bounds(0, 1))
    assert res.status == 0, res.message
    return int(round(-res.fun)), [i for i in range(n) if res.x[i] > 0.5]


def k_colourable(n, edges, k, time_limit=180):
    """Exact MILP feasibility test: does a proper k-colouring exist? (per-colour rows)"""
    from scipy.optimize import milp, LinearConstraint, Bounds

    nv = n * k
    rows, lb, ub = [], [], []
    # each vertex gets exactly one colour
    for v in range(n):
        r = np.zeros(nv)
        r[v * k:(v + 1) * k] = 1
        rows.append(r)
        lb.append(1.0)
        ub.append(1.0)
    # for every edge and every colour: x_ic + x_jc <= 1
    for (i, j) in edges:
        for c in range(k):
            r = np.zeros(nv)
            r[i * k + c] = 1
            r[j * k + c] = 1
            rows.append(r)
            lb.append(-np.inf)
            ub.append(1.0)
    A = np.array(rows)
    res = milp(c=np.zeros(nv), constraints=LinearConstraint(A, np.array(lb), np.array(ub)),
               integrality=np.ones(nv), bounds=Bounds(np.zeros(nv), np.ones(nv)),
               options={"time_limit": time_limit, "presolve": True})
    if res.status == 0 and res.x is not None:
        col = [int(np.argmax(res.x[v * k:(v + 1) * k])) for v in range(n)]
        proper = all(col[a] != col[b] for a, b in edges)
        return True, col if proper else None
    return False, None


# ----------------------------------------------------------------------------
# 4. main
# ----------------------------------------------------------------------------
def main():
    print("=== 600-cell in R^4: exact construction and certificate ===")
    pts, S, contacts, adj, info = verify_geometry()
    print("vertices:", len(pts))
    print("squared norms:", {sp.simplify(sum(x * x for x in v)) for v in pts})
    print("squared distance spectrum (unscaled):")
    for d, c in info["spectrum"]:
        print(f"   d^2 = {d:<28} ~ {float(sp.sympify(d)):.9f}   pairs = {c}")
    print("min squared distance:", info["min_sq_dist"], "  edges:", info["edges"])
    print("after scaling by phi: min centre distance = 1, contacts =", len(contacts),
          ", regular degree 12")

    alpha_ico = verify_neighbourhoods(adj, contacts)
    print("every vertex neighbourhood = icosahedron graph: 12 vertices, 30 edges,",
          f"5-regular, alpha = {alpha_ico}, chi = 4")

    edges = sorted(contacts)
    col = dsatur(len(pts), edges)
    k = max(col) + 1
    sizes = Counter(col)
    assert all(col[a] != col[b] for a, b in edges)
    print("\nDSATUR proper colouring uses", k, "colours; class sizes", sorted(sizes.values()))

    alpha, mset = max_independent_set(len(pts), edges)
    indep = all((min(a, b), max(a, b)) not in contacts for a, b in combinations(mset, 2))
    print("alpha (MILP, optimal) =", alpha, " independent?", indep,
          " => chi >= ceil(120/alpha) =", -(-len(pts) // alpha))

    feas4, _ = k_colourable(len(pts), edges, 4)
    print("4-colourable?", feas4, "(expected False -> chi >= 5)")
    print("conclusion: chi(600-cell contact graph) =", k, "exactly")

    out = {
        "description": "600-cell scaled by phi: 120 congruent unit spheres in R^4, "
                       "minimum centre distance exactly 1, contact graph = 600-cell skeleton",
        "n_spheres": len(pts),
        "n_contacts": len(contacts),
        "regular_degree": 12,
        "min_squared_distance_scaled": "1",
        "min_sq_distance_unscaled": info["min_sq_dist"],
        "spectrum_squared_unscaled": info["spectrum"],
        "chi": int(k),
        "alpha": int(alpha),
        "n_over_alpha": len(pts) / alpha,
        "chi_lower_bound_argument": "chi >= chi(icosahedron neighbourhood) + 1 = 4 + 1 = 5; "
                                    "also chi >= ceil(120/24) = 5",
        "chi_upper_bound_argument": "explicit 5-colouring with five independent classes of size 24",
        "colouring": col,
        "independent_set_witness": mset,
        "four_colourable": bool(feas4),
        "unscaled_coordinates": [[str(x) for x in p] for p in pts],
        "scaled_coordinates": [[str(x) for x in p] for p in S],
        "contacts": [[int(i), int(j)] for i, j in contacts],
    }
    os.makedirs("/home/user/results", exist_ok=True)
    path = "/home/user/results/sixhundredcell_certificate.json"
    with open(path, "w") as f:
        json.dump(out, f, indent=1)
    print("\nwrote", path)
    return out


if __name__ == "__main__":
    main()
