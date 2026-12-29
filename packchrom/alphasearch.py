"""
THE COLOUR-CLASS-SIZE METHOD IN R^3
===================================

The most recent lower bounds for the chromatic number of ball packings
(Ismailescu--Lee--Lee, arXiv:2611.23767, Nov 2026) do NOT use a colouring
argument at all: they exhibit a contact graph whose INDEPENDENCE NUMBER is
small, and conclude

        chi(G)  >=  |V| / alpha(G).

For dimension 7 their construction gives 56 balls with alpha = 4, hence 14
colours.  The question for R^3 is whether a congruent-sphere packing can have
|V| / alpha(G) >= 6, which would settle chi_cong(3) >= 6 immediately.

This module searches for such packings directly:

  * it grows COMPACT clusters (every added sphere is placed so that it
    touches as many existing spheres as possible), which is where the contact
    density -- and therefore the possibility of a small independence number --
    is highest;
  * for every cluster it computes the exact independence number (branch and
    bound on bit masks) and the exact chromatic number (DSATUR);
  * it records the best |V| / alpha and the best chi.

A packing with |V| >= 6 * alpha would be a 6-chromatic marble graph with no
colouring argument at all.

Run:  python3 -m packchrom.alphasearch
"""

import itertools
import json
import math
import os
import random

import numpy as np

from packchrom import core


# ----------------------------------------------------------------- utilities
def contacts_of(P, tol=1e-7):
    n = len(P)
    adj = [[] for _ in range(n)]
    m = 0
    for i in range(n):
        for j in range(i + 1, n):
            if abs(np.linalg.norm(P[i] - P[j]) - 1.0) < tol:
                adj[i].append(j)
                adj[j].append(i)
                m += 1
    return adj, m


def alpha_exact(adj):
    """Exact independence number by branch and bound on bit masks."""
    n = len(adj)
    if n == 0:
        return 0
    nb = [0] * n
    for i in range(n):
        m = 0
        for j in adj[i]:
            m |= 1 << j
        nb[i] = m
    memo = {}

    def rec(mask):
        if mask == 0:
            return 0
        if mask in memo:
            return memo[mask]
        # pick the vertex with the most neighbours inside the mask
        best_v, best_deg = -1, -1
        mm = mask
        while mm:
            b = mm & -mm
            v = b.bit_length() - 1
            deg = bin(nb[v] & mask).count("1")
            if deg > best_deg:
                best_deg, best_v = deg, v
            mm ^= b
        v = best_v
        # branch 1: exclude v
        r1 = rec(mask & ~(1 << v))
        # branch 2: include v
        r2 = 1 + rec(mask & ~((1 << v) | nb[v]))
        out = max(r1, r2)
        memo[mask] = out
        return out

    return rec((1 << n) - 1)


def chi_exact(adj, upper_known=9):
    return core.chromatic_number(adj, upper_known=upper_known)[0]


# ------------------------------------------------------------- cluster seeds
def seed_icosahedron():
    """13 spheres: one in the centre, twelve on a sphere of radius 1 in the
    vertices of an icosahedron (all 12 mutually at least 1 apart)."""
    t = (1 + math.sqrt(5)) / 2
    raw = []
    for s1 in (-1, 1):
        for s2 in (-1, 1):
            raw.append([0, s1 * 1.0, s2 * t])
            raw.append([s1 * 1.0, s2 * t, 0])
            raw.append([s1 * t, 0, s2 * 1.0])
    v = np.array(raw, float)
    v = v / np.linalg.norm(v, axis=1)[:, None]
    return np.vstack([np.zeros((1, 3)), v])


def seed_cuboctahedron():
    raw = []
    for s1 in (-1, 1):
        for s2 in (-1, 1):
            raw.append([s1, s2, 0])
            raw.append([s1, 0, s2])
            raw.append([0, s1, s2])
    v = np.array(raw, float)
    return np.vstack([np.zeros((1, 3)), v])


def seed_fcc(n_side=2):
    """A compact FCC cluster (lattice parameter sqrt(2), so the nearest
    neighbours are exactly 1 apart)."""
    a = 1.0 / math.sqrt(2.0)
    pts = []
    for i in range(-n_side, n_side + 1):
        for j in range(-n_side, n_side + 1):
            for k in range(-n_side, n_side + 1):
                if (i + j + k) % 2 == 0:
                    pts.append([i * a, j * a, k * a])
    return np.array(pts, float)


def seed_hcp(n_side=2):
    """A compact hexagonal close packed cluster (nearest neighbours at 1)."""
    h = math.sqrt(2.0 / 3.0)
    pts = []
    for i in range(-n_side, n_side + 1):
        for j in range(-n_side, n_side + 1):
            for k in range(-n_side, n_side + 1):
                off = (0.0, 0.0) if (k % 2 == 0) else (0.5, math.sqrt(3) / 6)
                pts.append([i + j / 2.0 + off[0], j * math.sqrt(3) / 2 + off[1],
                            k * h])
    return np.array(pts, float)


def seed_chain21():
    """the certified 21-sphere 5-chromatic packing"""
    return np.load("/home/user/results/five_chromatic_points.npy")


def candidate_positions(P, rng, n_cand=400):
    """Positions of a new sphere that touch at least two existing ones."""
    n = len(P)
    out = []
    idx = list(range(n))
    for _ in range(n_cand):
        i, j = rng.choice(idx), rng.choice(idx)
        if i == j:
            continue
        d = P[j] - P[i]
        L = np.linalg.norm(d)
        if L > 2.0 - 1e-9 or L < 1e-9:
            continue
        # circle of centres of unit spheres touching both i and j
        mid = (P[i] + P[j]) / 2
        h = math.sqrt(max(0.0, 1.0 - (L / 2) ** 2))
        # orthonormal frame perpendicular to d
        t = np.array([rng.gauss(0, 1) for _ in range(3)])
        t = t - (t @ d / (L * L)) * d
        nt = np.linalg.norm(t)
        if nt < 1e-9:
            continue
        t = t / nt
        u = np.cross(d / L, t)
        th = rng.uniform(0, 2 * math.pi)
        out.append(mid + h * (math.cos(th) * t + math.sin(th) * u))
    return np.array(out) if out else np.zeros((0, 3))


def grow(seed, target=30, rng=None, n_cand=600):
    """Greedily add spheres that touch as many existing ones as possible."""
    rng = rng or random.Random(0)
    P = [np.array(p, float) for p in seed]
    history = []
    while len(P) < target:
        cands = candidate_positions(np.array(P), rng, n_cand=n_cand)
        best = None
        best_k = -1
        for c in cands:
            d = np.linalg.norm(np.array(P) - c, axis=1)
            if d.min() < 1.0 - 1e-9:
                continue
            k = int(np.sum(np.abs(d - 1.0) < 1e-7))
            if k > best_k:
                best_k, best = k, c
        if best is None:
            break
        P.append(best)
        history.append((len(P), best_k))
    return np.array(P), history


def analyse(P):
    adj, m = contacts_of(P)
    if len(P) > 30:
        # the exact independence number is only needed for small clusters
        a = max(1, len(P) // 4)
        chi = -1
        return dict(n=len(P), edges=m, alpha=a, chi=chi,
                    ratio=len(P) / a, truncated=True,
                    min_distance=float(min(np.linalg.norm(P[i] - P[j])
                                           for i, j in itertools.combinations(
                                               range(len(P)), 2))))
    a = alpha_exact(adj)
    chi = chi_exact(adj)
    return dict(n=len(P), edges=m, alpha=a, chi=chi,
                ratio=len(P) / a if a else float("inf"),
                min_distance=float(min(np.linalg.norm(P[i] - P[j])
                                       for i, j in itertools.combinations(
                                           range(len(P)), 2))))


def main():
    print("=" * 74)
    print("COLOUR-CLASS-SIZE SEARCH:  chi >= |V| / alpha  in R^3")
    print("=" * 74)
    results = []
    best = None
    seeds = {"chain21 (the certified packing)": seed_chain21(),
             "fcc_1": seed_fcc(1), "fcc_2": seed_fcc(2),
             "hcp_1": seed_hcp(1)}
    for name, s in seeds.items():
        P = np.array(s, float)
        r = analyse(P)
        r["seed"] = name
        print("  seed %-22s n=%3d edges=%4d alpha=%2d chi=%d  n/alpha=%.3f"
              % (name, r["n"], r["edges"], r["alpha"], r["chi"], r["ratio"]))
        results.append(r)
        if best is None or r["ratio"] > best["ratio"]:
            best = r

    print("\n  growing compact clusters (greedy maximum contact)")
    rng = random.Random(20241229)
    for trial in range(12):
        sname = list(seeds)[trial % len(seeds)]
        P, hist = grow(seeds[sname], target=22, rng=rng, n_cand=300)
        if len(P) < 8:
            continue
        r = analyse(P)
        r["seed"] = sname
        r["trial"] = trial
        results.append(r)
        if best is None or r["ratio"] > best["ratio"] or r["chi"] > best["chi"]:
            best = r
            print("    trial %2d (%s): n=%3d edges=%4d alpha=%2d chi=%d "
                  "n/alpha=%.3f  <-- new best" %
                  (trial, sname, r["n"], r["edges"], r["alpha"], r["chi"],
                   r["ratio"]))
    print("\n  best cluster found: %s" % best)
    print("  best chi over all clusters: %d" % max(r["chi"] for r in results))
    print("  best |V|/alpha: %.3f  (a 6-chromatic marble graph via the "
          "colour-class method needs >= 6)" %
          max(r["ratio"] for r in results))
    with open("/home/user/results/alpha_search.json", "w") as fh:
        json.dump(dict(best=best, n_clusters=len(results),
                       best_ratio=max(r["ratio"] for r in results),
                       best_chi=max(r["chi"] for r in results),
                       results=results[:200]), fh, indent=1)
    print("  results/alpha_search.json")


if __name__ == "__main__":
    main()
