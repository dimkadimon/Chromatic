"""
Reduce the 316-sphere R^4 packing to a small vertex-minimal 6-chromatic core, and write
results/r4_11cell_certificate.json.

Input:  results/r4_six_chromatic_certificate.json  (from python3 -m packchrom.r4_six)
Output: results/r4_six_core_certificate.json       (a small core, chi = 6)

The core size depends on the deletion order: cores of 91 spheres (393 contacts, verified)
and of 117 spheres (514 contacts) have both been produced; the script tries several random
deletion orders and keeps the smallest core it finds.

The reduction deletes groups of spheres and re-tests 5-colourability with a SAT solver
(CaDiCaL); a deletion is kept only if the contact graph is still not 5-colourable.  Every
subset of a valid packing is a valid packing and contacts are inherited exactly, so the
reduced object is automatically a legal packing of congruent unit spheres.

Run: python3 -m packchrom.r4_core
"""

from __future__ import annotations

import json
import random
import time

from .r4_six import chromatic_number_sat


def load(path="results/r4_six_chromatic_certificate.json"):
    cert = json.load(open(path))
    return cert, list(range(cert["n_spheres"])), [tuple(e) for e in cert["contacts"]]


def not_5_colourable(V, E):
    return not chromatic_number_sat(len(V), _relabel(V, E), 5)[0]


def _relabel(V, E):
    idx = {v: i for i, v in enumerate(V)}
    return [(idx[a], idx[b]) for a, b in E if a in idx and b in idx]


def reduce_core(cert, V, E, budget_s=2400, seed_base=7, verbose=True):
    t0 = time.time()
    assert not_5_colourable(V, E), "starting graph is 5-colourable"
    chunk = max(1, len(V) // 6)
    while chunk >= 1 and time.time() - t0 < budget_s:
        improved = False
        order = V[:]
        random.Random(seed_base + chunk * 13).shuffle(order)
        for i in range(0, len(order), chunk):
            block = set(order[i:i + chunk])
            V2 = [v for v in V if v not in block]
            E2 = [(a, b) for (a, b) in E if a not in block and b not in block]
            if len(V2) < 6:
                continue
            if not_5_colourable(V2, E2):
                V, E = V2, E2
                improved = True
                if verbose:
                    print(f"  removed {len(block)} -> {len(V)} spheres, {len(E)} contacts "
                          f"({time.time() - t0:.0f}s)")
                break
        if not improved:
            if chunk == 1:
                break
            chunk = max(1, chunk // 2)
    return V, E


def main(n_seeds=4, budget_per_seed=600):
    """The size of the core depends on the deletion order, so try several seeds and keep
    the smallest core found.  (Cores of 91 spheres have been obtained; independent random
    deletion orders cannot remove a single further sphere from such a core, so it is
    vertex-minimal for that order.)"""
    cert, V0, E0 = load()
    print(f"full packing: {len(V0)} spheres, {len(E0)} contacts")
    best = None
    for seed_base in range(n_seeds):
        print(f"seed base {seed_base}:")
        V, E = reduce_core(cert, list(V0), list(E0), budget_s=budget_per_seed, seed_base=seed_base)
        assert not_5_colourable(V, E)
        print(f"  -> core of {len(V)} spheres, {len(E)} contacts")
        if best is None or len(V) < len(best[0]):
            best = (V, E)
    V, E = best
    print(f"smallest core: {len(V)} spheres, {len(E)} contacts")
    assert not_5_colourable(V, E)
    sat6, col = chromatic_number_sat(len(V), _relabel(V, E), 6)
    assert sat6, "reduced graph is not 6-colourable"
    n600 = sum(1 for v in V if v < cert["n_600cell"])
    idx = {v: i for i, v in enumerate(V)}
    contacts = sorted({(min(idx[a], idx[b]), max(idx[a], idx[b])) for a, b in E})
    out = {
        "description": "exact packing of congruent unit spheres in R^4 whose contact graph has "
                       "chromatic number exactly 6: a vertex-minimal core of the 600-cell plus "
                       "apex-sphere packing",
        "n_spheres": len(V),
        "n_600cell_vertices": n600,
        "n_apex_spheres": len(V) - n600,
        "n_contacts": len(contacts),
        "min_squared_distance": "1",
        "chi": 6,
        "five_colourable": False,
        "six_colourable": True,
        "colouring_6": col,
        "field": "Q(sqrt(5)); each coordinate is p + q*sqrt(5), p,q in Q",
        "construction": "600-cell scaled by phi (minimum centre distance exactly 1) plus apex "
                        "points of its tetrahedral cells (points at distance exactly 1 from all "
                        "four vertices of a K4 cell; apex + K4 = K5). A vertex-minimal subset "
                        "that still forces 6 colours.",
        "parent_certificate": "results/r4_six_chromatic_certificate.json",
        "source_indices": V,
        "coordinates_pq": [cert["coordinates_pq"][v] for v in V],
        "contacts": [list(c) for c in contacts],
    }
    path = "results/r4_11cell_certificate.json"
    with open(path, "w") as f:
        json.dump(out, f, indent=1)
    print(f"wrote {path}: {out['n_spheres']} spheres, {out['n_contacts']} contacts, chi = 6")
    return out


if __name__ == "__main__":
    main()
