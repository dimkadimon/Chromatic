"""
Beam search for unit-sphere packings in R^3 with a high-chromatic contact graph.

Moves (all keep every pairwise distance >= 1, so the result is a packing):
  * erect a regular tetrahedron on a triangular face of the contact graph
    (this creates a K4 and forces the new sphere to take the colour of the
    dropped sphere in every 4-colouring),
  * add a sphere tangent to two tangent spheres,
  * add a sphere tangent to one existing sphere.

Colour-forcing is tracked with a union-find: when a tetrahedron is erected on
a face whose opposite apex w already exists, the new sphere p must have the
same colour as w in every 4-colouring.  If two tangent spheres ever end up in
the same colour class, the packing is 5-chromatic.
"""

import math
import numpy as np

from . import core
from .tetra_search import Packing, DSU


def state_key(pack):
    return tuple(sorted(tuple(np.round(p, 5)) for p in pack.pts))


def score(pack):
    adjl = pack.adj_lists()
    edges = len(pack.adj)
    # count triangles and K4s (cheap proxies for chromatic difficulty)
    tri = 0
    k4 = 0
    for i in range(len(pack.pts)):
        for j in adjl[i]:
            if j <= i:
                continue
            for k in adjl[i]:
                if k > j and k in adjl[j]:
                    tri += 1
                    for l in adjl[i]:
                        if l > k and l in adjl[j] and l in adjl[k]:
                            k4 += 1
    return edges + 3 * tri + 6 * k4


def beam_search(width=120, depth=14, seconds=600, seed=0, verbose=True):
    import time
    rng = np.random.default_rng(seed)
    t0 = time.time()

    s = 1.0 / (2 * math.sqrt(2))
    seed_pts = [s * np.array([1, 1, 1]), s * np.array([1, -1, -1]),
                s * np.array([-1, 1, -1]), s * np.array([-1, -1, 1])]
    start = Packing(seed_pts)
    for (u, v) in [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]:
        start.adj.add((u, v))
    pop = [start]
    best = None
    wins = []
    it = 0
    while pop and (time.time() - t0) < seconds:
        it += 1
        cand = []
        for pack in pop:
            cands = pack.candidates(add_pairs=True, add_singles=False)
            rng.shuffle(cands)
            for (p, forced) in cands:
                q, contra = pack.try_add(p, forced)
                if q is None:
                    continue
                if contra:
                    wins.append(q)
                    if verbose:
                        print("   *** CONTRADICTION (5-chromatic) found at iteration %d, n=%d"
                              % (it, len(q.pts)), flush=True)
                    continue
                if len(q.pts) > depth:
                    continue
                cand.append(q)
        if not cand:
            break
        # score + dedup
        seen = {}
        for q in cand:
            k = state_key(q)
            if k in seen:
                continue
            seen[k] = q
        ranked = sorted(seen.values(), key=score, reverse=True)[:width]
        pop = ranked
        if pop:
            b = pop[0]
            adjl = b.adj_lists()
            if len(b.pts) <= 22:
                try:
                    chi, lb, _ = core.chromatic_number(adjl, node_limit=400000)
                except Exception:
                    chi = None
                if chi is not None and (best is None or chi > best[0]):
                    best = (chi, b.copy())
                    if verbose:
                        print("   iter %3d: n=%2d edges=%3d score=%4d chi=%s  (%.0fs)"
                              % (it, len(b.pts), len(b.adj), score(b), chi, time.time() - t0), flush=True)
    return best, wins, it
