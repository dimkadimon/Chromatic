"""
Targeted search for 5-chromatic unit-sphere packings in R^3.

Idea.  A regular tetrahedron of four mutually tangent unit spheres is a K4 in
the contact graph, so in every 4-colouring its four vertices get the four
different colours.  Erecting a second tetrahedron on one of its faces adds a
sphere that is tangent to the three face spheres; that new sphere is forced to
take the colour of the *fourth* (dropped) vertex.  Hence:

    T = {a,b,c,d}  (K4)  and  T' = {a,b,c,p}  (K4)   =>   p == d in every
    4-colouring.

If at any point a forced-equal pair is also tangent, we have a contradiction
and the configuration is 5-chromatic.  The search below grows such tetrahedral
chains (each new tetrahedron may be erected on any face of any existing
tetrahedron, or on any triangular face of the contact graph), always keeping
all pairwise distances >= 1 so the result is a genuine packing of unit balls.
"""

import math
import numpy as np

from . import core

TOL = 1e-7


class DSU:
    def __init__(self):
        self.p = {}

    def find(self, x):
        self.p.setdefault(x, x)
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[ra] = rb


def tri_apices(A, B, C):
    n = np.cross(B - A, C - A)
    n /= np.linalg.norm(n)
    cen = (A + B + C) / 3.0
    h = math.sqrt(2.0 / 3.0)
    return cen + h * n, cen - h * n


def triangles(adj):
    out = []
    n = len(adj)
    for i in range(n):
        for j in adj[i]:
            if j <= i:
                continue
            common = set(adj[i]) & set(adj[j])
            for k in sorted(common):
                if k > j:
                    out.append((i, j, k))
    return out


class Packing:
    def __init__(self, pts=None):
        self.pts = [] if pts is None else list(pts)
        self.adj = set()
        self.dsu = DSU()

    def copy(self):
        q = Packing(self.pts)
        q.adj = set(self.adj)
        q.dsu = DSU()
        q.dsu.p = dict(self.dsu.p)
        return q

    # ---------------------------------------------------------------- add
    def try_add(self, p, forced_with=None):
        """Return (new_packing, contradiction) or (None, False) if invalid."""
        if len(self.pts):
            P = np.array(self.pts)
            d = np.linalg.norm(P - p, axis=1)
            if d.min() < 1.0 - 1e-9:
                return None, False
            nbrs = [i for i in range(len(self.pts)) if abs(d[i] - 1.0) < TOL]
        else:
            nbrs = []
        q = self.copy()
        idx = len(q.pts)
        q.pts.append(np.asarray(p, float))
        for i in nbrs:
            q.adj.add((min(i, idx), max(i, idx)))
        if forced_with is not None:
            q.dsu.union(idx, forced_with)
        # contradiction check: an edge inside one equality class
        for (u, v) in q.adj:
            if q.dsu.find(u) == q.dsu.find(v):
                return q, True
        return q, False

    # ---------------------------------------------------------------- moves
    def adj_lists(self):
        adjl = [[] for _ in self.pts]
        for (u, v) in self.adj:
            adjl[u].append(v)
            adjl[v].append(u)
        return adjl

    def candidates(self, add_pairs=True, add_singles=True):
        """Yield (point, forced_with) for every legal extension."""
        out = []
        if not self.pts:
            out.append((np.zeros(3), None))
            return out
        adjl = self.adj_lists()
        tris = triangles(adjl)
        for (i, j, k) in tris:
            cen = (self.pts[i] + self.pts[j] + self.pts[k]) / 3.0
            n = np.cross(self.pts[j] - self.pts[i], self.pts[k] - self.pts[i])
            n /= np.linalg.norm(n)
            h = math.sqrt(2.0 / 3.0)
            # existing vertices completing this face to a tetrahedron
            w4 = [w for w in range(len(self.pts))
                  if w not in (i, j, k) and w in adjl[i] and w in adjl[j] and w in adjl[k]]
            if w4:
                for w in w4:
                    side = np.sign(np.dot(self.pts[w] - cen, n))
                    out.append((cen - side * h * n, w))      # forces equality p == w
            else:
                out.append((cen + h * n, None))
                out.append((cen - h * n, None))
        if add_pairs:
            for (u, v) in list(self.adj):
                mid = (self.pts[u] + self.pts[v]) / 2.0
                axis = (self.pts[v] - self.pts[u])
                axis /= np.linalg.norm(axis)
                a = np.array([1.0, 0.0, 0.0])
                if abs(axis @ a) > 0.9:
                    a = np.array([0.0, 1.0, 0.0])
                e1 = np.cross(axis, a)
                e1 /= np.linalg.norm(e1)
                e2 = np.cross(axis, e1)
                r = math.sqrt(1.0 - 0.25)
                for t in (0.0, math.pi / 3, 2 * math.pi / 3, math.pi, 4 * math.pi / 3, 5 * math.pi / 3):
                    out.append((mid + r * (math.cos(t) * e1 + math.sin(t) * e2), None))
        if add_singles:
            for i in range(len(self.pts)):
                for d in ((1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, 0, 0), (0, -1, 0), (0, 0, -1)):
                    out.append((self.pts[i] + np.array(d, float), None))
        return out


def search(max_nodes=4000, depth=6, seed=0, verbose=True):
    rng = np.random.default_rng(seed)
    best = None
    nodes = 0

    def rec(pack, d):
        nonlocal best, nodes
        nodes += 1
        if nodes > max_nodes:
            return None
        adjl = [[] for _ in pack.pts]
        for (u, v) in pack.adj:
            adjl[u].append(v)
            adjl[v].append(u)
        chi = None
        if len(pack.pts) >= 4:
            chi, lb, _ = core.chromatic_number(adjl)
            if chi is not None and (best is None or chi > best[0]):
                best = (chi, pack.copy())
                if verbose:
                    print("   chi=%s at depth %d, n=%d, edges=%d" %
                          (chi, d, len(pack.pts), len(pack.adj)), flush=True)
        if d >= depth:
            return None
        cands = pack.candidates()
        rng.shuffle(cands)
        for (p, forced) in cands:
            q, contra = pack.try_add(p, forced)
            if q is None:
                continue
            if contra:
                return q
            r = rec(q, d + 1)
            if r is not None:
                return r
        return None

    start = Packing()
    win = rec(start, 0)
    return win, best, nodes
