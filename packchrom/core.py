"""
Core library for the computational study of colouring unit-sphere packings in 3D.

A "packing of unit spheres" = a finite point set P in R^3 with all pairwise
distances >= 1 (so unit balls centred at P have disjoint interiors).
The "contact graph" (tangency graph) has an edge for every pair at distance
exactly 1.  The question: what is the largest chromatic number such a contact
graph can have?   chi_unit(3) = sup over packings of chi(contact graph).

This module provides:
  * contact_graph      - build the tangency graph of a point set
  * chromatic_number   - exact chi by DSATUR branch-and-bound
  * greedy_height_colour - the classical "order by height" greedy colouring
                            that proves the O(9) upper bound
  * degeneracy         - the height-ordering degeneracy (tests the Kertesz /
                            Fejes Toth-Sachs bound of 8 neighbours in an open
                            half space)
"""

import itertools
import math
import numpy as np

# --------------------------------------------------------------------------
# geometry helpers
# --------------------------------------------------------------------------


def dist_matrix(P):
    P = np.asarray(P, dtype=float)
    D = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=-1)
    return D


def contact_graph(P, tol=1e-7):
    """Tangency graph of the packing P.  Returns (adjacency list, info dict)."""
    D = dist_matrix(P)
    n = len(P)
    iu = np.triu_indices(n, 1)
    d = D[iu]
    pairs = list(zip(iu[0].tolist(), iu[1].tolist()))
    edges = [(int(a), int(b)) for (a, b), dd in zip(pairs, d) if abs(dd - 1.0) < tol]
    adj = [[] for _ in range(n)]
    for a, b in edges:
        adj[a].append(b)
        adj[b].append(a)
    info = {
        "n": len(P),
        "min_distance": float(d.min()),
        "max_distance": float(d.max()),
        "n_edges": len(edges),
        "is_packing": bool(d.min() >= 1.0 - tol),
        "gap_to_second_distance": float(np.sort(d)[len(d) - len(edges) - 1]) if len(d) > len(edges) else None,
    }
    return adj, info


# --------------------------------------------------------------------------
# graph routines
# --------------------------------------------------------------------------


def max_clique(adj, limit=10**9):
    """Exact maximum clique size (Bron-Kerbosch with a colouring bound)."""
    n = len(adj)
    nbr = [set(a) for a in adj]
    best = 0

    def colour_sort(P):
        """Greedy colouring of the subgraph induced on P; returns order + colours."""
        order = []
        bounds = []
        c = 0
        U = set(P)
        while U:
            c += 1
            free = set(U)
            while free:
                v = min(free, key=lambda x: len(nbr[x] & U))
                order.append(v)
                bounds.append(c)
                free.discard(v)
                free -= nbr[v]
                U.discard(v)
        return order, bounds

    def expand(R, P):
        nonlocal best
        if len(R) + len(P) <= best:
            return
        if not P:
            best = max(best, len(R))
            return
        order, bounds = colour_sort(P)
        for i in range(len(order) - 1, -1, -1):
            if len(R) + bounds[i] <= best:
                return
            v = order[i]
            expand(R + [v], P & nbr[v])
            P = P - {v}

    expand([], set(range(n)))
    return best


def _saturation(adj, colors):
    sat = []
    for v in range(len(adj)):
        s = set()
        for u in adj[v]:
            if colors[u] >= 0:
                s.add(colors[u])
        sat.append(s)
    return sat


def is_k_colorable(adj, k, node_limit=2_000_000):
    """DSATUR backtracking test for k-colourability of the graph `adj`."""
    n = len(adj)
    colors = [-1] * n
    sat = [set() for _ in range(n)]
    deg = [len(a) for a in adj]
    nodes = 0

    def select():
        best = -1
        key = None
        for v in range(n):
            if colors[v] >= 0:
                continue
            kk = (len(sat[v]), deg[v])
            if key is None or kk > key:
                key = kk
                best = v
        return best

    def dfs():
        nonlocal nodes
        nodes += 1
        if nodes > node_limit:
            raise TimeoutError
        v = select()
        if v < 0:
            return True
        used = {colors[u] for u in adj[v] if colors[u] >= 0}
        for c in range(k):
            if c in used:
                continue
            colors[v] = c
            changed = []
            for u in adj[v]:
                if colors[u] < 0 and c not in sat[u]:
                    sat[u].add(c)
                    changed.append(u)
            if dfs():
                return True
            for u in changed:
                sat[u].discard(c)
            colors[v] = -1
        return False

    try:
        ok = dfs()
    except TimeoutError:
        return None, nodes
    return ok, nodes


def chromatic_number(adj, upper_known=None, node_limit=4_000_000):
    """Exact chromatic number.  Returns (chi, clique_lower_bound, nodes)."""
    n = len(adj)
    if n == 0:
        return 0, 0, 0
    lb = max_clique(adj)
    ub = upper_known if upper_known is not None else n
    for k in range(lb, ub + 1):
        ok, nodes = is_k_colorable(adj, k, node_limit=node_limit)
        if ok is None:
            return None, lb, nodes
        if ok:
            return k, lb, nodes
    return ub, lb, 0


# --------------------------------------------------------------------------
# the upper-bound machinery: order by height
# --------------------------------------------------------------------------


def height_greedy(adj, direction=None, k=None):
    """Colour the contact graph by ordering vertices by height along `direction`.

    This is the classical argument behind the O(9) upper bound: the lowest
    sphere's neighbours all lie in an *open* half space, so by the
    Fejes Toth-Sachs / Kertesz theorem at most 8 of them exist; hence the
    contact graph is 8-degenerate and 9 colours suffice.
    """
    n = len(adj)
    if direction is None:
        direction = np.array([0.0, 0.0, 1.0])
    direction = np.asarray(direction, float)
    direction = direction / np.linalg.norm(direction)
    # we need the actual coordinates -> passed via global? use closure instead
    raise NotImplementedError("use height_greedy_points")


def height_greedy_points(P, adj, direction=None, k=None):
    n = len(P)
    if direction is None:
        direction = np.array([0.0, 0.0, 1.0])
    direction = np.asarray(direction, float)
    direction = direction / np.linalg.norm(direction)
    h = P @ direction
    order = np.argsort(h, kind="stable")
    colors = [-1] * n
    for v in order:
        used = {colors[u] for u in adj[v] if colors[u] >= 0}
        c = 0
        while c in used:
            c += 1
        colors[v] = c
    return colors


def height_degeneracy(P, adj, direction=None):
    """Max number of strictly-higher neighbours of a sphere (should be <= 8)."""
    n = len(P)
    if direction is None:
        direction = np.array([0.0, 0.0, 1.0])
    direction = np.asarray(direction, float)
    direction = direction / np.linalg.norm(direction)
    h = P @ direction
    deg = []
    for v in range(n):
        cnt = sum(1 for u in adj[v] if h[u] > h[v] + 1e-12)
        deg.append(cnt)
    return deg, max(deg) if deg else 0
