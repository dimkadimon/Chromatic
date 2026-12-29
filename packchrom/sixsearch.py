"""
Search for a 6-chromatic marble graph obtained by adding ONE extra unit
contact to the 5-chromatic chain gadget.

The chain gadget (k = 5 links) has 21 vertices and 46 contacts and is
5-chromatic.  Its 5-colourings have a lot of freedom.  If we can realise one
more unit contact between two of its vertices, the augmented graph might not
be 5-colourable any more.

Stage 1 (combinatorial): for every non-edge {p,q} of the gadget, test with an
exact DSATUR 5-colourability test whether G + pq is still 5-colourable.
Stage 2 (geometric): for the surviving pairs, try to deform the packing so
that |p - q| becomes exactly 1 while every other distance stays >= 1.
"""

import itertools
import math

import numpy as np

from packchrom import core
from packchrom.chainN import L, assemble, base_triangle

K = 5


def gadget_edges(k=K):
    """The 46 structural contacts of the k-link chain gadget."""
    E = []
    for i in range(k):
        for a in range(3):
            for b in range(a + 1, 3):
                E.append((k + 1 + 3 * i + a, k + 1 + 3 * i + b))     # base triangle
        for j in range(3):
            E.append((k + 1 + 3 * i + j, i))                       # apex X_{i-1}
            E.append((k + 1 + 3 * i + j, i + 1))                   # apex X_i
    E.append((0, k))                                              # closing chord
    return E


def gadget_adj(k=K):
    n = 3 * k + k + 1
    adj = [set() for _ in range(n)]
    for a, b in gadget_edges(k):
        adj[a].add(b)
        adj[b].add(a)
    return [sorted(s) for s in adj], n


def stage1():
    adj, n = gadget_adj()
    print("gadget: %d vertices, %d edges" % (n, len(gadget_edges())))
    ok5, nodes = core.is_k_colorable(adj, 5)
    print("gadget is 5-colourable? %s   (4-colourable? %s)"
          % (ok5, core.is_k_colorable(adj, 4)[0]))
    E = set(tuple(sorted(e)) for e in gadget_edges())
    good = []
    for p, q in itertools.combinations(range(n), 2):
        if (p, q) in E:
            continue
        adj2 = [set(a) for a in adj]
        adj2[p].add(q)
        adj2[q].add(p)
        adj2 = [sorted(s) for s in adj2]
        ok, _ = core.is_k_colorable(adj2, 5)
        if not ok:
            good.append((p, q))
            print("   pair (%2d,%2d) makes the graph NOT 5-colourable  <== candidate" % (p, q))
    print("total candidate pairs: %d" % len(good))
    return good


if __name__ == "__main__":
    stage1()
