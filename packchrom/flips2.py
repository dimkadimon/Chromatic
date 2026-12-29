"""
Deeper flip search: look for a same-colour pair at distance exactly 1.

A "flip" mirrors one vertex of the current regular tetrahedron in the opposite
face.  The mirrored point has the same forced colour as the point it replaces
(it is the other apex of the double tetrahedron over that face).  Hence, if two
points of the same forced colour ever end up at distance exactly 1, the
configuration cannot be 4-coloured.

The search enumerates flip sequences, discarding any sequence whose points
overlap (min pairwise distance < 1), and reports for every surviving state the
smallest distance between two points of the SAME forced colour.
"""

import itertools
import math
import sys

import numpy as np

from packchrom.flips import State, initial


def same_class_distances(state):
    P = np.array([p for p, _ in state.hist])
    out = []
    for c, idxs in state.classes.items():
        for a, b in itertools.combinations(idxs, 2):
            out.append((float(np.linalg.norm(P[a] - P[b])), a, b, c))
    out.sort()
    return out


def search(max_depth=7, verbose=True):
    results = []
    contradictions = []
    seen = set()

    def rec(state, depth, path):
        md = state.min_distance()
        if md < 1.0 - 1e-9:
            return
        sc = same_class_distances(state)
        key = (len(state.hist), round(sc[0][0] if sc else -1, 9))
        rec.best = min(rec.best, sc[0][0] if sc else 99)
        if sc and abs(sc[0][0] - 1.0) < 1e-9:
            contradictions.append((path[:], state.report()))
            if verbose:
                print("  *** CONTRADICTION  path %s  n=%d" % (path, len(state.hist)))
            return
        if depth >= max_depth:
            results.append((sc[0][0] if sc else 99.0, path[:], state.report()))
            return
        for i in range(4):
            s2 = state.flip(i)
            if s2 is None:
                continue
            rec(s2, depth + 1, path + [i])

    rec.best = 99.0
    rec(State(), 0, [])
    return results, contradictions, rec.best


def main():
    depth = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    print("=== flip search, depth %d ===" % depth)
    res, contra, best = search(depth)
    res.sort(key=lambda z: -z[0])
    print("best 'smallest same-colour distance' over all valid states:")
    for d, path, rep in res[:20]:
        print("   d_same = %.12f   n = %d   path %s" % (d, rep["n"], path))
    print("\nclosest approach to 1.0 overall: %.12f" % best)
    print("contradictions: %d" % len(contra))


if __name__ == "__main__":
    main()
