"""
Flip search: the exact propagation of the forced-colour relation.

The only 4-colouring-equality gadget available to congruent spheres in R^3 is
the DOUBLE TETRAHEDRON: a triangle {u,v,w} of mutually tangent spheres together
with the two tetrahedral apexes x, x'.  In every proper 4-colouring x and x'
receive the SAME colour (the triangle already uses three colours).

So: start with a regular tetrahedron {a,p,q,r}.  A "flip" replaces one vertex,
say p, by its mirror image p' in the opposite face {a,q,r}; the result is again a
regular tetrahedron {a,p',q,r}, and p' is the other apex of the double
tetrahedron over {a,q,r}.  Hence p' has the same forced colour as p.

Perform a sequence of flips and keep every point that was ever produced.  Each
point carries the colour class of the point it replaced.  Then look for

    (a) two points in the SAME colour class at distance exactly 1  -> the
        configuration is not 4-colourable (5-chromatic), and
    (b) all pairwise distances >= 1                          -> a packing.

The search is a depth-first enumeration over flip sequences; the geometry is
exact (only reflections of a regular tetrahedron are used, so everything stays
in Q(sqrt2, sqrt3)).
"""

import itertools
import math

import numpy as np

SQ23 = math.sqrt(2.0 / 3.0)
SQ3 = math.sqrt(3.0)


def reflect_point(p, q, r, s):
    """mirror s in the plane through p, q, r"""
    p = np.asarray(p, float); q = np.asarray(q, float)
    r = np.asarray(r, float); s = np.asarray(s, float)
    n = np.cross(q - p, r - p)
    n = n / np.linalg.norm(n)
    return s - 2 * float((s - p) @ n) * n


def initial():
    a = np.zeros(3)
    p = np.array([1.0, 0.0, 0.0])
    q = np.array([0.5, SQ3 / 2, 0.0])
    r = np.array([0.5, SQ3 / 6, SQ23])
    return [a, p, q, r]


class State:
    """current tetrahedron (4 points) plus the full history and colour classes."""

    def __init__(self):
        self.tet = initial()
        self.hist = [(np.array(self.tet[k]), k) for k in range(4)]   # (point, class)
        self.classes = {0: [0], 1: [1], 2: [2], 3: [3]}

    def copy(self):
        s = State.__new__(State)
        s.tet = list(self.tet)
        s.hist = list(self.hist)
        s.classes = {k: list(v) for k, v in self.classes.items()}
        return s

    def flip(self, i):
        """flip vertex i of the tetrahedron; returns the new state or None if
        the new point would coincide with an existing one."""
        face = [self.tet[j] for j in range(4) if j != i]
        new = reflect_point(face[0], face[1], face[2], self.tet[i])
        # the class of the new point is the class of the point it replaces
        cls = self._class_of(self.tet[i])
        for pt, _ in self.hist:
            if np.linalg.norm(pt - new) < 1e-9:
                return None
        s = self.copy()
        s.tet = list(self.tet)
        s.tet[i] = new
        s.hist.append((new, cls))
        s.classes[cls].append(len(s.hist) - 1)
        return s

    def _class_of(self, pt):
        for idx, (p, c) in enumerate(self.hist):
            if np.linalg.norm(p - pt) < 1e-9:
                return c
        raise KeyError

    def min_distance(self):
        P = np.array([p for p, _ in self.hist])
        D = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=-1)
        np.fill_diagonal(D, np.inf)
        return float(D.min())

    def same_class_unit_pairs(self):
        """pairs in the same colour class at distance exactly 1"""
        P = np.array([p for p, _ in self.hist])
        out = []
        for c, idxs in self.classes.items():
            for a, b in itertools.combinations(idxs, 2):
                d = np.linalg.norm(P[a] - P[b])
                if abs(d - 1.0) < 1e-9:
                    out.append((a, b, c))
        return out

    def report(self):
        return dict(n=len(self.hist), min_d=self.min_distance(),
                    unit_same_class=self.same_class_unit_pairs())


def dfs(max_depth=6, verbose=True):
    best = []
    found = []

    def rec(state, depth, path):
        md = state.min_distance()
        if md < 1.0 - 1e-9:
            return
        u = state.same_class_unit_pairs()
        if u:
            found.append((path[:], state.report()))
            if verbose:
                print("  *** CONTRADICTION at depth %d path %s : %s"
                      % (depth, path, state.report()))
            return
        if depth >= max_depth:
            best.append((md, path[:], state.report()))
            return
        for i in range(4):
            s2 = state.flip(i)
            if s2 is None:
                continue
            rec(s2, depth + 1, path + [i])

    rec(State(), 0, [])
    return best, found


def main():
    print("=== flip search ===")
    best, found = dfs(5)
    best.sort(key=lambda z: -z[0])
    print("\nbest (no contradiction) states by minimum distance:")
    for md, path, rep in best[:15]:
        print("   min_d = %.9f   n = %d   path %s" % (md, rep["n"], path))
    print("\ncontradictions found: %d" % len(found))


if __name__ == "__main__":
    main()
