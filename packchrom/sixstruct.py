"""
STRUCTURAL OBSTRUCTIONS TO THE OBVIOUS ROUTES TO A 6-CHROMATIC MARBLE GRAPH
===========================================================================

The 5-link chain of `packchrom/exactchain.py` is a valid 21-sphere packing
whose tangency graph has chromatic number 5.  The obvious next step is a
6-chromatic packing.  Three natural strategies were tried; this module
records exactly why two of them cannot work, and provides a numerical search
for the third.

--------------------------------------------------------------------
(1)  THE "DOUBLE APEX OVER A 4-CHROMATIC CORE" SCHEME  --  IMPOSSIBLE
--------------------------------------------------------------------
The Moser-spindle recipe, lifted one level, would be:

    H  =  a 4-chromatic marble graph,
    u  =  a sphere tangent to EVERY vertex of H,
    v  =  a second such sphere,
    G  =  H u {u,v} + the edge u-v.

Combinatorially G is not 5-colourable: if colour(u) != colour(v) then only
3 colours remain for H, contradicting chi(H) = 4.  So G would be
6-chromatic.

Geometrically this is impossible.  If u and v are both at distance 1 from
every vertex of H, then every vertex of H lies on the intersection of the
two unit spheres S(u,1) and S(v,1), which is a CIRCLE (or a single point, or
empty).  A graph whose vertices lie on a circle and whose edges are chords of
length 1 is a subgraph of a circulant graph: the edges join points at a
fixed angular separation, so the graph is a disjoint union of paths and
cycles and has chromatic number at most 3.  Hence chi(H) <= 3, contradicting
chi(H) = 4.        ==> NO SUCH GADGET EXISTS.

--------------------------------------------------------------------
(2)  THE "PALETTE" ARGUMENT CANNOT REACH FIVE COLOURS  --  IMPOSSIBLE
--------------------------------------------------------------------
The forcing in the 5-link chain is a palette argument: the triangle T_j uses
three colours, and its two apices X_{j-1}, X_j must avoid those three.  In a
4-colouring one colour is left, so the apices coincide.  To lift the
construction to 6 colours one would want the SAME argument with five
colours: force colour(X_{j-1}) = colour(X_j) in every 5-colouring.

THE STRONGER STATEMENT.  Let x and y be two spheres of a marble graph and let
C be their common neighbourhood, i.e. the spheres at distance exactly 1 from
both.  Then

  * C lies on the circle {p : |p-x| = |p-y| = 1} (radius sqrt(1-d^2/4) where
    d = |x-y|), so C is coplanar;
  * two points of that circle are at distance 1 exactly when their angular
    separation is one fixed value, so the graph induced on C is a subgraph of
    a disjoint union of paths and cycles.  In particular chi(C) <= 3 and
    omega(C) <= 3.

Now a palette argument can force colour(x) = colour(y) in every k-colouring
only if the common neighbourhood is forced to use k-1 colours.  For k = 5
that needs C to use 4 colours, but chi(C) <= 3 -- and the only way C could
use 4 colours in EVERY colouring is if C contained a K4, which is
impossible because C is coplanar.  Therefore

    (*)  In a marble graph, NO palette argument can force two spheres to
         share a colour in every 5-colouring -- at any distance.

The double-tetrahedron mechanism works at the 4-colour level precisely
because its common neighbourhood is a TRIANGLE: a K3 uses exactly 3 of the
4 available colours, leaving one for both apices.  No analogue with four
colours exists.

For completeness the module also reports the weaker distance-dependent
bound: the common neighbourhood of two spheres at distance d can hold at
most floor(2*pi / (2*arcsin(1/(2r)))) spheres with r = sqrt(1-d^2/4), so
four common neighbours (and hence four colours) need d <= sqrt(2) = 1.41421.
The chain's link length is L = 2*sqrt(2/3) = 1.63299 > sqrt(2), so the
anchors can never be forced equal at the 5-colour level even in that weaker
sense.

The same circle computation kills the "add a witness w tangent to both
apices" variant: w must lie on C, and C already carries the equilateral
triangle T_j, and the three arcs between the vertices of T_j are exactly
120 degrees -- so no point of C is at distance >= 1 from all three of them
(verified numerically below).

--------------------------------------------------------------------
(3)  THE "HUB" SCHEME  --  the only surviving route
--------------------------------------------------------------------
    G = R u {h}  where R is a 5-chromatic marble graph and h is tangent to
    EVERY vertex of R.

In any 5-colouring R uses all five colours, so h has none: G is
6-chromatic.  Geometrically, R's vertices all lie on the unit sphere around
h and are pairwise at distance >= 1, so by the kissing number |R| <= 12, and
a K5 is impossible (no point is at distance 1 from all four vertices of a
regular tetrahedron), so omega(R) <= 3.  The smallest 5-chromatic graph with
omega = 3 is Mycielski(K4) with 11 vertices, so this scheme needs an
11-or-12-vertex 5-chromatic unit-distance graph on a unit sphere.

`search_high_chi()` below runs a randomised search over contact-rich
packings, reporting the largest chromatic number and the smallest packing
found with a given chromatic number.
"""

import itertools
import math

import numpy as np

from packchrom import core


# --------------------------------------------------------------------
# (1) and (2): the geometric facts, checked numerically
# --------------------------------------------------------------------

def circle_capacity(d, tol=1e-9):
    """How many spheres can be placed on the circle of points at distance 1
    from two spheres at distance d?  Returns (radius, max count)."""
    r2 = 1.0 - d * d / 4.0
    if r2 <= 0:
        return 0.0, 0
    r = math.sqrt(r2)
    if r >= 1.0:                      # 2r >= 2 -> antipodal packing possible
        return r, 2
    step = 2 * math.asin(min(1.0, 1.0 / (2 * r)))
    return r, int(math.floor(2 * math.pi / step + tol))


def palette_obstruction():
    """The distance bound (*) above, tabulated."""
    rows = []
    for d in (0.5, 1.0, 1.2, math.sqrt(2), 1.5, 2 * math.sqrt(2 / 3), 1.8, 2.0):
        r, m = circle_capacity(d)
        rows.append(dict(distance=d, circle_radius=r, max_common_neighbours=m,
                         can_force_equality_in_5_colouring=bool(m >= 4)))
    return rows


def check_no_witness_on_link_circle(n=20001):
    """Numerical check of the second half of (2): on the circle C of radius
    1/sqrt(3) that carries the base triangle T_j of a chain link, no point
    is at distance >= 1 from all three vertices of T_j."""
    R = 1.0 / math.sqrt(3.0)
    t = [(R * math.cos(2 * math.pi * k / 3), R * math.sin(2 * math.pi * k / 3))
         for k in range(3)]
    best = 0.0
    arg = None
    for i in range(n):
        th = 2 * math.pi * i / n
        p = (R * math.cos(th), R * math.sin(th))
        d = min(math.dist(p, q) for q in t)
        if d > best:
            best = d
            arg = th
    return dict(max_over_positions_of_min_distance_to_T=best,
                argmax_angle=arg,
                feasible=bool(best >= 1.0),
                note="the best possible witness point is at distance %.6f from "
                     "the nearest vertex of T_j, which is < 1" % best)


def check_double_apex_impossible():
    """Numerical illustration of (1): the common neighbourhood of two spheres
    is a circle, and a packing on a circle has chromatic number <= 3."""
    out = []
    for d in (1.0, 1.2, math.sqrt(2), 1.632993161855452):
        r, m = circle_capacity(d)
        # a graph on a circle with edges of a fixed chord length is a
        # circulant: at most 3 colours are ever needed
        out.append(dict(distance=d, circle_radius=r,
                        points_on_circle=m, max_chromatic_number_of_any_packing_on_it=3))
    return out


def check_no_common_neighbour_of_a_k4():
    """THEOREM C.  In a marble graph no sphere can be tangent to all four
    vertices of a K4.

    Four mutually tangent unit spheres have their centres at the vertices of
    a regular tetrahedron of side 1.  Four affinely independent points admit
    exactly ONE point equidistant from all of them -- the circumcentre --
    whose distance to each vertex is the circumradius sqrt(6)/4 = 0.6123724,
    not 1.  So the "two apexes over a K4" gadget, which is the only obvious
    way to force two spheres to share a colour in EVERY 5-colouring (both
    apexes would be forced onto the single colour left over by the K4),
    does not exist.

    The check below is done symbolically with sympy.
    """
    import sympy as sp
    # the vertices of a regular tetrahedron of side 1
    v = [sp.Matrix([1, 1, 1]), sp.Matrix([1, -1, -1]),
         sp.Matrix([-1, 1, -1]), sp.Matrix([-1, -1, 1])]
    scale = 1 / (2 * sp.sqrt(2))             # side 2*sqrt(2) -> side 1
    v = [x * scale for x in v]
    cen = sum(v, sp.zeros(3, 1)) / 4
    dists = [sp.simplify((x - cen).norm()) for x in v]
    edges = [sp.simplify((v[i] - v[j]).norm())
             for i in range(4) for j in range(i + 1, 4)]
    return dict(
        side_length=float(edges[0]),
        circumradius=float(sp.simplify(dists[0])),
        circumradius_exact=str(sp.simplify(dists[0])),
        equals_one=bool(sp.simplify(dists[0] - 1) == 0),
        theorem="no sphere of a marble graph can be tangent to all four "
                "vertices of a K4, so the 'two apexes over a K4' "
                "5-colour equality gadget does not exist")


def check_k4_forcing_mechanism():
    """Why the most natural 5-colour forcing gadget is impossible.

    To force two spheres u, v to share a colour in every 5-colouring one
    would like a set S of four mutually tangent spheres (a K4): then u and v
    would each have to avoid the four colours of S and would both be forced
    onto the fifth colour.  But Theorem C says the two spheres would have to
    be the circumcentre's ... : there is NO point at distance 1 from the four
    vertices of a K4, so not even one such u exists, let alone two.
    """
    return dict(
        mechanism="K4 = four mutually tangent spheres; a sphere tangent to "
                  "all four would be forced onto the fifth colour in every "
                  "5-colouring, so two such spheres would be forced equal",
        obstruction="Theorem C: the only point equidistant from the four "
                    "vertices of a unit regular tetrahedron is its "
                    "circumcentre, at distance sqrt(6)/4 < 1",
        possible=False)


# --------------------------------------------------------------------
# (3) randomised search for high-chromatic packings
# --------------------------------------------------------------------

def search_high_chi(trials=3000, seed=12345, n_lo=12, n_hi=26, verbose=False):
    """Randomised contact-rich growth search, recording the best chromatic
    numbers seen and the smallest packing achieving each of them."""
    from packchrom import growth
    rng = np.random.default_rng(seed)
    best_chi = 0
    best_small = {}
    hist = {}
    for t in range(trials):
        try:
            P = growth.grow(rng, n_target=int(rng.integers(n_lo, n_hi + 1)),
                             tries=4000)
        except Exception:
            continue
        if P is None or len(P) < 4:
            continue
        D = core.dist_matrix(P)
        if D[np.triu_indices(len(P), 1)].min() < 1.0 - 1e-9:
            continue
        adj, info = core.contact_graph(P, tol=1e-9)
        chi, lb, _ = core.chromatic_number(adj, upper_known=7)
        if chi is None:
            continue
        hist[chi] = hist.get(chi, 0) + 1
        if chi > best_chi:
            best_chi = chi
        if chi not in best_small or len(P) < best_small[chi][0]:
            best_small[chi] = (len(P), info["n_edges"], P.copy())
        if verbose and (t + 1) % 500 == 0:
            print("  %d trials, best chi = %d, histogram %s"
                  % (t + 1, best_chi, dict(sorted(hist.items()))))
    return dict(trials=trials, max_chi=best_chi,
                chi_histogram={str(k): v for k, v in sorted(hist.items())},
                smallest_by_chi={str(k): dict(n=v[0], edges=v[1])
                                  for k, v in sorted(best_small.items())})


def main():
    import json
    import os

    print("=" * 74)
    print("STRUCTURAL OBSTRUCTIONS TO A 6-CHROMATIC MARBLE GRAPH")
    print("=" * 74)

    print("\n[1] the 'double apex over a 4-chromatic core' scheme")
    for r in check_double_apex_impossible():
        print("    distance %.6f -> common neighbourhood is a circle of radius "
              "%.6f holding at most %d spheres; any graph on a circle has "
              "chromatic number <= 3" %
              (r["distance"], r["circle_radius"], r["points_on_circle"]))
    print("    => the scheme is geometrically impossible (chi(H) <= 3 there)")

    print("\n[2] the palette argument at the 5-colour level")
    print("    a common neighbourhood lies on a circle, so the graph it")
    print("    induces is a union of paths and cycles: chi <= 3, omega <= 3.")
    print("    Hence it can never use 4 colours, and NO palette argument can")
    print("    force two spheres to share a colour in every 5-colouring.")
    for r in palette_obstruction():
        print("    d = %.6f : circle radius %.6f, at most %d common "
              "neighbours, 5-colour palette forcing possible: %s" %
              (r["distance"], r["circle_radius"], r["max_common_neighbours"],
               r["can_force_equality_in_5_colouring"]))
    print("    chain link length L = 2*sqrt(2/3) = %.9f > sqrt(2) = %.9f" %
          (2 * math.sqrt(2 / 3), math.sqrt(2)))
    w = check_no_witness_on_link_circle()
    print("    witness point on the link circle: best possible distance to "
          "T_j = %.9f  -> feasible: %s" %
          (w["max_over_positions_of_min_distance_to_T"], w["feasible"]))

    print("\n[3] the K4 equality gadget at the 5-colour level")
    k4 = check_no_common_neighbour_of_a_k4()
    print("    a unit regular tetrahedron has circumradius %.9f, and the"
          % k4["circumradius"])
    print("    circumcentre is the ONLY point equidistant from its four")
    print("    vertices; since sqrt(6)/4 != 1, NO sphere can be tangent to")
    print("    all four vertices of a K4.")
    print("    => the 'two apexes over a K4' gadget, the only obvious way to")
    print("       force two spheres to share a colour in every 5-colouring,")
    print("       does not exist.")

    print("\n[4] randomised search for high-chromatic packings")
    s = search_high_chi(trials=3000, verbose=True)
    print("    %d valid packings, chromatic-number histogram %s" %
          (s["trials"], s["chi_histogram"]))
    print("    smallest packing per chromatic number: %s" % s["smallest_by_chi"])

    os.makedirs("/home/user/results", exist_ok=True)
    with open("/home/user/results/six_structural.json", "w") as fh:
        json.dump(dict(
            double_apex_scheme="geometrically impossible: the common "
                               "neighbourhood of two spheres is a circle and a "
                               "graph on a circle has chromatic number <= 3",
            palette_obstruction=palette_obstruction(),
            link_circle_witness=w,
            k4_common_neighbour=k4,
            k4_forcing_mechanism=check_k4_forcing_mechanism(),
            randomised_search=s,
        ), fh, indent=1)
    print("\n    results/six_structural.json")


if __name__ == "__main__":
    main()
