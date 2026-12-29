"""
R^5: an exact, self-contained certificate that chi_unit(5) >= 8, i.e. the bound of
Cantwell (MathOverflow) obtained from the halved 5-cube graph, made machine-checkable.

Construction
------------
Take the 16 sign vectors in {+-1}^5 with an EVEN number of minus signs and the points

        p(a) = (a_1, ..., a_5) / (2*sqrt2),        a in {+-1}^5, even number of -1s.

Every coordinate lies in Q(sqrt2), and since all coordinates share the denominator,
the squared distance between two of these points is exactly (Hamming distance)/2:

        |p(a) - p(b)|^2 = #{i : a_i != b_i} / 2.

Because the sign vectors have even weight, the Hamming distance between two of them is
even, so the only possible squared distances are 1 (Hamming distance 2) and 2 (Hamming
distance 4).  Hence:

  * the 16 points are pairwise at distance >= 1 with minimum exactly 1: a packing of 16
    congruent unit spheres in R^5;
  * the contact graph is the *halved 5-cube* (Hamming-distance-2 graph on the even-weight
    sign vectors), 10-regular with 80 edges;
  * its independence number is 2: among any three sign vectors two differ in exactly
    two coordinates (verified here by checking all C(16,3) = 560 triples), so every
    colour class has at most 2 spheres and chi >= ceil(16/2) = 8;
  * an explicit proper 8-colouring exists (found by SAT, verified here), so chi <= 8.

Therefore chi = 8 exactly and chi_unit(5) >= 8.

All distance comparisons are done with exact integer arithmetic (no floating point).

Run: python3 -m packchrom.r5_halved
"""

from __future__ import annotations

import itertools
import json


def sign_vectors(d=5):
    """the vec of {+-1}^d with an even number of minus signs"""
    return [v for v in itertools.product([1, -1], repeat=d) if v.count(-1) % 2 == 0]


def hamming(a, b):
    return sum(1 for x, y in zip(a, b) if x != y)


def sq_distance_units(a, b):
    """|p(a)-p(b)|^2 = hamming(a,b)/2, returned as an exact Fraction-free integer pair
    (numerator over 2): here always an integer 1 or 2."""
    h = hamming(a, b)
    assert h % 2 == 0, "sign vectors of equal parity differ in an even number of places"
    return h // 2          # = (h/2) = squared distance, exactly


def build():
    V = sign_vectors(5)
    assert len(V) == 16
    n = len(V)
    E = set()
    for i in range(n):
        for j in range(i + 1, n):
            assert sq_distance_units(V[i], V[j]) >= 1
            if sq_distance_units(V[i], V[j]) == 1:
                E.add((i, j))
    return V, sorted(E)


def verify(verbose=True):
    V, E = build()
    n = len(V)
    if verbose:
        print(f"16 sign vectors in {{+-1}}^5 with even weight; {len(E)} contacts at squared distance 1")
        print("  (squared distances are exactly Hamming/2, so no floating point is involved)")
    deg = [0] * n
    for i, j in E:
        deg[i] += 1
        deg[j] += 1
    assert set(deg) == {10}, set(deg)
    if verbose:
        print(f"  contact graph = halved 5-cube: 16 vertices, {len(E)} edges, 10-regular")

    # alpha = 2: every triple contains a contact pair
    bad = [t for t in itertools.combinations(range(n), 3)
           if not any((min(a, b), max(a, b)) in set(E) for a, b in itertools.combinations(t, 2))]
    assert not bad, f"{len(bad)} independent triples"
    if verbose:
        print("  alpha = 2 (all 560 triples contain a contact pair)  =>  chi >= ceil(16/2) = 8")

    # explicit 8-colouring via SAT, then verified here
    from pysat.solvers import Cadical153
    k = 8

    def x(v, c):
        return v * k + c + 1

    cls = []
    for v in range(n):
        cls.append([x(v, c) for c in range(k)])
        for c1 in range(k):
            for c2 in range(c1 + 1, k):
                cls.append([-x(v, c1), -x(v, c2)])
    for (i, j) in E:
        for c in range(k):
            cls.append([-x(i, c), -x(j, c)])
    with Cadical153(bootstrap_with=cls) as s:
        assert s.solve(), "not 8-colourable?"
        pos = set(l for l in s.get_model() if l > 0)
    col = [next(c for c in range(k) if x(v, c) in pos) for v in range(n)]
    for i, j in E:
        assert col[i] != col[j], "colouring is not proper"
    assert max(col) == 7
    if verbose:
        from collections import Counter
        print(f"  explicit 8-colouring: {col}")
        print(f"  class sizes {sorted(Counter(col).values())}  =>  chi <= 8")
        print("\nRESULT: 16 congruent unit spheres in R^5, min distance exactly 1,")
        print("        contact graph chi = 8 exactly  =>  chi_unit(5) >= 8")
    return V, E, col


def certificate():
    V, E, col = verify(verbose=False)
    return {
        "description": "exact packing of 16 congruent unit spheres in R^5 (the halved 5-cube / "
                       "Clebsch construction of Cantwell) with contact graph chromatic number 8",
        "n_spheres": 16,
        "n_contacts": len(E),
        "regular_degree": 10,
        "alpha": 2,
        "omega": 2,
        "chi": 8,
        "chi_lower_bound_argument": "alpha = 2 (every triple of sign vectors contains a pair "
                                    "differing in exactly 2 coordinates) => chi >= ceil(16/2) = 8",
        "chi_upper_bound_argument": "explicit proper 8-colouring, verified against the edge list",
        "field": "coordinates are a/(2*sqrt2) with a in {+-1}; squared distances are exactly "
                 "Hamming/2 in {1, 2}, so all distance comparisons are exact integers",
        "sign_vectors": [list(v) for v in V],
        "coordinates": [[f"{a}/(2*sqrt2)" for a in v] for v in V],
        "contacts": [list(e) for e in E],
        "colouring_8": col,
    }


def main():
    print("=== R^5: chi_unit(5) >= 8 (exact certificate) ===")
    verify(verbose=True)
    cert = certificate()
    path = "results/r5_halved5cube_certificate.json"
    with open(path, "w") as f:
        json.dump(cert, f, indent=1)
    print(f"\nwrote {path}")


if __name__ == "__main__":
    main()
