#!/usr/bin/env python3
"""
Independent verification of results/r4_six_chromatic_certificate.json.

Reads ONLY the JSON certificate and uses a self-contained implementation of exact
arithmetic in Q(sqrt5) (no import of the packchrom package), so it is independent of
the code that produced the certificate.

Checks
------
1. all coordinates lie in Q(sqrt5) and all 316 centres are distinct;
2. every pairwise squared distance is >= 1   (exact rational arithmetic: a + b*sqrt5 >= 0);
3. the contact list is exactly the set of pairs with squared distance == 1;
4. the contact graph has chromatic number exactly 6, decided by SAT
   (5 colours UNSAT, 6 colours SAT) and cross-checked by an explicit 6-colouring
   verified against the edge list.

Usage: python3 results/r4_six_verify.py [path-to-certificate]
"""
import json
import sys
from fractions import Fraction

# ---------------- exact Q(sqrt5) arithmetic (independent implementation) -----------
def q(p, qq):
    return (Fraction(p), Fraction(qq))

def radd(a, b):
    return (a[0] + b[0], a[1] + b[1])

def rsub(a, b):
    return (a[0] - b[0], a[1] - b[1])

def rmul(a, b):
    return (a[0] * b[0] + 5 * a[1] * b[1], a[0] * b[1] + a[1] * b[0])

ZERO = (Fraction(0), Fraction(0))
ONE = (Fraction(1), Fraction(0))

def sign(a):
    """sign of p + q*sqrt5, exactly"""
    p, qq = a
    if qq == 0:
        return (p > 0) - (p < 0)
    if p == 0:
        return (qq > 0) - (qq < 0)
    if p > 0 and qq > 0:
        return 1
    if p < 0 and qq < 0:
        return -1
    d = p * p - 5 * qq * qq
    if d == 0:
        return 0
    if p > 0:                       # p > 0 > qq: positive iff p^2 > 5q^2
        return 1 if d > 0 else -1
    return 1 if d < 0 else -1       # qq > 0 > p: positive iff 5q^2 > p^2

def geq_one(a):
    return sign(rsub(a, ONE)) >= 0

def eql_one(a):
    return sign(rsub(a, ONE)) == 0

def norm_sq(a, b):
    s = ZERO
    for x, y in zip(a, b):
        d = rsub(x, y)
        s = radd(s, rmul(d, d))
    return s


def main(path="results/r4_six_chromatic_certificate.json"):
    cert = json.load(open(path))
    P = [[q(*map(Fraction, c)) for c in pt] for pt in cert["coordinates_pq"]]
    N = len(P)
    print(f"certificate: {N} centres in R^4, claimed chi = {cert['chi']}")

    norms = set()
    for pt in P:
        s = ZERO
        for x in pt:
            s = radd(s, rmul(x, x))
        norms.add(s)
    # distinct norms are fine: a congruent-sphere packing only needs pairwise distances >= 1
    print("distinct squared norms (|x|^2):",
          sorted({f"{float(a[0]) + float(a[1]) * 5 ** 0.5:.6f}" for a in norms}))

    assert len({tuple(pt) for pt in P}) == N, "duplicate centres"

    # ---- pairwise distances, exactly
    facts = []
    mind = None
    bad = []
    unit = set()
    for i in range(N):
        for j in range(i + 1, N):
            d = norm_sq(P[i], P[j])
            if mind is None or sign(rsub(d, mind)) < 0:
                mind = d
            if not geq_one(d):
                bad.append((i, j))
            if eql_one(d):
                unit.add((i, j))
    print(f"pairs checked: {N * (N - 1) // 2}")
    print("minimum squared distance:", f"{float(mind[0]) + float(mind[1]) * 5 ** 0.5:.12f}",
          " exactly 1?", eql_one(mind))
    print("pairs with squared distance < 1 (overlaps):", len(bad))
    assert not bad, "packing has overlaps"
    assert eql_one(mind), "minimum distance is not exactly 1 (not a unit-contact packing)"

    claimed = {(min(i, j), max(i, j)) for i, j in cert["contacts"]}
    print("contacts at distance exactly 1:", len(unit))
    assert unit == claimed, ("contact list mismatch: "
                             f"{len(unit ^ claimed)} differing pairs")
    print("contact list matches the exact unit-distance pairs: OK")

    # ---- chromatic number, exactly
    from pysat.solvers import Cadical153, Glucose4
    E = sorted(unit)

    def cls_for(k):
        def x(v, c):
            return v * k + c + 1
        out = []
        for v in range(N):
            out.append([x(v, c) for c in range(k)])
            for c1 in range(k):
                for c2 in range(c1 + 1, k):
                    out.append([-x(v, c1), -x(v, c2)])
        for (i, j) in E:
            for c in range(k):
                out.append([-x(i, c), -x(j, c)])
        return out

    verdict = {}
    for k in (5, 6):
        row = []
        for name, S in (("cadical", Cadical153), ("glucose", Glucose4)):
            with S(bootstrap_with=cls_for(k)) as s:
                row.append(s.solve())
        verdict[k] = (row[0], row[1])
        print(f"  {k}-colouring: cadical SAT={row[0]}   glucose SAT={row[1]}")
        assert row[0] == row[1], "solvers disagree!"

    assert verdict[5][0] is False, "the contact graph is 5-colourable after all"
    assert verdict[6][0] is True, "the contact graph is not 6-colourable"

    # explicit 6-colouring, verified against the edge list
    def x6(v, c):
        return v * 6 + c + 1
    with Cadical153(bootstrap_with=cls_for(6)) as s:
        s.solve()
        pos = set(l for l in s.get_model() if l > 0)
    col = [next(c for c in range(6) if x6(v, c) in pos) for v in range(N)]
    for (i, j) in E:
        assert col[i] != col[j], "6-colouring is not proper"
    import collections
    print("  verified 6-colouring, class sizes:", sorted(collections.Counter(col).values()))

    print("\nRESULT: exact packing of", N, "congruent unit spheres in R^4 with")
    print("        minimum centre distance exactly 1,", len(unit), "contacts,")
    print("        and contact-graph chromatic number exactly 6.")
    print("        => chi_marble(4) >= 6")


if __name__ == "__main__":
    main(*sys.argv[1:])
