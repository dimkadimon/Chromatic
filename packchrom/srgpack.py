"""
From a triangle-free strongly regular graph to an exact almost-equidistant packing, and
hence to a congruent-unit-sphere packing with chromatic number exactly n/2.

Construction (the two-distance / "Smith graph" method; Cantwell 2015 for the Clebsch
graph, general form in Yi-Bu-Gill, *Almost-equidistant sets and triangle-free graphs*,
2026).  Let G be a connected regular triangle-free graph on n vertices with adjacency
matrix A -- in practice a strongly regular graph srg(n,k,0,mu) -- and let lambda be the
smallest eigenvalue, of multiplicity m.  Put

        Q = prod_{mu' != lambda} (A - mu' I) / (lambda - mu')          (orthogonal projection)

Then the n rows q_1,...,q_n of Q form a two-distance set spanning R^m = R^{n-1-m}, and

        |q_i - q_j|^2 = c_adj  if i ~ j,      c_nonadj  if i !~ j,     with c_nonadj < c_adj.

Rescaling so that the smaller distance is 1 gives a packing of n congruent unit spheres in
R^{n-1-m} whose contact graph is the COMPLEMENT of G.  As G is triangle-free, that
complement has alpha = omega(G) = 2, so every colour class has at most two spheres:
chi >= ceil(n/2).  A perfect matching of G (its pairs are the far pairs) gives a colouring
with ceil(n/2) colours, so chi = ceil(n/2) exactly.

All arithmetic here is exact rational arithmetic: for every triangle-free srg the
eigenvalues are integers (the discriminant (lambda-mu)^2 + 4(k-mu) is a perfect square), so
the coordinates are rational and all squared distances are rational.  The module verifies,
in exact arithmetic, that Q is an idempotent projector onto a space of dimension m, that
the squared distances take exactly two values, and that after scaling the minimum is
exactly 1 (a packing) with the specified contact graph.

Anything else can be checked by the caller; see `build`'s return value.

Instantiated here (d = n-1-m, chi = ceil(n/2)):
    Petersen  srg(10,3,0,1)   -> d = 4,  n = 10, chi = 5
    Clebsch   srg(16,5,0,2)   -> d = 5,  n = 16, chi = 8   (= Cantwell's bound, and it
                                                              reproduces the separate
                                                              halved-5-cube certificate)
Run: python3 -m packchrom.srgpack
"""
from __future__ import annotations

import itertools
from fractions import Fraction


# ---------------------------------------------------------------- exact rational matrices

def mat_mul(A, B):
    n, m, p = len(A), len(B), len(B[0])
    return [[sum((A[i][k] * B[k][j] for k in range(m)), Fraction(0)) for j in range(p)]
            for i in range(n)]


def identity(n):
    return [[Fraction(int(i == j)) for j in range(n)] for i in range(n)]


def frob_zero(A):
    return all(x == 0 for row in A for x in row)


def projection(A, lam, spec):
    """exact Q = prod_{mu != lam} (A - mu I)/(lam - mu), all eigenvalues integers"""
    n = len(A)
    Q = identity(n)
    I = identity(n)
    for mu in spec:
        if mu == lam:
            continue
        num = [[Fraction(A[i][j]) - (mu if i == j else 0) for j in range(n)] for i in range(n)]
        Q = mat_mul(Q, [[x / (lam - mu) for x in row] for row in num])
    return Q


# ---------------------------------------------------------------- the construction

def srg_eigenvalues(k, lam, mu):
    """eigenvalues of a connected srg(n,k,lam,mu): k and the two roots, as integers if possible"""
    disc = (lam - mu) ** 2 + 4 * (k - mu)
    r = int(round(disc ** 0.5))
    assert r * r == disc, f"non-integer eigenvalues (disc={disc}) - would need a field extension"
    return [k, ((lam - mu) + r) // 2, ((lam - mu) - r) // 2], r


def check_srg(A, k, lam, mu):
    """verify the srg parameters by exact counting"""
    n = len(A)
    for i in range(n):
        assert sum(A[i]) == k, "not k-regular"
        for j in range(n):
            if i == j:
                continue
            common = sum(A[i][h] * A[j][h] for h in range(n))
            if A[i][j]:
                assert common == lam, f"lambda mismatch at {i},{j}: {common}"
            else:
                assert common == mu, f"mu mismatch at {i},{j}: {common}"
    assert lam == 0, "not triangle-free"
    print(f"  verified srg({n},{k},{lam},{mu}) by exact counting; triangle-free (lambda=0)")


def build(A, name, k, lam, mu):
    n = len(A)
    check_srg(A, k, lam, mu)
    ev, r = srg_eigenvalues(k, lam, mu)
    ev = sorted(set(ev))
    spec = [Fraction(e) for e in ev]
    # multiplicities from the standard formulas (verified exactly via the projector rank)
    m_low = None
    Q = projection(A, ev[0], spec)
    # exact checks: Q idempotent, Q A = lam Q, symmetric, trace = m
    QQ = mat_mul(Q, Q)
    assert frob_zero([[QQ[i][j] - Q[i][j] for j in range(n)] for i in range(n)]), "Q not idempotent"
    assert frob_zero([[Q[i][j] - Q[j][i] for j in range(n)] for i in range(n)]), "Q not symmetric"
    QA = mat_mul(Q, [[Fraction(x) for x in row] for row in A])
    assert frob_zero([[QA[i][j] - ev[0] * Q[i][j] for j in range(n)] for i in range(n)]), "wrong eigenspace"
    m = int(sum(Q[i][i] for i in range(n)))
    d = m                      # the points span the eigenspace of the smallest eigenvalue
    print(f"{name}: n = {n}, eigenvalues {ev} -> eigenspace dimension d = {d} "
          f"(= n-1-m with m = {n - 1 - d} the multiplicity of the second largest eigenvalue)")
    # squared distances, exactly
    d2 = {}
    for i in range(n):
        assert Q[i][i] == Q[0][0]
        for j in range(i + 1, n):
            d2[(i, j)] = Q[i][i] + Q[j][j] - 2 * Q[i][j]
    adjset = {d2[(i, j)] for i in range(n) for j in range(i + 1, n) if A[i][j]}
    non = {d2[(i, j)] for i in range(n) for j in range(i + 1, n) if not A[i][j]}
    assert len(adjset) == 1 and len(non) == 1, "not a two-distance set"
    a, b = adjset.pop(), non.pop()
    small, big, unit_on = (b, a, "non-adjacent") if b < a else (a, b, "adjacent")
    print(f"  two squared distances; the UNIT contacts are the {unit_on} pairs: "
          f"{small} (scaled to exactly 1) vs {big} (scaled to {big / small} > 1)")
    # scaling factor s so that |s*q_i - s*q_j|^2 = s^2 d2 : choose s^2 = 1/small
    print(f"  => packing of {n} congruent unit spheres in R^{d}, alpha = 2, "
          f"chi = ceil(n/2) = {-(-n // 2)}")
    contacts = [(i, j) for i in range(n) for j in range(i + 1, n)
                if (A[i][j] == 0) == (unit_on == "non-adjacent")]
    return dict(name=name, n=n, dimension=d, m=n - 1 - d, Q=Q, scale_sq=Fraction(1) / small,
                unit_pairs=contacts, alpha=2, chi=-(-n // 2))


# ---------------------------------------------------------------- graphs

def petersen():
    E = set()
    def add(a, b):
        E.add((min(a, b), max(a, b)))
    for i in range(5):
        add(i, (i + 1) % 5)
        add(5 + i, 5 + (i + 2) % 5)
        add(i, 5 + i)
    n = 10
    A = [[int((min(a, b), max(a, b)) in E) for b in range(n)] for a in range(n)]
    return A


def clebsch():
    """the complement of the halved 5-cube: srg(16,5,0,2)"""
    V = [v for v in itertools.product([0, 1], repeat=5) if sum(v) % 2 == 0]
    n = len(V)
    halved = {(i, j) for i in range(n) for j in range(i + 1, n)
              if sum(a != b for a, b in zip(V[i], V[j])) == 2}
    A = [[int((min(a, b), max(a, b)) not in halved) for b in range(n)] for a in range(n)]
    for i in range(n):
        A[i][i] = 0
    return A


def main():
    print("=== the srg -> almost-equidistant packing -> chi = n/2 construction ===")
    for A, name, k, lam, mu in [(petersen(), "Petersen srg(10,3,0,1)", 3, 0, 1),
                                (clebsch(), "Clebsch srg(16,5,0,2)", 5, 0, 2)]:
        res = build(A, name, k, lam, mu)
        print()

    print("Parameter table for the other triangle-free strongly regular graphs")
    print("(dimension d = n-1-m and chi = ceil(n/2) computed exactly from the parameters;")
    print(" a concrete realisation needs the graph itself):")
    print(f"  {'graph':22s} {'n':>4s} {'k':>3s} {'mu':>3s} {'lambda2 (mult)':>16s} {'d':>4s} {'chi':>4s}")
    for name, n, k, mu in [("Petersen", 10, 3, 1), ("Clebsch", 16, 5, 2),
                           ("Hoffman-Singleton", 50, 7, 1), ("M22", 77, 16, 4),
                           ("Gewirtz", 56, 10, 2), ("Higman-Sims", 100, 22, 6)]:
        ev, r = srg_eigenvalues(k, 0, mu)          # eigenvalues [k, lam2, lam_min], r = sqrt(disc)
        lam2 = ev[1]
        # m(lam2) = (1/2) [ (n-1) - (2k + (n-1)(lam-mu))/r ]
        num = n - 1 - (2 * k + (n - 1) * (0 - mu)) // r
        assert num % 2 == 0
        mm = num // 2
        d = n - 1 - mm
        print(f"  {name:22s} {n:4d} {k:3d} {mu:3d} {lam2:>6d} ({mm:3d}) {d:4d} {-(-n//2):4d}")


if __name__ == "__main__":
    main()
