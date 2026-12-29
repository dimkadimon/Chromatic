"""
Exact arithmetic in Q(sqrt5) and an exact-certificate version of the R^4 construction:

    600-cell (120 unit spheres)  +  apex spheres of tetrahedral cells

Everything is computed in the field Q(sqrt5) with exact rational arithmetic, so the
packing (all distances >= 1) and the contact graph (all distances == 1) are exact.

An "apex" of a tetrahedral cell T = {a1,a2,a3,a4} (a K4 of mutually tangent unit spheres)
is a point at distance exactly 1 from all four; it sits on the line through the
circumcentre of T perpendicular to its 3-space, at height sqrt(1 - 3/8) = sqrt(5/8).
Two such apices exist, one on each side.  The apex together with T forms a K5 in the
contact graph (the largest possible clique for congruent unit spheres in R^4).
"""

from __future__ import annotations

from fractions import Fraction
from itertools import permutations, product


# ---------------------------------------------------------------------------
# exact arithmetic in Q(sqrt5):  value = p + q*sqrt(5),  p,q in Q
# ---------------------------------------------------------------------------
class Q5:
    __slots__ = ("p", "q")

    def __init__(self, p=0, q=0):
        self.p = p if isinstance(p, Fraction) else Fraction(p)
        self.q = q if isinstance(q, Fraction) else Fraction(q)

    # ---- arithmetic
    def __add__(self, o):
        o = Q5(o) if not isinstance(o, Q5) else o
        return Q5(self.p + o.p, self.q + o.q)

    __radd__ = __add__

    def __neg__(self):
        return Q5(-self.p, -self.q)

    def __sub__(self, o):
        o = Q5(o) if not isinstance(o, Q5) else o
        return Q5(self.p - o.p, self.q - o.q)

    def __rsub__(self, o):
        return (Q5(o) if not isinstance(o, Q5) else o).__sub__(self)

    def __mul__(self, o):
        o = Q5(o) if not isinstance(o, Q5) else o
        return Q5(self.p * o.p + 5 * self.q * o.q, self.p * o.q + self.q * o.p)

    __rmul__ = __mul__

    def __truediv__(self, o):
        o = Q5(o) if not isinstance(o, Q5) else o
        n = o.p * o.p - 5 * o.q * o.q
        if n == 0:
            raise ZeroDivisionError
        return Q5((self.p * o.p - 5 * self.q * o.q) / n, (self.q * o.p - self.p * o.q) / n)

    def __rtruediv__(self, o):
        return (Q5(o) if not isinstance(o, Q5) else o).__truediv__(self)

    def __eq__(self, o):
        if not isinstance(o, Q5):
            o = Q5(o)
        return self.p == o.p and self.q == o.q

    def __hash__(self):
        return hash((self.p, self.q))

    def __repr__(self):
        return f"({self.p}+{self.q}*sqrt5)"

    # ---- order (exact)
    def _cmp_key(self):
        """sign of (p + q*sqrt5) as an exact integer sign."""
        p, q = self.p, self.q
        if q == 0:
            return (p > 0) - (p < 0)
        if p == 0:
            return (q > 0) - (q < 0)
        if p > 0 and q > 0:
            return 1
        if p < 0 and q < 0:
            return -1
        # opposite signs: compare squares
        if p > 0:  # p > 0 > q : sign positive iff p^2 > 5q^2
            return 1 if p * p > 5 * q * q else (-1 if p * p < 5 * q * q else 0)
        else:      # q > 0 > p : sign positive iff 5q^2 > p^2
            return 1 if 5 * q * q > p * p else (-1 if 5 * q * q < p * p else 0)

    def sign(self):
        return self._cmp_key()

    def __lt__(self, o):
        o = Q5(o) if not isinstance(o, Q5) else o
        return (self - o).sign() < 0

    def __le__(self, o):
        o = Q5(o) if not isinstance(o, Q5) else o
        return (self - o).sign() <= 0

    def __gt__(self, o):
        o = Q5(o) if not isinstance(o, Q5) else o
        return (self - o).sign() > 0

    def __ge__(self, o):
        o = Q5(o) if not isinstance(o, Q5) else o
        return (self - o).sign() >= 0

    def is_zero(self):
        return self.p == 0 and self.q == 0

    def to_float(self):
        return float(self.p) + float(self.q) * 5 ** 0.5

    # ---- exact square root inside Q(sqrt5), or None
    def sqrt(self):
        """return s in Q(sqrt5) with s*s == self, else None."""
        if self.is_zero():
            return Q5(0)
        p, q = self.p, self.q
        if q == 0:
            # (u + v*sqrt5)^2 = p  ->  either v = 0, u^2 = p   or   u = 0, 5v^2 = p
            u = _frac_sqrt(p) if p >= 0 else None
            if u is not None:
                return Q5(u)
            v = _frac_sqrt(p / 5) if p >= 0 else None
            if v is not None:
                return Q5(0, v)
            return None
        # need (u + v*sqrt5)^2 = p + q*sqrt5 :  u^2+5v^2 = p, 2uv = q
        # z = u^2 satisfies  z^2 - p z + 5q^2/4 = 0  =>  z = (p ± sqrt(p^2-5q^2))/2
        disc = p * p - 5 * q * q
        d = _frac_sqrt(disc)
        if d is None:
            return None
        for z in ((p + d) / 2, (p - d) / 2):
            u2 = _frac_sqrt(z)
            if u2 is not None and u2 != 0:
                v = q / (2 * u2)
                return Q5(u2, v)
        return None


def _frac_sqrt(x: Fraction):
    """exact rational square root of a nonnegative Fraction, else None"""
    if x < 0:
        return None
    n, d = x.numerator, x.denominator
    rn = _isqrt(n)
    rd = _isqrt(d)
    if rn is None or rd is None:
        return None
    return Fraction(rn, rd)


def _isqrt(n: int):
    if n < 0:
        return None
    r = int(n ** 0.5)
    for c in (r - 1, r, r + 1):
        if c >= 0 and c * c == n:
            return c
    return None


SQ5 = Q5(0, 1)          # sqrt5
PHI = Q5(Fraction(1, 2), Fraction(1, 2))   # (1+sqrt5)/2
HALF = Q5(Fraction(1, 2))


def V(*xs):
    return tuple(Q5(x) if not isinstance(x, Q5) else x for x in xs)


def dot(u, v):
    s = Q5(0)
    for a, b in zip(u, v):
        s = s + a * b
    return s


def sqd(u, v):
    return dot(tuple(a - b for a, b in zip(u, v)), tuple(a - b for a, b in zip(u, v)))


# ---------------------------------------------------------------------------
# exact 600-cell, scaled by phi so that the minimum distance is exactly 1
# ---------------------------------------------------------------------------
def _even_perms():
    out = []
    for p in permutations(range(4)):
        s = 1
        pl = list(p)
        for i in range(4):
            for j in range(i + 1, 4):
                if pl[i] > pl[j]:
                    s = -s
        if s == 1:
            out.append(tuple(pl))
    return out


def six_hundred_cell_unit(scaled=True):
    """120 vertices of the 600-cell; with scaled=True the minimum distance is exactly 1."""
    one, zero = Q5(1), Q5(0)
    half = Q5(Fraction(1, 2))
    invphi = Q5(Fraction(-1, 2), Fraction(1, 2))   # 1/phi = phi - 1
    b1 = set()
    for a in range(4):
        for s in (1, -1):
            v = [zero] * 4
            v[a] = Q5(s)
            b1.add(tuple(v))
    b2 = set()
    for sg in product([1, -1], repeat=4):
        b2.add(tuple(Q5(Fraction(s, 2)) for s in sg))
    b3 = set()
    for p in _even_perms():
        for s1, s2, s3 in product([1, -1], repeat=3):
            base = [zero, s1 * half, s2 * PHI * half, s3 * invphi * half]
            b3.add(tuple(base[i] for i in p))
    assert len(b1) == 8 and len(b2) == 16 and len(b3) == 96
    pts = b1 | b2 | b3
    assert len(pts) == 120
    if scaled:                      # multiply by phi: circumradius phi -> phi^2, min distance 1
        pts = {tuple(PHI * x for x in v) for v in pts}
        assert len(pts) == 120
    return sorted(pts, key=lambda v: [x.to_float() for x in v])


# ---------------------------------------------------------------------------
# exact linear algebra over Q(sqrt5)
# ---------------------------------------------------------------------------
def solve_linear(M, rhs):
    """Solve M w = rhs over Q(sqrt5). Returns (particular solution, null-space basis)."""
    rows = [[M[i][j] for j in range(len(M[0]))] + [rhs[i]] for i in range(len(M))]
    ncol = len(M[0])
    piv = []
    r = 0
    for c in range(ncol):
        pr = None
        for i in range(r, len(rows)):
            if not rows[i][c].is_zero():
                pr = i
                break
        if pr is None:
            continue
        rows[r], rows[pr] = rows[pr], rows[r]
        inv = Q5(1) / rows[r][c]
        rows[r] = [x * inv for x in rows[r]]
        for i in range(len(rows)):
            if i != r and not rows[i][c].is_zero():
                f = rows[i][c]
                rows[i] = [a - f * b for a, b in zip(rows[i], rows[r])]
        piv.append(c)
        r += 1
        if r == len(rows):
            break
    for i in range(r, len(rows)):
        if all(rows[i][j].is_zero() for j in range(ncol)) and not rows[i][ncol].is_zero():
            raise ValueError("inconsistent system")
    free = [c for c in range(ncol) if c not in piv]
    part = [Q5(0)] * ncol
    for i, c in enumerate(piv):
        part[c] = rows[i][ncol]
    basis = []
    for f in free:
        v = [Q5(0)] * ncol
        v[f] = Q5(1)
        for i, c in enumerate(piv):
            v[c] = -rows[i][f]
        basis.append(v)
    return part, basis


def apexes(cell, pts):
    """The two points at distance exactly 1 from all four vertices of the cell."""
    a1 = pts[cell[0]]
    M, rhs = [], []
    for v in cell[1:]:
        av = pts[v]
        M.append([av[k] - a1[k] for k in range(4)])
        rhs.append((dot(av, av) - dot(a1, a1)) / Q5(2))
    w0, basis = solve_linear(M, rhs)
    assert len(basis) == 1, len(basis)
    n = basis[0]
    A = dot(n, n)
    d0 = tuple(w0[k] - a1[k] for k in range(4))
    B = Q5(2) * dot(n, d0)
    C = dot(d0, d0) - Q5(1)
    disc = B * B - Q5(4) * A * C
    s = disc.sqrt()
    if s is None:
        raise ValueError("discriminant not a square in Q(sqrt5)")
    out = []
    for sign in (1, -1):
        t = (-B + (s if sign == 1 else -s)) / (Q5(2) * A)
        out.append(tuple(w0[k] + t * n[k] for k in range(4)))
    return out


# ---------------------------------------------------------------------------
# exact construction of the full packing
# ---------------------------------------------------------------------------
def exact_contacts(pts, tol=None):
    """all pairs (i,j) with |p_i - p_j|^2 exactly 1; also asserts min distance >= 1"""
    n = len(pts)
    E, close = set(), []
    mind = None
    for i in range(n):
        for j in range(i + 1, n):
            d = sqd(pts[i], pts[j])
            if mind is None or d < mind:
                mind = d
            s = (d - Q5(1)).sign()
            if s == 0:
                E.add((i, j))
            elif s < 0:
                close.append((i, j, d))
    return E, close, mind


def tetrahedral_cells(pts, E):
    """all 4-cliques of the contact graph on the 600-cell (the tetrahedral cells + extra K4s)"""
    adj = [set() for _ in pts]
    for i, j in E:
        adj[i].add(j)
        adj[j].add(i)
    out = []
    for a in range(len(pts)):
        for b in sorted(adj[a]):
            if b < a:
                continue
            for c in sorted(adj[a] & adj[b]):
                if c < b:
                    continue
                for d in sorted(adj[a] & adj[b] & adj[c]):
                    if d < c:
                        continue
                    out.append((a, b, c, d))
    return out


def admissible_apexes(pts, cells):
    """apex of each cell that does not overlap any vertex: (point, cell, contacts)"""
    n = len(pts)
    out = []
    for cell in cells:
        try:
            ap = apexes(cell, pts)
        except ValueError:
            continue
        for w in ap:
            ds = [sqd(w, pts[i]) for i in range(n)]
            if any(d < Q5(1) for d in ds):
                continue
            con = tuple(i for i in range(n) if ds[i] == Q5(1))
            out.append((w, cell, con))
    return out


def compatible_subset(apex_list, seed=0):
    """greedy set of mutually compatible apexes (pairwise distance >= 1), exact check"""
    m = len(apex_list)
    pts = [a[0] for a in apex_list]
    # float pre-filter for speed
    import random
    F = [[x.to_float() for x in p] for p in pts]
    def fdist(i, j):
        return sum((F[i][k] - F[j][k]) ** 2 for k in range(4)) ** 0.5
    rng = random.Random(seed)
    order = list(range(m))
    rng.shuffle(order)
    chosen = []
    banned = [False] * m
    for i in order:
        if banned[i]:
            continue
        ok = True
        for j in chosen:
            if sqd(pts[i], pts[j]) < Q5(1):
                ok = False
                break
        if not ok:
            banned[i] = True
            continue
        chosen.append(i)
        for j in range(m):
            if not banned[j] and j != i and fdist(i, j) < 1 - 1e-9:
                banned[j] = True
    return chosen
