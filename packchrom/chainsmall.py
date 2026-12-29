"""
SMALLER 5-CHROMATIC PACKINGS: THE GENERAL (NON-PLANAR, NON-CONSTANT-TURN) CHAIN
=============================================================================

`packchrom/chainscan.py` scans only the *constant-turn planar* family.  Here
the chain is allowed to turn by any angle in any plane:

    anchors  X_0, ..., X_k   with   |X_{i-1} X_i| = L = 2*sqrt(2/3)
    and the closing chord      |X_0 X_k| = 1
    and one equilateral triangle T_j per link, lying in the plane through the
    link's midpoint perpendicular to the link, with a free azimuth alpha_j.

The colouring argument is unchanged: every proper 4-colouring forces
colour(X_0) = ... = colour(X_k), while |X_0 X_k| = 1 contradicts it.

Free parameters: the k link directions (2 angles each) plus the k azimuths,
subject to the single equality constraint |X_0 X_k| = 1.  The objective is the
smallest distance over all NON-structural pairs; a value >= 1 means a genuine
packing.  The structural pairs are the triangle edges, the triangle-anchor
edges and the closing chord.

Run:  python3 -m packchrom.chainsmall
"""

import itertools
import math

import numpy as np
from scipy.optimize import minimize

L = 2.0 * math.sqrt(2.0 / 3.0)
R = 1.0 / math.sqrt(3.0)


def frame(u):
    """Two unit vectors spanning the plane perpendicular to the unit vector u."""
    u = u / np.linalg.norm(u)
    a = np.array([0.0, 0.0, 1.0]) if abs(u[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    e1 = np.cross(u, a)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(u, e1)
    return e1, e2


def build(k, p):
    """p = [th_0, ph_0, th_1, ph_1, ..., az_0, ..., az_{k-1}].

    Returns (points, chord_length)."""
    dirs = []
    for i in range(k):
        th, ph = p[2 * i], p[2 * i + 1]
        dirs.append(np.array([math.cos(th) * math.sin(ph),
                              math.sin(th) * math.sin(ph),
                              math.cos(ph)]))
    az = p[2 * k:3 * k]
    X = [np.zeros(3)]
    for i in range(k):
        X.append(X[-1] + L * dirs[i])
    chord = float(np.linalg.norm(X[k]))
    P = [X[j].copy() for j in range(k + 1)]
    for j in range(k):
        e1, e2 = frame(dirs[j])
        mid = (X[j] + X[j + 1]) / 2
        for r in range(3):
            a = az[j] + r * 2 * math.pi / 3
            P.append(mid + R * (math.cos(a) * e1 + math.sin(a) * e2))
    return np.array(P), chord


def structural(k):
    S = set()
    for j in range(k):
        for a in range(3):
            for b in range(a + 1, 3):
                S.add(tuple(sorted((k + 1 + 3 * j + a, k + 1 + 3 * j + b))))
        for i in range(3):
            S.add(tuple(sorted((k + 1 + 3 * j + i, j))))
            S.add(tuple(sorted((k + 1 + 3 * j + i, j + 1))))
    S.add(tuple(sorted((0, k))))
    return S


def free_distances(P, S):
    D = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=-1)
    out = []
    for i, j in itertools.combinations(range(len(P)), 2):
        key = tuple(sorted((i, j)))
        if key not in S:
            out.append((float(D[i, j]), key))
    return out


def softmin(vals, tau=0.02):
    v = np.array(vals)
    m = v.min()
    return m - tau * math.log(np.exp(-(v - m) / tau).sum())


def objective(p, k, tau=0.02):
    P, chord = build(k, p)
    S = structural(k)
    D = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=-1)
    bad = 0.0
    vals = []
    for i, j in itertools.combinations(range(len(P)), 2):
        key = tuple(sorted((i, j)))
        if key in S:
            if abs(D[i, j] - 1.0) > 1e-7:
                bad += 1.0
        else:
            vals.append(float(D[i, j]))
    if not vals:
        return 1e6
    return -softmin(vals, tau) + 1e3 * bad


def constant_turn_seed(k, gamma, alpha):
    """A planar constant-turn configuration as a p-vector (the link directions
    are (cos i*gamma, sin i*gamma, 0), i.e. theta = i*gamma, phi = pi/2)."""
    p = np.empty(3 * k)
    for i in range(k):
        p[2 * i] = i * gamma
        p[2 * i + 1] = math.pi / 2
    for j in range(k):
        p[2 * k + j] = alpha
    return p


def search(k, restarts=40, seed=0, seeds=()):
    rng = np.random.default_rng(seed)
    npar = 3 * k
    cons = ({"type": "eq",
             "fun": lambda p: build(k, p)[1] - 1.0,
             "jac": lambda p: np.zeros(npar)},)

    def local(p0):
        p0 = np.asarray(p0, float)
        # repair the closure first
        r0 = minimize(lambda p: 1e3 * (build(k, p)[1] - 1.0) ** 2, p0,
                      method="Nelder-Mead",
                      options=dict(maxiter=3000, maxfev=3000, xatol=1e-13,
                                   fatol=1e-15))
        p0 = r0.x
        try:
            r = minimize(objective, p0, args=(k,), method="SLSQP",
                         constraints=cons, options=dict(maxiter=600, ftol=1e-13))
            p = r.x
        except Exception:
            p = p0
        # Nelder-Mead polish on the penalised objective
        r2 = minimize(objective, p, args=(k,), method="Nelder-Mead",
                      options=dict(maxiter=20000, maxfev=20000, xatol=1e-13,
                                   fatol=1e-14))
        if r2.fun < objective(p, k):
            p = r2.x
        return p

    best = None
    starts = [np.asarray(s, float) for s in seeds]
    for t in range(restarts):
        if t < len(starts):
            p0 = starts[t].copy()
        else:
            p0 = np.empty(npar)
            for i in range(k):
                p0[2 * i] = rng.uniform(0, 2 * math.pi)
                p0[2 * i + 1] = rng.uniform(0.25, math.pi - 0.25)
            for j in range(k):
                p0[2 * k + j] = rng.uniform(0, 2 * math.pi)
        p = local(p0)
        P, chord = build(k, p)
        fd = free_distances(P, structural(k))
        if not fd:
            continue
        m, w = min(fd)
        cerr = abs(chord - 1.0)
        score = m if cerr < 1e-4 else -1.0
        if best is None or score > best[0]:
            best = (score, m, cerr, p.copy(), w, P.copy())
    return best


def main():
    import json
    from packchrom import chainscan
    print("=" * 74)
    print("GENERAL CHAIN: can a 4-link (or 3-link) chain be a valid packing?")
    print("=" * 74)
    out = {}
    for k in (2, 3, 4, 5):
        # seeds: the best constant-turn planar configurations of chainscan.py
        seeds = []
        tab = chainscan.scan(kmin=k, kmax=k)
        g = tab[k]["gamma_deg"]
        if g is not None:
            # scan the azimuth of the constant-turn configuration in this
            # module's convention and use the best few as seeds
            best_az = []
            for azdeg in range(0, 360, 2):
                p = constant_turn_seed(k, math.radians(g), math.radians(azdeg))
                P, chord = build(k, p)
                fd = free_distances(P, structural(k))
                if fd:
                    best_az.append((min(fd)[0], azdeg))
            best_az.sort(reverse=True)
            for _, azdeg in best_az[:5]:
                seeds.append(constant_turn_seed(k, math.radians(g),
                                                math.radians(azdeg)))
        b = search(k, restarts=30, seed=100 + k, seeds=seeds)
        score, m, cerr, p, w, P = b
        print("  k=%d  %2d points   best min non-structural distance = %.9f"
              "   |chord-1| = %.2e   worst pair %s"
              % (k, 4 * k + 1, m, cerr, w))
        out[k] = dict(best_min_nonstructural=m, chord_error=cerr,
                      worst_pair=list(w) if w else None,
                      n_points=4 * k + 1,
                      valid=bool(m >= 1.0 and cerr < 1e-6))
    with open("/home/user/results/chainsmall.json", "w") as fh:
        json.dump(out, fh, indent=1)
    print("\n  results/chainsmall.json")


if __name__ == "__main__":
    main()
