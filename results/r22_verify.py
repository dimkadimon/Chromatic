"""
Independent verifier for results/r22_higman_sims_certificate.json.
Reads ONLY the JSON: rational coordinates, contacts, colouring.  Recomputes everything with
the fractions module.  Usage:  python3 results/r22_verify.py [path]
"""
import json, sys, itertools
from fractions import Fraction as F

path = sys.argv[1] if len(sys.argv) > 1 else "results/r22_higman_sims_certificate.json"
c = json.load(open(path))
Q = [[F(x) for x in row] for row in c["coordinates_rational"]]
n = len(Q); assert n == c["n_spheres"]
contacts = {(min(a, b), max(a, b)) for a, b in c["contacts"]}
print(f"{n} points, {len(contacts)} claimed contacts, dimension claimed {c['dimension']}")

# 1. squared distances, exactly
d2 = {}
for i in range(n):
    for j in range(i + 1, n):
        d2[(i, j)] = Q[i][i] + Q[j][j] - 2 * Q[i][j]
vals = set(d2.values())
print(f"squared distances take {len(vals)} value(s): {sorted(vals)}")
small, big = min(vals), max(vals)
assert small > 0, "coincident points"
s = F(1) / small                                    # scale so the minimum is exactly 1
print(f"scaling by 1/sqrt({small}): minimum squared distance becomes exactly 1, "
      f"maximum becomes {big/small}")

# 2. packing + contact graph
unit = {k for k, v in d2.items() if v == small}
assert unit == contacts, f"contact sets differ: {len(unit)} vs {len(contacts)}"
assert all(v >= small for v in d2.values()), "overlap"
print(f"packing verified: all {n*(n-1)//2} pairwise squared distances >= {small}, "
      f"exactly {len(unit)} equal to it  [the unit contacts]")

# 3. rank => dimension (Gram matrix of the rows is Q itself, which is a projector)
assert all(Q[i][j] == Q[j][i] for i in range(n) for j in range(n)), "not symmetric"
assert all(sum(Q[i][k] * Q[k][j] for k in range(n)) == Q[i][j]
           for i in range(n) for j in range(n)), "not idempotent"
rank = sum(Q[i][i] for i in range(n))
print(f"coordinates form a projector of rank {rank} => the configuration spans R^{rank}  [OK]")

# 4. alpha = 2
bad = sum(1 for t in itertools.combinations(range(n), 3)
          if not any((min(x, y), max(x, y)) in contacts for x, y in itertools.combinations(t, 2)))
assert bad == 0, f"{bad} independent triples"
print(f"alpha = 2: all {n*(n-1)*(n-2)//6} triples contain a unit pair  =>  chi >= {-(-n//2)}")

# 5. the colouring
col = c["colouring_50"]
assert max(col) + 1 == 50 and min(col) >= 0
classes = {}
for v, k in enumerate(col):
    classes.setdefault(k, []).append(v)
for k, vs in classes.items():
    for a, b in itertools.combinations(vs, 2):
        assert (min(a, b), max(a, b)) not in contacts, f"colour class {k} has a contact {a},{b}"
print(f"explicit {max(col)+1}-colouring verified: class sizes {sorted(len(v) for v in classes.values())}"
      f"  =>  chi <= {max(col)+1}")
print(f"\n=>  chi = {-(-n//2)} exactly:  a packing of {n} congruent unit spheres in R^{rank} whose")
print(f"    contact graph has chromatic number {max(col)+1}.")
