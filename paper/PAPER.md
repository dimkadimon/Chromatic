# Exact chromatic numbers for sphere-packing contact graphs

*Dmitry Kamenetsky — December 2026 — arXiv source: [`main.tex`](main.tex) · compiled: [`main.pdf`](main.pdf)*

---

## Abstract

Let $\chi_c(d)$ be the supremum of the chromatic numbers of contact graphs of finite packings of
congruent unit spheres in $\mathbb{R}^d$. We determine two new exact values for specific packings.

**(i)** There is a packing of **100 congruent unit spheres in $\mathbb{R}^{22}$** whose contact
graph has chromatic number **exactly 50**. The largest previously published lower bound at $d=22$
is 45; for this very graph the literature records only Hoffman's bound $80/3 \approx 26.7$.

**(ii)** There is a packing of **11 congruent unit spheres in $\mathbb{R}^4$** whose contact graph
has chromatic number **exactly 6**. Dimension 4 is absent from the published tables we consulted,
where only the lifted value 5 is available.

Both rest on one elementary pivot: a packing with no independent triple has
$\chi \ge \lceil n/2\rceil$. In (i) the packing is two-distance with rational coordinates, so the
pivot applies with no search; in (ii) it comes from the 600-cell with an apex on each of its 600
regular simplices, and the pivot is met by an explicit reduction. All certificates are exact —
rational arithmetic in (i), $\mathbb{Q}(\sqrt5)$ in (ii) — and machine-checked. Code and
certificates: <https://github.com/dimkadimon/Chromatic>.

---

## 1. Introduction

For a finite packing $P \subset \mathbb{R}^d$ of congruent unit spheres (all pairwise centre
distances $\ge 1$), let $G(P)$ be its **contact graph**: an edge for each pair of centres at
distance exactly 1. Write $\chi_c(d) = \sup_P \chi(G(P))$.

*Model warning.* Throughout, *congruent* unit spheres. Packings of balls with *arbitrary* radii,
and chromatic numbers of point sets with unrestricted distances, are different problems with
different values. The lifting lemmas behind several tabulated bounds apply to arbitrary radii.

| $d$ | best published $\chi_c(d) \ge$ | how | exact? |
|---|---|---|---|
| 3 | 6 | Maehara's technique | no, $6 \le \chi_c(3) \le 9$ |
| **4** | **5** | lifting from $d=3$ only | no — **this paper: 6** |
| 5 | 8 | Cantwell: halved 5-cube (Clebsch) | no |
| 6 | 9 | Chen: $d = q^3-q^2+q$, $q=2$ | no |
| 7 | 14 | Ismailescu–Lee–Lee: $\chi \ge 2d$ | no |
| 21 | 42 | Ismailescu–Lee–Lee, $d = q^2-q+1$, $q=5$ | no |
| **22** | **45** | Chen, Delsarte graph | no — **this paper: 50, exact** |

General bounds: $d+2$ (trivial), $d+3$ (Maehara), $d+4$ for $d = 2^k-2$ (Linial–Meshulam–Tarsi).
Dimension 4 is not of the form $q^3-q^2+q$, $q^2-q+1$ or $2^k-2$, and no mechanism producing a
6-chromatic *point set* in $\mathbb{R}^4$ produces a packing.

**Theorem A (dimension 22).** There is a packing of 100 congruent unit spheres in $\mathbb{R}^{22}$
with exactly 3850 contacts and chromatic number exactly 50. Coordinates can be taken rational and
all 4950 squared distances are rational — $2/5$ on the contacts, $3/5$ otherwise. Hence
$\chi_c(22) \ge 50 > 45$.

**Theorem B (dimension 4).** There is a packing of 11 congruent unit spheres in $\mathbb{R}^4$ with
36 contacts, independence number 2, clique number 4 and chromatic number exactly 6. Coordinates lie
in $\mathbb{Q}(\sqrt5)^4$. Hence $\chi_c(4) \ge 6 > 5$.

## 2. The pivot

**Lemma.** If $P$ is a packing of congruent unit spheres with contact graph $G(P)$ of independence
number $\alpha$, then $\chi(G(P)) \ge \lceil |P|/\alpha \rceil$. In particular, a packing with no
independent triple satisfies $\chi \ge \lceil n/2 \rceil$.

*Proof.* Every colour class is independent, hence has at most $\alpha$ centres. ∎

Remarks. (a) $\chi \ge n/\alpha$ is the colour-class device of Ismailescu–Lee–Lee; its sharpest
case $\alpha = 2$ is exactly Cantwell's argument in dimension 5 ($n = 16$, $\alpha = 2$, so
$\chi \ge 8$, with an explicit 8-colouring giving equality). (b) The same device underlies the
classical arguments for the Moser spindle and Nechushtan's set, but those concern
*unit-distance graphs*, not packings — the spindle's minimum pairwise distance is well below 1, so
it gives no bound for $\chi_c(2)$. In the packing model the known instances are Cantwell's in
dimension 5 and the two constructions here. (c) A set with $\alpha = 2$ is precisely an
*almost-equidistant* set (Balko–Pór–Scheucher–Swanepoel–Valtr): among any three points some two are
at unit distance. So the lemma converts any almost-equidistant set that is at the same time a
packing with all distances $\ge 1$ into a chromatic bound.

## 3. Two-distance sets from triangle-free strongly regular graphs

**Lemma (srg → packing → exact $\chi$).** Let $G$ be a connected regular triangle-free graph on $n$
vertices with adjacency matrix $A$, smallest eigenvalue $\lambda$ of multiplicity $m$, and
$Q = \prod_{\mu \ne \lambda} (A-\mu I)/(\lambda-\mu)$ the orthogonal projector onto the
$\lambda$-eigenspace. Then the $n$ rows $q_1,\dots,q_n$ of $Q$ span $\mathbb{R}^m$, the squared
distances $|q_i-q_j|^2$ take at most the two values $t_{\text{adj}}$ ($i \sim j$) and
$t_{\text{non}}$ ($i \nsim j$), and when $t_{\text{non}} < t_{\text{adj}}$ the points
$t_{\text{non}}^{-1/2} q_i$ form a packing of $n$ congruent unit spheres in $\mathbb{R}^m$ whose
contact graph is the **complement** $\overline G$. Since $G$ is triangle-free, $\omega(G) = 2$, so
$\alpha(\overline G) = 2$ and $\chi \ge \lceil n/2 \rceil$; a perfect matching of $G$ is an explicit
colouring with $\lceil n/2 \rceil$ colours, hence $\chi = \lceil n/2 \rceil$ **exactly**.

For every triangle-free strongly regular graph the two non-principal eigenvalues are integers, so
$Q$ is a rational matrix and all squared distances are rational — all checks are exact.

| graph | $n$ | $k$ | $d = m$ | $\alpha$ | $\chi$ (exact) | published at that $d$ |
|---|---|---|---|---|---|---|
| Petersen | 10 | 3 | 4 | 2 | 5 | 5 |
| Clebsch | 16 | 5 | 5 | 2 | **8** | 8 (Cantwell) |
| Gewirtz | 56 | 10 | 20 | 2 | **28** | 27 (Chen) — *graph not built here* |
| Hoffman–Singleton | 50 | 7 | 21 | 2 | 25 | 42 (ILL 2026) |
| $M_{22}$ | 77 | 16 | 21 | 2 | 39 | 42 (ILL 2026) |
| **Higman–Sims** | 100 | 22 | **22** | 2 | **50** | 45 (Chen); $80/3$ for this graph |

## 4. Dimension 22: one hundred spheres, fifty colours

*The graph.* Take the Witt design $S(3,6,22)$: 22 points, 77 hexads, every triple in exactly one
hexad. The Higman–Sims graph $G$ has vertices $22 \text{ points} \cup 77 \text{ hexads} \cup
\{\infty\}$: $\infty$ is adjacent to every point, a point to the hexads containing it, two hexads
iff disjoint. Counting gives 1100 edges, 22-regularity, no triangle, 6 common neighbours for every
non-edge: $G = \mathrm{srg}(100,22,0,6)$ with spectrum $22^1, 2^{77}, (-8)^{22}$.

*The set.* The smallest eigenvalue $-8$ has multiplicity $m = 22$; $Q = (A-22I)(A-2I)/300$ is the
exact rational projector, trace 22, and its rows span $\mathbb{R}^{22}$. The squared distances are
$2/5$ for non-adjacent pairs and $3/5$ for adjacent ones. Rescaling by $\sqrt{5/2}$ gives 100
centres in $\mathbb{R}^{22}$ with squared distances 1 (on the 3850 non-adjacent pairs — the
contacts) and $3/2$ (on the 1100 adjacent pairs): a packing of 100 congruent unit spheres with
contact graph $\overline G$.

*The chromatic number.* $G$ has no triangle, so $\alpha(\overline G) = 2$ and the pivot gives
$\chi \ge 50$; a perfect matching of $G$ gives 50 far pairs, i.e. an explicit 50-colouring. Hence
$\chi = 50$ exactly. Verified in exact rational arithmetic, including the pivot's hypothesis on all
$\binom{100}{3} = 161\,700$ triples.

*Novelty note.* The construction is not new — $\overline G$ appears in Chen's Table 1 as a packing
in dimension 22, evaluated as $80/3$, and in the 2009 MathOverflow summary. The exact value 50 is
new. Hoffman's bound is blind to triangle-freeness, which is exactly what the pivot exploits:
$n/\alpha = 50 \gg 80/3$.

## 5. Dimension 4: eleven spheres, six colours

In $\mathbb{R}^4$ the srg route stops at 10 spheres and $\chi = 5$ (Petersen row); among the known
triangle-free strongly regular graphs Petersen is the only one of dimension 4. A purely geometric
construction goes one sphere and one colour further.

*600-cell and apexes.* Take the 600-cell scaled to unit circumradius: 120 centres in
$\mathbb{Q}(\sqrt5)^4$, 720 contacts, 12-regular, and 600 tetrahedral cells, each a regular simplex
of side 1. Four points at mutual distance 1 span an affine 3-space, so their equidistant locus is a
**line**; the two points of that line at distance 1 from all four are the *apexes* of the cell
(distance $\sqrt{10}/4$ from its centre). Apex + cell = $K_5$, the largest clique a congruent unit
sphere contact graph can have in $\mathbb{R}^4$. There are 1200 apexes; a greedy compatible
selection followed by reduction to a critical sub-packing leaves 11 centres.

*The 11 spheres.* With $\varphi = (1+\sqrt5)/2$, $h = \varphi/2$, $g = (3+\sqrt5)/4$,
$e = (\sqrt5-1)/4$:

| | | | |
|---|---|---|---|
| $p_0=(-h,h,h,h)$ | $p_1=(-\tfrac12,0,g,h)$ | $p_2=(0,\tfrac12,h,g)$ | $p_3=(0,h,g,\tfrac12)$ |
| $p_4=(0,g,\tfrac12,h)$ | $p_5=(-\tfrac12,\varphi,g,h)$ | $p_6=(-\tfrac12,g,h,\varphi)$ | $p_7=(-h,\tfrac12,g,\varphi)$ |
| $p_8=(e,g,g,g)$ | $p_9=(-h,h,h+1,h)$ | $p_{10}=(0,\tfrac12,h+1,g)$ | |

Exact arithmetic in $\mathbb{Q}(\sqrt5)$: all 55 pairwise squared distances are $\ge 1$, exactly 36
equal 1; degrees $8,6,8,8,6,6,6,6,6,6,6$; clique number 4; independence number 2 (all 165 triples
contain a contact pair, so $\chi \ge 6$); the colouring
$\{p_0,p_{10}\},\{p_1,p_4\},\{p_2,p_5\},\{p_3,p_6\},\{p_7,p_8\},\{p_9\}$ gives $\chi \le 6$. Hence
$\chi = 6$ exactly. The graph is vertex-critical: deleting any sphere leaves a 5-colourable graph.

*Sharpness within the method.* Balko–Pór–Scheucher–Swanepoel–Valtr prove $f(4) \le 13$ for
almost-equidistant sets in $\mathbb{R}^4$, so the pivot cannot exceed 7, and 7 needs a 13-point set,
which their conjecture $f(4) = 12$ denies. Our 11 spheres are maximal for their configuration: a
12th centre must be at distance exactly 1 from one endpoint of each of the 19 non-contact pairs,
whose graph has **minimum vertex cover 7** — seven simultaneous unit-distance constraints in
$\mathbb{R}^4$ — and indeed no point of the enclosing 316-sphere packing can be added. Going beyond
6 needs a different gadget.

*Why the spectral method misses dimension 4.* Chen's method needs an eigenspace multiplicity equal
to the target dimension and a large Hoffman bound. The known Smith graphs give dimensions among
$5,6,20,21,22,\dots$; dimension 4 is not among them, and the one construction that reaches it
(Petersen) gives only $\chi = 5$, the lifted value.

## 6. Exactness and reproducibility

- **Dimension 22.** Hexads of $S(3,6,22)$ hard-coded and re-verified (each of the 1540 triples in
  exactly one hexad); $Q$ verified symmetric, idempotent, $AQ = -8Q$, trace 22, in exact rational
  arithmetic; pivot hypothesis checked on all 161 700 triples; an independent verifier reads only the
  certificate and recomputes everything from the rational coordinates.
- **Dimension 4.** The 11 centres and 36 contacts hard-coded in $\mathbb{Q}(\sqrt5)^4$; squared
  distances and signs decided exactly; $\alpha = 2$ checked on all 165 triples; 6-colourability and
  5-colouring infeasibility by two independent SAT solvers plus backtracking.
- **Dimension 5** (Clebsch row) admits a fully *integer* certificate: the 16 even-weight sign
  vectors of $\{\pm1\}^5$, scaled by $1/(2\sqrt2)$, have squared distances exactly
  $\text{Hamming}/2 \in \{1,2\}$; $\alpha = 2$ and an explicit colouring with eight classes of two
  give $\chi = 8$ with no floating point anywhere.

All code and certificates: <https://github.com/dimkadimon/Chromatic> (MIT licence).

## 7. Concluding remarks

Two exact values, $\chi = 50$ in $\mathbb{R}^{22}$ and $\chi = 6$ in $\mathbb{R}^4$, both from the
same pivot — once through a two-distance set from a triangle-free strongly regular graph, once
through the geometry of the 600-cell.

(a) Systematic use of the pivot against tables of almost-equidistant sets: Yi–Bu–Gill give
$f(22) \ge 100$ (our case) and $f(d) > 2d+4$ for $20 \le d \le 57$; wherever such a set is also a
packing with all distances $\ge 1$ — in particular whenever it is two-distance — it gives
$\chi \ge \lceil n/2\rceil$, which for large $n$ should dominate the published per-dimension
bounds over a range of dimensions.

(b) The upper side: nothing here constrains $\chi_c(d)$ from above, and the bound
$\chi_c(d) \le \kappa(d) + 1$ from the kissing number is far away. Whether $\chi_c(4) = 6$ is open.

(c) *Relation to $\chi(\mathbb{R}^d)$.* A set with $\alpha = 2$ gives
$\chi(\mathbb{R}^d) \ge \lceil n/2 \rceil$ with no packing hypothesis, so Theorems A and B also
give $\chi(\mathbb{R}^{22}) \ge 50$ and $\chi(\mathbb{R}^4) \ge 6$. Both are far below the
classical bounds ($9 \le \chi(\mathbb{R}^4)$; $(1.239\ldots+o(1))^d \le \chi(\mathbb{R}^d)$),
and necessarily so: an almost-equidistant set is a Rogers $(M,2,1)$-critical configuration, and
since $f(d) = O(d^{4/3})$ that method is capped at $O(d^{4/3})$ — subexponential against the
exponential lower bounds. The results above concern the packing model $\chi_c$, not the
Hadwiger–Nelson problem.

## References

1. M. Balko, A. Pór, M. Scheucher, K. Swanepoel, P. Valtr, *Almost-equidistant sets*, Graphs and
   Combinatorics **36** (2020) 729–742. arXiv:1706.06375.
2. K. Cantwell, *Chromatic number of graphs of tangent closed balls*, MathOverflow 8488 (2015).
3. H. Chen, *Ball packings with high chromatic numbers from strongly regular graphs*, Discrete Math.
   **340** (2017) 1645–1650. arXiv:1502.02070.
4. D. Ismailescu, J. Lee, S. Lee, *A lower bound for the chromatic number of ball-packing graphs*,
   arXiv:2611.23767 (2026).
5. N. Linial, R. Meshulam, M. Tarsi, *Incidence matrices and integral points on certain
   hypersimplices*, J. Combin. Theory Ser. A **95** (2001) 98–117.
6. H. Maehara, *Space graphs and sphere packings*, Graphs and Combinatorics **23** (2007) 307–320.
7. MathOverflow, *Chromatic number of graphs of tangent closed balls*, question 8232 (2009).
8. H. Yi, B. Bu, K. Gill, *Almost-equidistant sets and triangle-free graphs*, Zenodo,
   doi:10.5281/zenodo.23661262 (2026).
9. J. I. Kokkala, P. R. J. Östergård, *The chromatic number of the halved cube graph* (2018).
