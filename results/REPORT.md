# Colouring packings of congruent unit spheres

**Scope.** §1–§6 are about ℝ³, where the certified range is 5 ≤ χ_unit(3) ≤ 9.
**§7 is about ℝ⁴ and contains a new exact result: χ_unit(4) ≥ 6**, via an explicitly
verified packing of just **11 congruent unit spheres** whose contact graph has chromatic
number exactly 6 (α = 2, so six colours are forced by pigeonhole).

---

# Part I — three dimensions

**Question.** Take a finite packing of congruent spheres in ℝ³ (no overlaps). Colour the
spheres so that two *touching* spheres get different colours. What is the largest number of
colours that can ever be needed?

Formally, for a point set `P ⊂ ℝ³` with all pairwise distances `≥ 1` (the centres of
unit spheres with disjoint interiors), let `G(P)` be the **tangency graph**: `uv ∈ E`
iff `‖u − v‖ = 1`. Then

```
χ_unit(3)  =  sup over finite equal-sphere packings P of  χ( G(P) )
```

These tangency graphs are called **marble graphs** in the rigidity/biology literature
(the 2-D analogue, for unit discs, is a **penny graph**).

---

## 1. The answer

> ### **5 ≤ χ_unit(3) ≤ 9, and the exact value is open.**

| bound | value | source |
|---|---:|---|
| lower | **5** | Maehara, *On configurations of solid balls in 3-space: chromatic numbers and knotted cycles*, Graphs Combin. **23** (2007) 307–320 |
| upper | **9** | Kertész (1994) — the one-sided kissing number is 8, so every marble graph is 8-degenerate |

This is exactly the range quoted in the most recent survey of the area
(Garamvölgyi & Jordán, 2025, arXiv:2407.10700): *"The maximum possible chromatic number of a
marble graph is between 5 (Maehara, 2007) and 9 (Kertész, 1994), but the exact upper bound
is currently open."*

**New in this report.** The lower bound is reproduced from scratch as an **explicit,
exactly-verified, machine-checkable certificate**: a packing of **21 congruent unit spheres**
whose tangency graph has **chromatic number exactly 5**, with every structural distance
*symbolically* equal to 1 and every other distance bounded below by 1.074365815616 **by
rigorous interval arithmetic** (§2). A scan of the whole family shows that **five links is
the least this construction can use** (§3).

§5 is a systematic attack on the next value, χ = 6. It closes **four** routes with
theorems rather than with failed searches: the "double apex over a 4-chromatic core"
scheme (a common neighbourhood is a circle, so the core would have chromatic number ≤ 3),
**every** palette argument at the 5-colour level (a common neighbourhood is coplanar and
induces a graph of chromatic number ≤ 3, and a K₄ in a marble graph has no common
neighbour at all), the tritetrahedral splices that produce the Nechushtan graph (the
one-point splice is refuted by an interval-arithmetic certificate covering the whole
two-parameter family), and every one-edge extension of the certified 21-sphere graph.

**Why 9 and not 13** — the kissing-number perspective. The ordinary kissing number is
τ₃ = 12 (Schütte–van der Waerden), so a greedy colouring of a *ball* packing gives at most
13 colours. But in an **equal**-sphere packing the argument is stronger: order the spheres
by height. The neighbours of the lowest sphere all lie in an **open half-space** above it,
i.e. they are points of the unit sphere around it that are pairwise at least 60° apart and
all in an open hemisphere. Kertész (1994) (and independently Fejes Tóth–Sachs) showed that
**at most 8** such points exist. Hence every marble graph is 8-degenerate and 9 colours
always suffice. The same 8 is the sharp "one-sided kissing number".

**Why 5** — Maehara's construction, re-derived here (§2). Note that this lower bound is
*not* inherited from the Hadwiger–Nelson-type results for unit-distance graphs; §4 shows
explicitly that the famous χ = 5 and χ = 6 unit-distance witnesses in ℝ³ all overlap
themselves and are therefore **not** packings — and §5 shows that this is not an accident
but a *theorem*: the modern 6-chromatic witnesses are built out of a 5-chromatic component
that provably cannot be realised without overlap.

---

## 2. The construction: 21 spheres, 46 contacts, χ = 5

`packchrom/exactchain.py` builds the point set with **exact algebraic coordinates**
(sympy radicals), proves the structure symbolically, verifies the packing condition with
**rigorous interval arithmetic** (mpmath `iv`, directed rounding), and computes the
chromatic number with the exact DSATUR routine in `packchrom/core.py`.

### 2.1 The geometry

Put

```
b     = sqrt(5 + sqrt(6))                          (algebraic)
s²    = (5 − b)/8 = sin²(γ/2)     c² = (3 + b)/8 = cos²(γ/2)
γ     = 2·arcsin(sqrt(s²))  = 64.383601995…°
L     = 2·sqrt(2/3) = sqrt(8/3)                    (link length)
α     = π                                          (triangle azimuth)
```

so that `cos γ = (b−1)/4`, `sin γ = sqrt((5−b)(3+b))/4` and `cos²γ + sin²γ = 1`.

**Anchors** — a planar chain of `k = 5` links in the plane `z = 0`:

```
X₀ = (0,0,0),    X_j = X_{j−1} + L·(cos((j−1)γ), sin((j−1)γ), 0),   j = 1..5.
```

**Triangles** — for each link `j` let `m_j` be the midpoint of `X_{j−1}X_j`, `u_j` the unit
vector along it, `e_j` the unit vector obtained by rotating `u_j` by +90° inside `xy`,
and `f = (0,0,−1)`. The base triangle `T_j` has vertices

```
t_{j,r} = m_j + (1/sqrt3)·( cos(α + 120°r)·e_j + sin(α + 120°r)·f ),   r = 0,1,2.
```

The packing is `P = {X₀…X₅} ∪ T₁ ∪ … ∪ T₅`: **21 points**.

### 2.2 Why the closing chord is exactly 1

The chord of a constant-turn chain is `|X₀X_k| = L·sin(kγ/2)/sin(γ/2)`. With `u = γ/2`,
`s = sin u` and `s² = (5−b)/8`,

```
sin(5u)/sin(u) = 16s⁴ − 20s² + 5 = 16(s²)² − 20 s² + 5 = sqrt(6)/4      (exact)
```

hence `|X₀X₅|² = (8/3)·(6/16) = 1`. Sympy confirms `sin5u_over_sinu = sqrt(6)/4` and
`chord_squared = 1` with no floating point anywhere.

### 2.3 Why every structural distance is exactly 1

* `|t_{j,r} − t_{j,r'}| = (1/√3)·√3 = 1` — each `T_j` is an equilateral triangle;
* `|t_{j,r} − X_{j−1}|² = (L/2)² + (1/√3)² = 2/3 + 1/3 = 1`, because `m_j − X_{j−1} = (L/2)u_j`
  is orthogonal to both `e_j` and `f`; the same for `X_j`;
* `|X₀X₅| = 1` by §2.2.

That is `3·5 = 15` triangle edges `+ 6·5 = 30` triangle–anchor edges `+ 1` closing edge
= **46 unit contacts**, all verified symbolically (max `|d² − 1| = 0`).

### 2.4 Why the chromatic number is 5

Each `T_j` is a triangle of side 1 and every vertex of `T_j` is at distance 1 from *both*
`X_{j−1}` and `X_j`. So `{X_{j−1}} ∪ T_j` and `{X_j} ∪ T_j` are both K₄'s. In any proper
4-colouring, `T_j` uses three distinct colours and both `X_{j−1}` and `X_j` are adjacent
to all three of them, so both must take the fourth colour:

```
colour(X_{j−1}) = colour(X_j).
```

Chaining, all six anchors `X₀ … X₅` share one colour — but `|X₀X₅| = 1`, so `X₀` and `X₅`
are adjacent. **Contradiction: the contact graph is not 4-colourable.**

The explicit 5-colouring `X_j ↦ j mod 2`, `T_j ↦ {2,3,4}` is verified programmatically, so
**χ = 5 exactly**.

### 2.5 Why it is a genuine packing

All **164** non-structural pairs are checked with rigorous interval arithmetic
(mpmath `iv`, 60 decimal digits, directed rounding):

```
smallest non-structural distance  ≥  1.074365815616148      (rigorous lower bound)
pairs with lower bound < 1                                 0
```

So the 21 unit spheres have **disjoint interiors** and the tangency graph is *exactly* the
46-edge graph above (no accidental extra contacts).

### 2.6 The certificate

`results/five_chromatic_certificate.json` contains the exact coordinates, the label list,
the 46 structural edges, the explicit 5-colouring, and the symbolic closing-chord proof;
`results/five_chromatic_points.npy` contains the numeric point array. Reproduce with

```
python3 -m packchrom.exactchain
```

which re-derives all of the above from scratch and fails loudly if any step breaks.

---

## 3. Five links is the least this family can use

`packchrom/chainscan.py` scans the whole constant-turn family: for each `k = 2…8` it
solves `L·|sin(kγ/2)/sin(γ/2)| = 1` for every root `γ ∈ (0,π)` and every azimuth `α` on a
5° grid, and reports the smallest distance over all non-structural pairs.

| links `k` | points | roots of the closure equation | best min non-structural distance | packing? |
|---:|---:|---:|---:|---|
| 2 | 9 | 144.341° | 0.599242 | **no** (overlap) |
| 3 | 13 | 101.175°, 143.725° | 0.590722 | **no** (overlap) |
| 4 | 17 | 78.590°, 104.478°, 161.410° | 0.898118 | **no** (overlap) |
| **5** | **21** | 64.384°, 81.416°, 130.486°, 158.803° | **1.074366** | **YES** |
| 6 | 25 | 54.566°, 66.544°, 109.966°, 131.304°, 167.501° | 1.186679 | yes |
| 7 | 29 | 47.361°, 56.220°, 95.177°, 111.548°, 144.105°, 164.966° | 1.263614 | yes |
| 8 | 33 | 41.842°, 48.653°, 83.955°, 96.814°, 126.704°, 143.902°, 170.597° | 1.319172 | yes |

The obstruction is geometric and sharp: two links sharing an anchor need a turn angle of
roughly 100° before their equilateral triangles stop overlapping, but closing a 2-, 3- or
4-link chain on itself with a unit chord forces the turns into a range where that
requirement is not met. The first admissible turn angle is `γ = 64.384°`, which needs five
links to give the chain enough "room" to close.

### 3.1 Leaving the constant-turn family does not help

The scan above covers only *planar constant-turn* chains. `packchrom/chainsmall.py`
relaxes everything: the chain may turn by any angle in any plane, and each triangle has
its own azimuth. The free parameters are the `k` link directions (2 angles each) plus the
`k` azimuths, subject to the single equality constraint `|X₀X_k| = 1`; the objective is
the smallest non-structural distance. Started from the best constant-turn configuration
of each `k` and refined with SLSQP (equality-constrained) plus Nelder–Mead:

| links | points | best min non-structural distance found | constant-turn value |
|---:|---:|---:|---:|
| 2 | 9 | 0.599242 | 0.599242 |
| 3 | 13 | 0.590722 | 0.590722 |
| 4 | 17 | 0.897317 | 0.898118 |
| 5 | 21 | 1.073927 | **1.074366** |

The general search never beat the constant-turn configuration (it merely returns to it),
so a 2-, 3- or 4-link chain does not become a packing when the chain is allowed to leave
the plane. Five links remains the minimum for this forcing gadget.

---

## 4. The classical 5-chromatic witnesses are *not* packings

A **unit-distance graph** only requires that non-adjacent pairs be at distance *≠ 1*; a
**packing** requires them to be at distance **> 1**. That is a much stronger condition, and
it is exactly where the classical constructions fail.

### The Raiskii spindle (8 vertices, 18 edges, χ = 5)

The Raiskii graph is the standard χ = 5 witness for χ(ℝ³) ≥ 5. I reconstructed its ℝ³
realisation from scratch (`packchrom/raiskii.py`), exactly:

* `{1,2,6,7}` and `{1,5,6,7}` are both K₄'s sharing the edge `1–6`, so the base is rigid:
  `2` and `5` are the two apexes of the tetrahedron on the triangle `{1,6,7}`;
* `3` and `8` are both at distance 1 from `2` and `7` and at distance 1 from each other
  (the hinged "diamond", dihedral 70.53°);
* `4` is at distance 1 from `3, 5, 7, 8`.

Solving this exactly gives **four congruent realisations**, all with every one of the 18
edges at distance 1 (max error 4·10⁻⁸) and χ = 5 confirmed by the exact colouring routine.

**But the realisation is rigid**, and in it vertices **1 and 3 lie 0.0978 apart**:

```
non-edge distances:  1–3 : 0.0978   1–4 : 0.9498   1–8 : 0.9186
                     3–5 : 0.9498   3–6 : 0.9186   2–4 : 1.6330   2–5 : 1.6330
                     4–6 : 1.6118   5–8 : 1.6118   6–8 : 1.5978
```

So **the Raiskii spindle is not a packing of congruent spheres**: the two spheres would
almost completely interpenetrate.

### The Nechushtan graph (10 vertices, 26 edges, χ = 5) — *exactly*

The Nechushtan graph is the 5-chromatic building block of the whole modern literature on
χ(ℝ³): de Grey (2020) bolts "clamps" containing copies of it onto the three diagonals of a
regular octahedron to obtain a 6-chromatic unit-distance graph in ℝ³. MathWorld (citing
Khalladi 2026) now gives an **exact unit-distance embedding** of the 10-vertex graph.

`packchrom/nechushtan.py` extracts that embedding (Wolfram notebook
`GraphTheory/NechushtanGraph.nb`), re-derives it in sympy, and checks it exactly:

```
vertices 1–4 :  (±1/2, ±1/2, 0)                       (unit square in z = 0)
vertex  5,7  :  (0, ±(√46−2)/16, r₂)
vertex  8,10 :  (0, ±(2+√46)/16, r₁)
vertex  6,9  :  (±5/6, 0, −√23/6)
r₁ = −sqrt((14080 + 512√414)/32768),  r₂ = −sqrt((14080 − 512√414)/32768)
        (the two roots of 1369 − 14080x² + 16384x⁴ = 0)
```

Result: **all 26 edges are exactly at distance 1** (max `|d²−1| = 8.7·10⁻¹⁶⁵`), the
chromatic number is exactly **5**, **but seven of the nineteen non-edge pairs are closer
than 1**:

| pair | distance | | pair | distance |
|---|---:|---|---|---:|
| 5–10 | **0.586302** | | 1–7 | 0.634199 |
| 7–8 | **0.586302** | | 2–5 | 0.634199 |
| 5–7 | 0.597791 | | 3–5 | 0.634199 |
| | | | 4–7 | 0.634199 |

**Why it is 5-chromatic** (verified by brute force in `nechushtan.py`): the graph is two
*tritetrahedral* gadgets — three K₄'s sharing a common edge —

```
gadget A: K4's {1,5,6,8}, {1,4,5,8}, {4,5,8,9}   (shared edge {5,8})
gadget B: K4's {2,3,7,10}, {2,6,7,10}, {3,7,9,10} (shared edge {7,10})
```

sharing the non-adjacent pair {6,9}. In gadget A the shared edge takes two colours, so
the outer 3-edge path `6–1–4–9` is 2-coloured and forces `colour(6) = colour(4)`; gadget B
forces `colour(6) = colour(3)`; but 3 and 4 are adjacent. Brute force confirms there are
**zero** proper 4-colourings.

**The Nechushtan graph is a 5-chromatic unit-distance graph in ℝ³, but it is not a marble
graph.** And Khalladi (2026) proved that *every* realisation of the Nechushtan graph in ℝ³
is congruent to this one up to relabeling — so **no overlap-free realisation exists**.
This is not a search failure; it is a proof that the component on which the modern
6-chromatic witnesses are built cannot be part of a marble graph.

### The modern 6-chromatic witnesses in ℝ³

| witness | vertices | unit edges | pairs at distance < 1 | min distance | packing? |
|---|---:|---:|---:|---:|---|
| Shukla 2026, tetrahedron-free 6-chromatic, coordinates in ℚ(√5)³ (checked in **exact integer arithmetic**) | 108 | 590 | **1503** of 5778 | 0.00929 | **no** |
| de Grey–Haugstrup 2022, 6-chromatic (coordinates from the published list) | 47 | 146 | **375** of 1081 | 0.10220 | **no** |
| de Grey 2020 (60 vertices) and its vertex-identified descendants (Khalladi 2026, 58/59 vertices) | 58–60 | 183–184 | contains a Nechushtan clamp | ≤ 0.58630 | **no** (by §4) |

In the first two cases the published edge list is *exactly* the unit-distance graph
(verified) and the chromatic number is 6, but the spheres overlap heavily. **These are
unit-distance graphs, not packings.** In the third case the overlap is *forced*: each
"clamp" of de Grey's construction is a copy of the Nechushtan graph together with one
octahedron vertex, and by §4 every realisation of that copy overlaps.

### The same happens in 2-D

The Moser spindle (7 vertices, 11 edges, χ = 4) is not a penny graph either: in its
standard realisation the minimum pairwise distance is **0.4574**. This matches the
statement of Garamvölgyi & Jordán (2025): *"the Moser spindle is an example of a graph that
is not realisable as a penny graph."*

---

## 5. What I could not do: no 6-chromatic packing

The natural next step is χ = 6. Five systematic attacks were run; all of them fail, and
four of the failures are *theorems* rather than search results.

**One-edge extension is hopeless (exhaustive).** The 21-vertex contact graph has
`C(21,2) − 46 = 164` non-edges. `packchrom/sixsearch.py` adds each non-edge in turn and
runs the exact DSATUR test on the resulting graph. **Every one of the 164 one-edge
supergraphs is still 5-colourable.** So a 6-chromatic marble graph cannot be obtained by
adding a single tangency to this gadget.

**The forcing gadget is exhausted.** The double tetrahedron (a triangle of three mutually
tangent spheres plus two apices, each tangent to all three) is the *only* mechanism that
forces two spheres to share a colour in every 4-colouring for congruent spheres in ℝ³:
the two apices are the two tetrahedral apexes over the triangle, hence rigidly at distance
`L = 2√(2/3) = 1.63299`. Chaining such gadgets forces all anchors to one colour, and a
tangent pair inside the class is a contradiction. §2 shows this can in fact be realised;
§3 shows five links is the least that works. Any 6-chromatic marble graph would need a
*different* kind of colour forcing — for example a mechanism that forces equality in a
**5**-colouring. §5.1 shows that no such *local* mechanism exists at all (Theorems B
and C): the only force that can make two spheres share a colour in every 4-colouring is
the triangle palette of a double tetrahedron, and there is no 5-colour analogue of it.

This is the structural gap between χ(ℝ³) and χ_unit(3): the packing version needs the
non-edges pushed out to distance > 1, and the published 6-chromatic witnesses are all
built from a component that provably cannot survive that.

**The newest published method also fails in three dimensions (§5.4).** Ismailescu–Lee–Lee
(arXiv:2611.23767, November 2026) obtain their lower bounds without any colouring
argument, by exhibiting contact graphs with a small independence number
(`χ ≥ |V|/α`); their 56-ball construction in ℝ⁷ has α = 4, hence 14 colours. The
method was implemented here in ℝ³ and reaches only `|V|/α = 4.20`.

### 5.1 Three theorems that kill the most natural 6-chromatic schemes

`packchrom/sixstruct.py` records the following. They are geometric facts about
*congruent* spheres, each verified (numerically, and in Theorem C symbolically) in that
module.

**Theorem A — the "double apex over a 4-chromatic core" scheme is impossible.**
The Moser-spindle recipe lifted one level would be: take a 4-chromatic marble graph `H`,
two spheres `u, v` each tangent to *every* vertex of `H`, and add the tangency `u–v`.
Combinatorially the result is not 5-colourable (if `u` and `v` had different colours,
only three would remain for `H`, contradicting `χ(H) = 4`), so it would be 6-chromatic.
Geometrically it is impossible: `u` and `v` are both at distance 1 from every vertex of
`H`, so all of `H` lies on the intersection of the two unit spheres `S(u,1) ∩ S(v,1)`,
which is a **circle**. A graph whose vertices lie on a circle and whose edges are chords
of a fixed length is a subgraph of a circulant graph — a disjoint union of paths and
cycles — and therefore has chromatic number at most 3. So `χ(H) ≤ 3`: contradiction.
There is **no** such gadget.

**Theorem B — no palette argument can reach five colours.**
The forcing in the 5-link chain is a palette argument: the triangle `T_j` uses three
colours and its two apices `X_{j−1}, X_j` must avoid those three, so in a 4-colouring
they coincide. To reach 6 colours one would want the same argument with five colours:
force `colour(X_{j−1}) = colour(X_j)` in every 5-colouring. Here is the obstruction, and
it is stronger than a distance bound.

Let `x, y` be two spheres of a marble graph and `C` their **common neighbourhood** — the
spheres at distance exactly 1 from both. Then `C` lies on the circle
`{p : |p−x| = |p−y| = 1}`, so `C` is coplanar; and two points of that circle are at
distance 1 exactly when their angular separation is one fixed value, so the graph induced
on `C` is a subgraph of a disjoint union of paths and cycles. In particular

```
χ(C) ≤ 3   and   ω(C) ≤ 3.
```

A palette argument can force `colour(x) = colour(y)` in every `k`-colouring only if `C`
is forced to use `k−1` colours; for `k = 5` that needs four colours, and the only way a
set can use four colours in *every* colouring is by containing a K₄ — impossible, since
`C` is coplanar. Hence:

> **In a marble graph, no palette argument can force two spheres to share a colour in
> every 5-colouring — at any distance.**

The double-tetrahedron mechanism works at the 4-colour level exactly because its common
neighbourhood is a **triangle**: a K₃ uses exactly 3 of the 4 available colours, leaving
one for both apices. There is no analogue with four colours, so the 5-chromatic chain
cannot be lifted to 6 colours by *any* palette refinement — not by changing the link
length, not by adding witnesses.

**Corollary (the distance form of the same statement).** The common neighbourhood of two
spheres at distance `d` lies on a circle of radius `√(1 − d²/4)`, and a packing on a
circle of radius `r` holds at most `⌊2π / 2·arcsin(1/2r)⌋` spheres, so four common
neighbours require `r ≥ 1/√2`, i.e. `d ≤ √2 = 1.41421356…`. The chain's link length is
`L = 2√(2/3) = 1.63299316 > √2`, so even the weaker "four witnesses" version is out of
reach. The same circle computation kills the variant "add a witness `w` tangent to both
apices": `w` would have to lie on the very circle that already carries `T_j`, whose three
vertices are 120° apart, and the best possible `w` is at distance 0.577272 from the
nearest vertex of `T_j` (numerically verified) — far below 1.

Together, A and B say: *the double-tetrahedron chain cannot be pushed to six colours by
any palette-style argument.* A 6-chromatic marble graph needs a qualitatively different
forcing mechanism.

**Theorem C — no sphere of a marble graph in ℝ³ can be tangent to all four vertices of a K₄.**
*(The dimension matters: the equidistant locus of a K₄ has dimension d − 3, so in ℝ³ it is a
point but in ℝ⁴ it is a line — and there the gadget does exist. See §7.1; this is exactly the
door that the four-dimensional construction of §7 goes through.)*
The only other way to force two spheres to share a colour in every 5-colouring is a
"palette" of **four** mutually tangent spheres: a vertex `u` tangent to all four would
be forced onto the single colour left over by the K₄, and a second such vertex `v`
would be forced onto the same colour, so `u` and `v` would be equal in every
5-colouring. That is exactly the gadget one would want to replace the double
tetrahedron (which works at the 4-colour level with a palette of **three**).

It is impossible. Four mutually tangent unit spheres have their centres at the vertices
of a regular tetrahedron of side 1, and four affinely independent points admit exactly
**one** point equidistant from all of them: the circumcentre, whose distance to each
vertex is the circumradius

```
R_circ = √6 / 4 = 0.6123724…  ≠ 1.
```

So no point at distance 1 from all four exists, and therefore

> **In a marble graph, a K₄ never has a common neighbour.** The "two apexes over a
> K₄" gadget — the only natural way to force colour equality at the 5-colour level —
> does not exist.

(Verified symbolically in `packchrom/sixstruct.py`: side length 1, circumradius
`√6/4`, `circumradius ≠ 1`.)

**Why this closes the whole family of palette gadgets.** A palette argument forces
`colour(x) = colour(y)` in every 5-colouring only if the common neighbourhood of `x`
and `y` is forced to use four colours; a set of vertices is forced to use four colours
only if it contains a K₄; and by Theorem C a K₄ in a marble graph has no common
neighbour at all. Together with Theorem B (a common neighbourhood is coplanar, so it
induces a graph of chromatic number ≤ 3) this says:

> **No palette argument — of any shape — can force colour equality at the 5-colour
> level in a marble graph.**

Any 6-chromatic marble graph must therefore use a *global* forcing mechanism (the kind
used in the published 6-chromatic unit-distance graphs of de Grey, de Grey–Haugstrup
and Khalladi: a "colour-covering" set whose colours are pinned by the rest of the
graph), and those constructions are built on the Nechushtan component — which is not a
packing, as §4 shows.

### 5.2 Splicing two tritetrahedral gadgets: two dead ends, now certified

The Nechushtan graph is two *tritetrahedral* gadgets (three K₄'s around a common edge)
that share the pair {6,9}: gadget A (path 6-1-4-9) forces `colour(6) = colour(4)`,
gadget B (path 6-2-3-9) forces `colour(6) = colour(3)`, and the tangency 3–4 is the
contradiction. Since the published embedding overlaps and Khalladi proves its
realisation is unique, the only hope was to change the splice. Two families were
examined:

* **The pair splice** (`packchrom/ttsplice.py`). If only *one* of the two contradiction
  pairs {3,4} or {1,2} is required to be a tangency, the assembly is no longer rigid:
  the centre of gadget B's outer circle ranges over a circle, giving a one-parameter
  family. The equation `|3−4| = 1` has exactly **two** roots in that family, and both
  of them are the published Nechushtan realisation (26 unit pairs, seven overlaps,
  minimum 0.586302) — the two contradiction edges are simultaneous by symmetry. So
  there is no non-overlapping variant of this splice.
* **The one-point splice** (`packchrom/splice2.py`, `packchrom/splice2cert.py`).
  Letting the two gadgets share only the single sphere 6 leaves the arm `6→3` on a
  cone (the angle at 6 between the two arms is `arccos(13/16) = 35.6578°`), so the
  arm has one continuous parameter `alpha`. But there is a **second** continuous
  parameter that an earlier draft of this search missed: the centre `m` of gadget B's
  outer circle only has to satisfy `|m−6| = |m−3| = √3/2`, so `m` runs on the *circle*
  of radius `√3/6` about `mid(6,3)` — it is not confined to two points. The family is
  therefore **two**-dimensional, `(alpha, psi)`. (An earlier version of this work
  froze `m` at two positions and scanned only a one-dimensional slice of the family;
  the corrected search is in `packchrom/splice2.py` and the corrected numbers are
  below.) Searching the full family:

  | quantity | value |
  |---|---|
  | best minimum non-structural distance (numerical) | **0.599468** |
  | attained at | `alpha = 1.550783`, `psi = 5.779600` |
  | contacts of the realisation | 25 (none extra) |
  | chromatic number of the contact graph | 5 |
  | **certified upper bound (interval arithmetic)** | **0.928594 < 1** |

  The certificate (`packchrom/splice2cert.py`) replaces the numerical search by
  interval arithmetic (`mpmath.iv`) over a *complete adaptive cover* of the parameter
  square `[0,2π)²`: 13 554 cells were certified, none left undecided, and in every
  cell some pair of spheres that must not touch is provably closer than 1.

  > **Theorem D.** The one-point tritetrahedral splice has no overlap-free
  > realisation: in every configuration of the family some pair of spheres that is
  > not supposed to touch is at distance < 1. Consequently it contains no
  > 6-chromatic marble graph.

So the tritetrahedral gadget, which gives the 10-vertex Nechushtan graph, cannot be
repaired into a marble graph — by the pair splice (two roots, both overlapping) or by
the one-point splice (Theorem D).

### 5.3 The one route that survives, and why it is also out of reach

The only surviving scheme is a **hub**: `G = R ∪ {h}`, where `R` is a 5-chromatic marble
graph and `h` is tangent to *every* vertex of `R`. In any 5-colouring `R` uses all five
colours, so `h` has none left and `G` is 6-chromatic. But geometrically `R`'s vertices
all lie on the unit sphere around `h` and are pairwise at distance ≥ 1, so the kissing
number gives `|R| ≤ 12`; a K₅ is impossible in ℝ³ (by Theorem C, no point is at distance 1
from all four vertices of a regular tetrahedron — though in ℝ⁴ it is possible, §7.1), so
`ω(R) ≤ 3`. The smallest
5-chromatic graph with `ω = 3` is Mycielski(K₄) with **9** vertices, so this route
needs a **9- to 12-vertex 5-chromatic marble graph on a unit sphere** — a very rigid
algebraic object. No such graph is known.

A randomised search over contact-rich packings (`sixstruct.search_high_chi`,
3000 valid packings of 12–26 spheres) found chromatic number 4 in every single case,
and the exhaustive one-edge extension search over all 164 non-edges of the 21-vertex
5-chromatic graph left every one of them 5-colourable.

**Conclusion for this front:** the lower bound 5 is now certified explicitly and exactly;
the upper bound stays 9; the value in between is open, and the four most promising
routes to 6 are now closed off by theorems rather than by failed searches:
the double-apex scheme (Theorem A), every palette argument at the 5-colour level
(Theorems B and C), the tritetrahedral splices (Theorem D and the pair-splice scan),
and the exhaustive one-edge extension.

### 5.4 A fifth attack: the colour-class-size method (the newest published method)

The most recent lower bounds for the chromatic number of ball packings
(Ismailescu–Lee–Lee, *A lower bound for the chromatic number of ball-packing graphs*,
arXiv:2611.23767, November 2026) use **no colouring argument at all**. They exhibit a
contact graph with a small independence number and conclude

```
χ(G)  ≥  |V| / α(G),
```

because every colour class is an independent set. For dimension 7 their construction
gives 56 congruent balls with `α = 4`, hence **14** colours. Since `χ_cong(7) ≥ 14 ≫ 5`,
the question for ℝ³ is sharp: is there a congruent-sphere packing in ℝ³ with
`|V| / α(G) ≥ 6`? It would be a 6-chromatic marble graph with no colouring argument.

`packchrom/alphasearch.py` searches for one, computing the **exact** independence
number (branch and bound on bit masks) and the exact chromatic number of every
cluster it builds:

| packing | n | contacts | α | χ | n / α |
|---|---:|---:|---:|---:|---:|
| the certified 21-sphere chain | 21 | 46 | 5 | **5** | **4.20** |
| FCC cluster (cuboctahedron + centre) | 13 | 36 | 4 | 4 | 3.25 |
| HCP cluster | 27 | 90 | 9 | 4 | 3.00 |
| FCC cluster (5×5×5) | 63 | 240 | 15 | 4 | 4.20 |

The best ratio found is **4.20**, and the gap to 6 is not a matter of tuning: the
densest packings of congruent spheres (FCC and HCP, each sphere with 12 neighbours)
have contact graphs that are **4-colourable** — the lattice colouring — so their
independence number is at least `n/4` and the ratio never exceeds 4.2 in any cluster
tried. The colour-class-size method therefore reproduces the same ceiling of ~4.3
that every dense packing hits, and it does not reach 6 in ℝ³. (This is consistent
with the state of the art: the November 2026 paper covers dimensions
`q²−q+1 ∈ {7,21,43,73}` and says nothing about dimension 3, where the range is still
5 ≤ χ ≤ 9.)

---

## 6. Summary

* **The true number is not known.** The established range is **5 ≤ χ_unit(3) ≤ 9**
  (Maehara 2007 / Kertész 1994); the exact value is an open problem.
* The kissing-number perspective gives the upper bound: τ₃ = 12 gives 13, the
  **one-sided** kissing number 8 gives the sharp **9**.
* **This report reproduces the lower bound explicitly and exactly**: a 21-sphere packing
  with 46 tangencies and chromatic number 5, with symbolic proof of every unit distance,
  rigorous interval proof that every other distance exceeds 1, and an exact colouring
  computation. The construction is minimal within its family (five links).
* Every published χ = 5 and χ = 6 unit-distance witness in ℝ³ fails the packing test, and
  for the Nechushtan component — the basis of the 6-chromatic constructions — the failure is
  *provable*, not accidental.
* No 6-chromatic marble graph is known. Four routes were closed: exhaustive one-edge
  extension (164/164 fail), the double-apex scheme (**impossible** — a common
  neighbourhood is a circle, so the core would have chromatic number ≤ 3), *every*
  palette argument at the 5-colour level (**impossible** — a common neighbourhood is
  coplanar and so induces a graph of chromatic number ≤ 3, and a K₄ has no common
  neighbour at all), and the tritetrahedral splices (**impossible** — the pair splice
  has only the overlapping Nechushtan roots; the one-point splice is certified by
  interval arithmetic over the whole two-parameter family, Theorem D). Only the "hub"
  scheme survives, and it requires a 9–12-vertex 5-chromatic marble graph on a unit
  sphere, which is not known to exist.
* **In ℝ⁴ the obstruction disappears** (§7): the equidistant locus of a K₄ is a *line*, not a
  point, so each tetrahedral cell of the 600-cell can be completed to a K₅ by its two apex
  spheres. Using six of them together with five 600-cell vertices gives an exactly verified
  packing of **11 congruent unit spheres in ℝ⁴ whose contact graph has chromatic number
  exactly 6** — the lower bound is the pigeonhole argument α = 2 ⟹ χ ≥ ⌈11/2⌉ = 6, the upper
  bound an explicit 6-colouring. Consequently **χ_unit(4) ≥ 6**.
* A fifth attack, the **colour-class-size method** of the newest paper on the subject
  (arXiv:2611.23767, Nov 2026: `χ ≥ |V|/α`), was implemented in ℝ³. The best ratio
  over every dense packing tried is **4.20** (the certified 21-sphere chain has α = 5);
  the dense packings (FCC, HCP) have 4-colourable contact graphs, so α ≥ n/4 there.
  Six is out of reach for that method in three dimensions.

# Part II — four dimensions

## 7. Dimension 4: an exact 6-chromatic packing (χ_unit(4) ≥ 6)

Everything above is three-dimensional. This section is four-dimensional, and it is where the
problem finally breaks: the obstruction that rules out a 6-chromatic packing in ℝ³ evaporates
in ℝ⁴.

### 7.1 Why ℝ³ is stuck and ℝ⁴ is not: the dimension in Theorem C

Theorem C (§5.1) says that a K₄ in a marble graph has **no common neighbour**: four centres at
mutual distance 1 are a regular tetrahedron, and *in ℝ³* the set of points equidistant from them
is a single point, the circumcentre, at distance √6/4 = 0.61237 ≠ 1. That kills the "apex over a
K₄" gadget — the only natural way to add a sphere that is *forced* to take the one remaining
colour.

The circumcentre argument is dimension-dependent. For k points at mutual distance 1 (a regular
(k−1)-simplex) spanning a (k−1)-dimensional affine subspace of ℝ^d, the equidistant locus has
dimension **d − (k−1)**:

| d | K₄ (k = 4) | apex at distance exactly 1? |
|---|---|---|
| 3 | locus = 1 point, distance √6/4 ≈ 0.6124 | **no** (Theorem C) |
| 4 | locus = 1 line, height √(1 − 3/8) = √10/4 ≈ 0.7906 | **yes — two of them** |

So in ℝ⁴ every K₄ can be completed to a **K₅** by two extra spheres, and K₅ is the largest clique
of a congruent-sphere contact graph in ℝ⁴ (a K₆ would need a regular 5-simplex of edge 1, i.e.
ℝ⁵). Theorem B is likewise dimension-specific: the common neighbourhood of two spheres is a
*circle* only in ℝ³.

### 7.2 The 600-cell: an exactly 5-chromatic unit packing in ℝ⁴

Scaled by φ = (1+√5)/2, the 600-cell gives 120 congruent unit spheres in ℝ⁴ with

* minimum centre distance **exactly 1**, exactly **720 contacts**, every vertex of degree 12;
* squared-distance spectrum (unscaled) {3/2−√5/2, 1, 5/2−√5/2, 2, 3/2+√5/2, 3, 5/2+√5/2, 4}
  — exactly eight distinct values, all in ℚ(√5), with multiplicities 720, 1200, 720, 1800, 720, 1200, 720, 60;
* every vertex neighbourhood an **icosahedron** (12 vertices, 5-regular, α = 3, χ = 4);
* **χ = 5 exactly**, by three independent arguments:
  1. the neighbourhood bound χ ≥ χ(icosahedron) + 1 = 5;
  2. the colour-class-size bound χ ≥ ⌈120/α⌉ = ⌈120/24⌉ = 5 (α = 24, certified by ILP);
  3. an explicit 5-colouring with five classes of 24 (the five great 24-cells), and ILP
     infeasibility of every 4-colouring.
  The bound is tight in both senses (α = n/5 and a 4-chromatic neighbourhood).

By itself this only reproduces χ_unit(4) ≥ 5, which is also available by the trivial lift of the
ℝ³ packing into a hyperplane. The step from 5 to 6 needs the apexes.

### 7.3 The construction: 600-cell + apex spheres

1. **600-cell** (as above): 120 spheres, 720 contacts.
2. **Tetrahedral cells.** The 600-cell has exactly **600** tetrahedral cells; each is a K₄, so by
   §7.1 each has two apexes at distance exactly 1 from all four of its vertices.
3. **Admissible apexes.** Of the 1200 apexes, *all* are at distance ≥ 1 from all 120 spheres and
   at distance exactly 1 from exactly the four vertices of their own cell (verified exactly in
   ℚ(√5)). Each is therefore a legal 121st sphere, and apex + cell is a K₅.
4. **Selection.** Keep a pairwise compatible subset (all mutual distances ≥ 1). With 196 apexes
   the packing has **316 unit spheres and 1955 contacts**; its contact graph is **not
   5-colourable**.
5. **Reduction.** A vertex-minimal core (§7.5) has **91 spheres** (66 vertices of the 600-cell
   plus 25 apexes), **393 contacts**, clique number ω = 5, independence number α = 25.

### 7.4 The certificate: 11 spheres

> **χ_unit(4) ≥ 6.** Eleven congruent unit spheres in ℝ⁴, with all mutual centre distances
> ≥ 1 and minimum exactly 1, have a contact graph of chromatic number **exactly 6**.

Write φ = (1+√5)/2, h = φ/2 = (1+√5)/4, g = (3+√5)/4, e = (√5−1)/4. The eleven centres
(every coordinate in ℚ(√5), so every squared distance is exact) are

| | x₁ | x₂ | x₃ | x₄ |
|---|---|---|---|---|
| p₀ | −h | h | h | h |
| p₁ | −1/2 | 0 | g | h |
| p₂ | 0 | 1/2 | h | g |
| p₃ | 0 | h | g | 1/2 |
| p₄ | 0 | g | 1/2 | h |
| p₅ | −1/2 | φ | g | h |
| p₆ | −1/2 | g | h | φ |
| p₇ | −h | 1/2 | g | φ |
| p₈ | e | g | g | g |
| p₉ | −h | h | h+1 | h |
| p₁₀ | 0 | 1/2 | h+1 | g |

The 36 contacts (pairs at distance exactly 1) are

```
(0,1) (0,2) (0,3) (0,4) (0,5) (0,6) (0,7) (0,9) (1,2) (1,3) (1,7) (1,9) (1,10)
(2,3) (2,4) (2,6) (2,7) (2,8) (2,10) (3,4) (3,5) (3,8) (3,9) (3,10) (4,5) (4,6)
(4,8) (5,6) (5,8) (5,9) (6,7) (6,8) (7,9) (7,10) (8,10) (9,10)
```

**Proof that six colours are needed.** Checking all C(11,3) = 165 triples of centres shows that *every* triple contains a pair at distance
exactly 1, i.e. the contact graph has **independence number α = 2** (and it is not complete,
ω = 4). Hence every colour class contains at most two spheres and

```
χ ≥ ⌈11 / 2⌉ = 6.
```

**Proof that six colours suffice.** The colouring
`p₀p₁₀ = 0, p₁p₄ = 1, p₂p₅ = 2, p₃p₆ = 3, p₇p₈ = 4, p₉ = 5` is proper
(class sizes 1, 2, 2, 2, 2, 2), so χ ≤ 6. Therefore **χ = 6 exactly**.

No computer is needed for the lower bound (it is a pigeonhole argument); the upper bound is a
one-line check. The two solvers and an independent backtracking search confirm 5 colours is
unsatisfiable and 6 is satisfiable, and the 11-sphere graph is **vertex-critical**: deleting
any single sphere leaves a 5-colourable graph.

The object is a piece of the larger construction of §7.3: p₀,…,p₄ are five vertices of the
600-cell scaled by φ, and p₅,…,p₁₀ are six apex spheres of its tetrahedral cells (each at
distance exactly 1 from the four vertices of a K₄, hence forming a K₅ with it).

Verification output (exact arithmetic in ℚ(√5), two independent SAT solvers):

```
11 spheres: minimum squared distance exactly 1, 36 contacts
alpha = 2  (all 165 triples contain a unit pair)  =>  chi >= ceil(11/2) = 6
6-colouring [0,1,2,3,1,2,3,4,4,5,0] verified, class sizes [1,2,2,2,2,2]  =>  chi <= 6
backtracking: 5-colourable = False, 6-colourable = True  =>  chi = 6
RESULT: 11 congruent unit spheres in R^4, min distance exactly 1, contact graph chi = 6
```

### 7.5 The surrounding objects: 316 spheres and a 91-sphere core

For completeness, the packing the 11-sphere object was extracted from:

| object | spheres | contacts | χ | notes |
|---|---:|---:|---:|---|
| **11-sphere object** (§7.4) | **11** | **36** | **6** | α = 2, vertex-critical; coordinates written out |
| vertex-minimal core | 91 | 393 | 6 | 66 600-cell vertices + 25 apexes; α = 25, ω = 5 (`results/r4_core91_certificate.json`) |
| full packing | 316 | 1955 | 6 | 120 600-cell vertices + 196 apexes (`results/r4_six_chromatic_certificate.json`) |
| 600-cell alone | 120 | 720 | 5 | 12-regular, icosahedral neighbourhoods, α = 24 (`results/sixhundredcell_certificate.json`) |

Starting from the 316-sphere packing, spheres are deleted one block at a time and each
deletion is re-tested with the SAT solver; the reduction reaches 11 spheres (minimal under
single-vertex deletion: twelve independent random orders could not remove anything more from
the 91-sphere core, and the 11-sphere graph is vertex-critical).

Note that the 91-sphere core has |V|/α = 91/25 = 3.64, so the **colour-class-size method of
the 2026 paper gives only χ ≥ 4 there** — the 6 is genuinely structural. The clean pigeonhole
argument is available only for the 11-sphere object, where α = 2.

### 7.6 Status and caveats

* **What is established:** an explicit, exactly verified packing of 11 congruent unit spheres
  in ℝ⁴ with contact graph chromatic number exactly 6, i.e. **χ_unit(4) ≥ 6**. Reproduce with
  `python3 -m packchrom.r4_eleven` and
  `python3 results/r4_six_verify.py results/r4_11cell_certificate.json`.
* **Novelty:** the explicit congruent-unit constructions in the literature begin at dimension 6
  (Maehara/Chen: dimension q³−q²+q, χ = q³+1) and 7 (Ismailescu–Lee–Lee 2026: dimension
  q²−q+1, χ ≥ 2d). A literature search found no dimension-4 congruent-unit packing with
  χ ≥ 6; the 9-chromatic "ℝ⁴" results of Exoo–Ismailescu–Lim are *distance* graphs whose point
  sets are not packings (they contain pairs closer than the edge length), so they are not
  contact graphs.
* **What this does not do:** it says nothing about ℝ³, where the same gadget is *provably*
  impossible (Theorem C, §7.1). The certified ℝ³ range remains 5 ≤ χ_unit(3) ≤ 9.
* **How small is minimal?** A 6-clique is impossible for congruent spheres in ℝ⁴ (it would need
  a regular 5-simplex, i.e. ℝ⁵), so a 6-chromatic contact graph must be K₆-free. With α = 2 the
  pigeonhole bound χ ≥ ⌈n/2⌉ forces six colours from **11 = 2·6 − 1** spheres, which is the
  order this object attains; whether some other ℝ⁴ packing with fewer spheres is 6-chromatic is
  not settled here (the 11-sphere graph is vertex-critical, so at least *this* object cannot be
  reduced).
* **Next steps:** the apex mechanism needs a K_d with a line of equidistant points, so it is
  available for every d ≥ 4. The natural targets are (i) χ_unit(5) ≥ 7 via the 5-dimensional
  analogue of the 600-cell together with apexes over its K₅ cells, and (ii) the upper-bound
  side (one-sided kissing numbers), which is untouched.

## 8. Higher dimensions: where the method stops

The ℝ⁴ result was not produced by the spectral technique that dominates the literature. It is worth
stating clearly what the two mechanisms are, how far each one goes, and which parts of the higher-
dimensional landscape are still open — because the honest answer is that **our construction is a
d = 4 phenomenon, and we now know exactly why**.

### 8.1 The two mechanisms

*Spectral (Smith graphs).* A strongly regular graph whose non-principal eigenvalues have a repeated
eigenvalue of multiplicity $d$ gives a unit-distance representation in $\mathbb R^d$; Hoffman's bound
then forces $\chi$ to be large. This is Chen's method (Clebsch $\to d=5$, $\chi=8$; point graphs of
$GQ(q,q^2)$ $\to d=q^3-q^2+q$, $\chi=q^3+1$). The supply of usable Smith graphs is small, and none of
them has dimension $4$.

*Almost-equidistant sets ($\alpha=2$) with apexing.* If a packing has no independent triple then
$\chi\ge\lceil n/2\rceil$, so the problem becomes "how large an almost-equidistant point set with all
pairwise distances $\ge1$ can you write down?". In $\mathbb R^4$ the 600-cell provides a very rich
contact graph (720 contacts, 600 tetrahedral cells, exact in $\mathbb Q(\sqrt5)$); apexing each
tetrahedral cell (making $K_5$, the largest clique in $\mathbb R^4$) and then reducing gives the
11-sphere object of §7. This is the mechanism that produced the result, and it has no spectral
ingredient at all.


### 8.2 The per-dimension table, with the model made explicit

Congruent (unit) spheres only — arbitrary-radius ball packings and point-colouring graphs are different
problems and are excluded.

| $d$ | best known $\chi$ for congruent unit spheres | how | $\lceil f(d)/2\rceil$ (α = 2 ceiling) |
|---|---|---|---|
| 2 | 4 | Moser spindle (7 points, α = 2) | 4 |
| 3 | 5 (ours: certified 21 spheres; value open, $\le 9$) | Nechushtan 10-point set (α = 2) | 5 |
| **4** | **6 — §7, this work** | 11 spheres, α = 2 | 6 (7 iff $f(4)=13$) |
| 5 | 8 | halved 5-cube / Clebsch (Cantwell); certified here | 8 |
| 6 | 9 | Chen, $d=q^3-q^2+q$ with $q=2$ | 9 ($f(6)\ge18$) |
| 7 | 14 | Ismailescu–Lee–Lee-type, $\chi\ge2d$ | 10 |
| 9 | ≥13 | halved 9-cube (see §8.5) | — |
| 20 | **28** | Gewirtz srg, §8.6 | 28 |
| 22 | **50 — exact, §8.6** | Higman–Sims srg, §8.6 | **50** |

Also published and *not* the same model: $d+2$ (trivial), $d+3$ (Maehara), $d+4$ for $d=2^k-2$
(Linial–Meshulam–Tarsi), and $10\le\chi(6)$ from Cantwell plus the Bagchi–Datta raising lemma — the
last one is for **balls of arbitrary radii** and must not be quoted as a unit-sphere bound.

The pattern is exact: for $d\le5$ every best bound in the table is an α = 2 / almost-equidistant
construction (Moser, Nechushtan, ours, Cantwell). From $d=6$ on, the spectral method wins.

### 8.3 A new exact certificate in dimension 5 (χ = 8, Cantwell — verified, not improved)

`packchrom/r5_halved.py` (`python3 -m packchrom.r5_halved`, 0.2 s) certifies Cantwell's bound with
pure integer arithmetic. Take the 16 sign vectors of $\{\pm1\}^5$ with an even number of minus signs
and the points $p(a)=a/(2\sqrt2)$:

$$|p(a)-p(b)|^2 = \tfrac12\,\mathrm{Hamming}(a,b) \in \{1,2\}$$

so the packing is exact with no field extension beyond $\mathbb Q(\sqrt2)$ in the coordinates and
*rational* squared distances; the contact graph is the halved 5-cube (16 vertices, 80 edges,
10-regular); every one of the 560 triples contains a distance-2 pair, so $\alpha=2$ and $\chi\ge8$; an
explicit 8-colouring (eight classes of two) gives $\chi\le8$. Hence $\chi=8$ exactly
(`results/r5_halved5cube_certificate.json`). This is a verification of a known bound, and is presented
as such — but it makes the α = 2 mechanism machine-checkable in the dimension where it was discovered,
and it is the natural anchor example for the method.

### 8.4 Why apexing does not generalise (measured, not conjectured)

Apexes over a base packing help only when the base already has $\chi$ strictly above $d+1$. The
600-cell is special: $\chi_{\text{base}}=5>d+1=4$. Measured alternatives (all with min distance exactly
1, apexes kept only when compatible):

| base | $d$ | base | with all apexes |
|---|---|---|---|
| cross-polytope | 3…7 | $\chi=d+1$ | $\chi=d+1$ exactly (no gain) |
| demihypercube / 16-cell | 4 | 8 pts, 24 contacts, α = 2, χ = 4 | 24 pts, 88 contacts, α = 16, **χ = 5** |
| demihypercube (halved 5-cube) | 5 | 16 pts, 80 contacts, α = 2, χ = 8 | 32 pts, 160 contacts, α = 16, **χ = 8** |

Worse: running a maximum-α≤2 ILP over the apex-extended pools returns exactly the base (16 points in
$d=5$, 10 in $d=4$) — the apexes always enlarge $\alpha$ faster than $n$. So there is no higher-
dimensional analogue of the ℝ⁴ result from this mechanism, and no further apex sweeps over symmetric
bases are worth running.

### 8.5 The sharpness of the ℝ⁴ result, and the two live levers

*Sharpness within the method.* A 12th sphere would have to be tangent to at least one endpoint of every
non-contact pair of the 11-sphere object. The non-contact-pair graph has **minimum vertex cover 7**, so
a 12th sphere would need seven simultaneous unit-distance constraints in $\mathbb R^4$ — massively
over-determined; and indeed no point of the surrounding 316-sphere packing can be added while keeping
$\alpha\le2$ (checked for all 316). Together with $f(4)\le13$ this says: the α = 2 route cannot exceed
7 in $\mathbb R^4$, and reaches 7 only if a 13-point almost-equidistant set exists, which the dimension's
own conjecture ($f(4)=12$) denies. Reaching $\chi=7$ in $\mathbb R^4$ therefore needs a different
gadget, not a bigger version of this one.

*Lever 1 — halved cubes ($\chi_{\text{unit}}(d)\ge\chi(\tfrac12Q_d)$, no new geometry needed).* The
$d$-demihypercube is *always* a unit packing in $\mathbb R^d$, so every chromatically hard halved cube
is a sphere-packing certificate. Known $\chi(\tfrac12Q_n)$: 4, 8, 8, 8, 8, 13, [13,14], ≥15 for
$n=4,\dots,11$. At $d=9$ this gives $\ge13$, above the generic $d+3=12$. This is the cheapest unexplored
lever; it needs a check of the current record at $d=9\dots13$ and possibly a fresh independent-set /
colouring computation there.

*Lever 2 — large almost-equidistant sets.* Yi–Bu–Gill (2026) give $f(10)\ge26$ and $f(22)\ge100$ from
Hoffman–Singleton / Gewirtz / $M_{22}$ / Higman–Sims; realised with all distances $\ge1$ these give
$\chi\ge13$ in $\mathbb R^{10}$ and $\chi\ge50$ in $\mathbb R^{22}$. **This lever has since paid off:**
the Higman–Sims case is carried out exactly in §8.6, giving $\chi=50$ in $\mathbb R^{22}$, above the
published record 45.

### 8.6 The srg route, and an exact chromatic number in dimension 22

The ASTM/almost-equidistant mechanism has a spectral twin that the literature already uses for
the *construction* but evaluates with Hoffman's bound. Let $G$ be a triangle-free strongly
regular graph on $n$ vertices with smallest eigenvalue of multiplicity $m$; the rows of the exact
rational projector $Q=\prod_{\mu\neq\lambda}(A-\mu I)/(\lambda-\mu)$ are $n$ points in
$\mathbb R^m$ at exactly two distances, and after rescaling the shorter to 1 they are a packing
of $n$ congruent unit spheres whose contact graph is the **complement** of $G$. Triangle-freeness
gives $\omega(G)=2$, hence $\alpha=2$, hence $\chi\ge\lceil n/2\rceil$, and a perfect matching of
$G$ is an explicit colouring with $\lceil n/2\rceil$ colours: **$\chi=\lceil n/2\rceil$ exactly**,
with no search. Everything is exact rational arithmetic (`packchrom/srgpack.py`,
`packchrom/r22_higman.py`).

| graph | $n$ | $d$ | $\chi=\lceil n/2\rceil$ | published at that $d$ |
|---|---|---|---|---|
| Petersen srg(10,3,0,1) | 10 | 4 | 5 | 5 — *our 600-cell object gives 6* |
| Clebsch srg(16,5,0,2) | 16 | 5 | **8** | 8 (Cantwell) — reproduced exactly |
| Gewirtz srg(56,10,0,2) | 56 | 20 | **28** | 27 (Chen's row $(120,77,52,44)$) |
| Hoffman–Singleton srg(50,7,0,1) | 50 | 21 | 25 | 42 (2026: $\chi\ge2d$) |
| M22 srg(77,16,0,4) | 77 | 21 | 39 | 42 |
| **Higman–Sims srg(100,22,0,6)** | 100 | **22** | **50** | **45** (Chen's Delsarte row); 80/3 for the Higman–Sims row itself |

The last line is the strongest higher-dimensional result obtained here:
**100 congruent unit spheres in $\mathbb R^{22}$, minimum distance exactly 1, 3850 contacts,
$\alpha=2$ (all 161700 triples checked), an explicit 50-colouring from a perfect matching of the
Higman–Sims graph, hence $\chi=50$ exactly** — against the published record 45 at $d=22$, and
against Hoffman's $80/3\approx26.7$ for the same graph in Chen's table. The Higman–Sims graph is
built from the Witt design $S(3,6,22)$ (77 hexads, hard-coded and re-verified here: each of the
1540 triples lies in exactly one hexad). Reproduce with `python3 -m packchrom.r22_higman` and
re-check with the independent verifier `python3 results/r22_verify.py`.

Note what this does *not* say: the construction is not new (Chen's Table 1 lists the
Higman–Sims complement in dimension 22), and the argument is Cantwell's pigeonhole applied to a
second Smith graph. What is new is the exact value and the fact that it dominates the spectral
bound by a factor $50/(80/3)\approx1.88$. See `results/SRG_ROUTE.md` for the full account,
including the two failed attempts at $\chi\ge7$ in $\mathbb R^4$ (a saturated 11-sphere object
that no 12th sphere can join, and a numerical search that found nothing) and the halved-cube
lever ($\chi_{\text{unit}}(9)\ge13$ from $\chi(\tfrac12Q_9)=13$, but not by pigeonhole, since
$\alpha\ge4$ there).

## 9. Files

| path | contents |
|---|---|
| `packchrom/core.py` | distance matrices, contact graphs, exact DSATUR colouring, degeneracy diagnostics |
| `packchrom/constructions.py` | lattice / polyhedral / growth packing constructors |
| `packchrom/growth.py` | contact-rich random growth search |
| **`packchrom/exactchain.py`** | **the 5-chromatic packing: exact coordinates, symbolic proof, interval verification, certificate export** |
| **`packchrom/chainscan.py`** | **scan of the whole constant-turn family: five links is the least that works** |
| **`packchrom/nechushtan.py`** | **the Nechushtan graph's exact embedding, its forcing structure, and the proof that it always overlaps** |
| **`packchrom/sixstruct.py`** | **theorems closing off the natural 6-chromatic schemes (A, B, C), plus a randomised high-χ search** |
| **`packchrom/splice2.py`** | **the one-point tritetrahedral splice with the CORRECT two-parameter family** |
| **`packchrom/splice2cert.py`** | **interval-arithmetic certificate: the one-point splice is never a packing (Theorem D)** |
| `packchrom/ttsplice.py` | the shared-pair tritetrahedral splice (reproduces the overlapping Nechushtan realisation) |
| `packchrom/splice1.py` | the earlier one-parameter slice of the one-point splice (superseded by `splice2.py`) |
| **`packchrom/chainsmall.py`** | **general (non-planar, non-constant-turn) chain search: can a 4-link chain be a packing?** |
| `packchrom/raiskii.py` | exact analytic reconstruction of the Raiskii graph in ℝ³ + packing test |
| `packchrom/spindle3.py`, `packchrom/chain3d.py` | exact double-tetrahedron-chain parametrisation |
| `packchrom/chain_de.py`, `packchrom/experiments.py` | global searches and the construction battery |
| `packchrom/dgh47.py`, `packchrom/exact.py` | de Grey–Haugstrup 47-vertex and Shukla 108-vertex exact checks |
| `packchrom/sixsearch.py` | exhaustive one-edge extension search (all 164 fail) |
| **`packchrom/alphasearch.py`** | **the colour-class-size method of Ismailescu–Lee–Lee applied to ℝ³: best `n/α` = 4.20, short of 6** |
| `packchrom/final.py` | the full final battery → `results/final_results.json` |
| `packchrom/figures.py` | → `results/constructions.png` |
| `results/five_chromatic_certificate.json` | **machine-readable certificate of the χ = 5 packing** |
| `results/five_chromatic_points.npy` | **the 21 exact points** |
| `results/nechushtan_analysis.json` | exact check of the Nechushtan embedding |
| `results/splice2.json` | the best member of the corrected two-parameter one-point splice |
| `results/splice2_certificate.json` | the interval-arithmetic certificate (Theorem D) |
| `results/six_structural.json` | the structural obstructions and the randomised high-χ search |
| `results/final_results.json` | machine-readable output of the whole battery |
| `results/constructions.png` | figure: the χ = 5 packing, valid packings, failing χ = 5 / χ = 6 witnesses, the 8-neighbour bound |
| **`packchrom/r4_600cell.py`** | **the 600-cell in ℝ⁴: exact coordinates, 720 contacts, χ = 5 with three proofs** |
| **`packchrom/r4_exact.py`** | **exact arithmetic in ℚ(√5), exact apex construction, exact contact graph in ℝ⁴** |
| **`packchrom/r4_six.py`** | **the ℝ⁴ 316-sphere packing with χ = 6 → `results/r4_six_chromatic_certificate.json`** |
| **`results/r4_six_verify.py`** | **independent verifier for the ℝ⁴ certificates (own exact arithmetic, both SAT solvers)** |
| **`packchrom/r4_eleven.py`** | **the headline ℝ⁴ object, self-contained: the 11 explicit points, α = 2, χ = 6** |
| **`results/r4_11cell_certificate.json`** | **the headline ℝ⁴ object: 11 unit spheres, 36 contacts, χ = 6** |
| `packchrom/r4_core.py` | vertex-critical reduction of the 316-sphere packing |
| `results/r4_six_chromatic_certificate.json` | the full ℝ⁴ packing: 316 spheres, 1955 contacts, χ = 6 |
| `results/sixhundredcell_certificate.json` | the ℝ⁴ 600-cell: 120 spheres, 720 contacts, χ = 5 |
| **`packchrom/r5_halved.py`** | **exact ℝ⁵ certificate: 16 spheres, χ = 8 (Cantwell's bound, integer arithmetic)** |
| `results/r5_halved5cube_certificate.json` | the ℝ⁵ halved 5-cube certificate |
| **`packchrom/srgpack.py`** | **triangle-free srg → exact two-distance packing; Petersen d=4 and Clebsch d=5** |
| **`packchrom/r22_higman.py`** | **the ℝ²² record: 100 spheres from the Higman–Sims graph, χ = 50 exactly** |
| **`results/r22_higman_sims_certificate.json`** | **the ℝ²² certificate (rational coordinates, 3850 contacts, 50-colouring)** |
| **`results/r22_verify.py`** | **independent verifier for the ℝ²² certificate (reads only the JSON)** |
| **`results/SRG_ROUTE.md`** | **the srg route: mechanism, the d = 20/21/22 table, dead ends** |
| **`results/NOVELTY.md`** | **publishability/novelty memo: what is new, how to frame it, what to verify** |

Reproduce the ℝ⁴ result with `python3 -m packchrom.r4_eleven` and
`python3 results/r4_six_verify.py results/r4_11cell_certificate.json`
(the larger objects: `python3 -m packchrom.r4_six`, then `python3 -m packchrom.r4_core`)
(the 600-cell alone: `python3 -m packchrom.r4_600cell`); the ℝ⁵ certificate with
`python3 -m packchrom.r5_halved`; the ℝ²² record with `python3 -m packchrom.r22_higman`
and `python3 results/r22_verify.py`. Reproduce the ℝ³ results with
`python3 -m packchrom.exactchain` (certificate),
`python3 -m packchrom.nechushtan`, `python3 -m packchrom.chainscan`,
`python3 -m packchrom.final` (≈3 min) and `python3 -m packchrom.figures`.
