# Is the ℝ⁴ result publishable? Novelty memo

**Question addressed:** can we honestly present "χ_marble(4) ≥ 6" (11 congruent unit spheres in ℝ⁴,
36 contacts, α = 2, χ = 6 exactly) as a new, publishable result, and if so with what framing?

**Verdict in one line.** Yes — publishable as a short arXiv note (math.MG / math.CO) *about the
construction*, not about the method. The statement "χ_unit(4) ≥ 6" is genuinely absent from the
literature and closes a conspicuous gap in a table that is otherwise filled in every neighbouring
dimension; but the *idea* behind it (α = 2 ⇒ χ ≥ ⌈n/2⌉) is elementary and is in retrospect the same
device that produces the Moser spindle (4 in ℝ²), Nechushtan's 10-point set (5 in ℝ³) and Cantwell's
halved 5-cube (8 in ℝ⁵). Framing it as "a new method" invites a referee to say "folklore". Framing it
as "the one dimension where the standard device had not been run, together with an explicit exact
realisation" is defensible and, in my judgement, publishable.


> **ADDENDUM (same session, after the memo was written).** Chase of the higher-dimensional
> levers produced a *stronger* result than the ℝ⁴ one: **exact chromatic number 50 in ℝ²²**.
> The Higman–Sims graph gives 100 congruent unit spheres in ℝ²² (two squared distances 2/5 and
> 3/5, rank-22 rational projector), α = 2 on all 161700 triples, and a perfect matching that is
> an explicit 50-colouring — so χ = 50 exactly, with no SAT and no floating point
> (`packchrom/r22_higman.py`, `results/r22_verify.py`). Chen's Table 1 lists that very graph in
> dimension 22 with only Hoffman's bound 80/3 ≈ 26.7, and the best published value at d = 22 is
> 45 (his Delsarte row). So the paper now has **two theorems**: d = 22 (50, exact, an
> improvement on 45) and d = 4 (6, the gap in the table). §8 of `results/SRG_ROUTE.md` has the
> full account, including the failed attempts at χ ≥ 7 in ℝ⁴. The d = 22 claim is the safer of
> the two to publish — it is an equality, it is checkable in seconds, and it beats a number that
> is printed in a journal table — even though the *construction* there is not new and the
> argument is Cantwell's applied to a second Smith graph.

---

## 1. What is provably *not* in the literature

The state of the art is Chen, *Ball packings with high chromatic numbers from strongly regular
graphs* (Discrete Math. 340, 2017), which these days reads as the survey of the problem. Its content:

| ingredient | bound it gives | for which dimensions |
|---|---|---|
| trivial | χ(d) ≥ d + 2 | all d |
| Maehara's technique | χ(d) ≥ d + 3 | all d |
| Cantwell (MathOverflow 8488) | χ(5) ≥ 8 — halved 5-cube / Clebsch, **unit** radii | d = 5 |
| Cantwell + Bagchi–Datta raising lemma | χ(6) ≥ 10 — but this is for **ball packings with arbitrary radii** | d = 6 |
| Linial–Meshulam–Tarsi extension | χ(d) ≥ d + 4 | d = 2^k − 2 |
| Chen's theorem | χ(d) = q³ + 1 for d = q³ − q² + q | d = 6 (q=2) → 9, d = 24, 60, … |
| Ismailescu–Lee–Lee-type construction (2026 preprint) | χ(d) ≥ 2d | d = q² − q + 1 = 7, 21, 43, 73 |

**d = 4 appears in none of these rows.** Not in Chen's theorem (4 is not of the form q³ − q² + q: q=2
gives 6, q=3 gives 21), not in LMT (4 ≠ 2^k − 2), not in Cantwell. What the literature gives for d = 4
is only what *lifting* gives: take a 5-chromatic unit packing in ℝ³ (Nechushtan / our certified 21
spheres) and lift; the recipes that produce 6 in ℝ⁴ all pass through the arbitrary-radii lemma, which
is not available for unit spheres. Every table we consulted (Chen 2017, the MathOverflow status
summary, the 2026 arXiv preprint) is silent at d = 4 or lists 5.

So the specific statement **"there exists a packing of congruent unit spheres in ℝ⁴ whose contact
graph has chromatic number 6"** is, as far as the searchable record goes, unpublished. That is the
core claim and it is the one to lead with. We have three independent certificates for it
(`results/r4_11cell_certificate.json` primary, plus 91- and 316-sphere certificates), each
re-verified by a standalone verifier with its own exact ℚ(√5) arithmetic.

*Residual risk: low-to-moderate.* d = 4 is a natural dimension and the α = 2 trick is elementary, so
it is entirely possible that someone did this in an MO answer or an exercise and nobody indexed it.
The mitigation is not to claim priority ("first"), only "we are not aware of a published such
packing" and "this appears to fill a gap in Table 1 of [Chen]".

## 2. Why d = 4 was skipped, and why that is itself the story

Chen's method is spectral: a *Smith graph* (strongly regular, or a related rank-3 object) whose
non-principal eigenvalues have the right multiplicity gives a unit-distance representation in
dimension d = (multiplicity of a chosen eigenvalue), and Hoffman's bound then forces χ to be large.
The supply of usable Smith graphs is tiny (Clebsch, Higman–Sims, McLaughlin and its second
subconstituent, point graphs of GQ(q,q²)); their dimensions are 5, 22, 23, 162, q³ − q² + q = 6, 21,
60, … . **Dimension 4 has no member.** Cantwell's d = 5 is the Clebsch graph; nothing is left over for
d = 4.

Our object is *not* of this type: it is not regular (degrees 8 and 6), Hoffman does not apply, and it
was not found by eigenvalue engineering at all. It came out of a purely geometric mechanism:

> 600-cell (120 centres in ℚ(√5), 720 contacts, 600 tetrahedral K₄ cells)
> → attach an apex to each K₄, making K₅ (K₅ is the largest clique in ℝ⁴; the apex locus of a
> regular 4-simplex is a line, and the two apexes are at height √10/4)
> → keep a compatible subset of the 1200 admissible apexes (min distance ≥ 1)
> → reduce to a χ-critical 11-sphere subset.

That is a *different mechanism* from the literature's spectral one, it is exactly the kind of
mechanism that can land in a gap, and — this is the honest and interesting part — it is the mechanism
that stops working in higher dimensions (§5). The narrative "the spectral method skips d = 4; a
geometric construction fills the gap; the geometric construction then saturates" is a coherent and
publishable story. A paper that only said "here is an 11-point set with α = 2" would be thin.

## 3. The bridge that unifies the table (state it, don't oversell it)

The one-line observation behind everything: **α = 2 ⇒ χ ≥ ⌈n/2⌉**. A point set with all pairwise
distances ≥ 1 (a packing) and no independent triple (an *almost-equidistant* set) therefore satisfies
χ ≥ ⌈n/2⌉. This reproduces, exactly, every best known bound for d ≤ 5:

| d | best published χ (unit spheres) | extremal almost-equidistant set | ⌈f(d)/2⌉ | our certificate |
|---|---|---|---|---|
| 2 | 4 (Moser spindle) | 7 points, f(2) = 7 | 4 | — (Moser: 7 pts, α = 2) |
| 3 | 5 (Nechushtan) | 10 points, f(3) = 10 | 5 | 21 pts, χ = 5 (Part I) |
| **4** | **6 — ours** | f(4) ∈ {12, 13} | **6 or 7** | **11 pts, χ = 6** |
| 5 | 8 (Cantwell) | f(5) ≥ 16 | 8 | **16 pts, χ = 8** (new, exact) |
| 6 | 9 (Chen) | f(6) ≥ 18 | 9 | 8 (halved 6-cube) |
| 7 | 14 (2026) | f(7) ≥ 20 | 10 | — |
| 9 | ? | — | — | 13 (halved 9-cube, see §6) |

Two consequences worth putting in the paper:

1. **Our ℝ⁴ value is exactly the mechanism's ceiling.** f(4) ≤ 13 (Balko–Pór–Scheucher–Swanepoel–Valtr,
   *Almost-equidistant sets*, Graphs Combin. 2020), so ⌈n/2⌉ ≤ 7 in ℝ⁴ and, under their conjecture
   f(4) = 12, ≤ 6. Any α = 2 packing in ℝ⁴ has at most 13 points; we exhibit 11. And 11 is *maximal
   for our configuration* — a 12th point would have to be tangent to a vertex cover of the
   non-contact-pair graph, whose minimum size is 7, i.e. seven simultaneous unit-distance constraints
   in ℝ⁴ (verified: no point of the surrounding 316-sphere packing can be added). So the note can
   state honestly: *the α = 2 route is exhausted at 6 in ℝ⁴ unless a 13-point almost-equidistant set
   exists, which the dimension's own conjecture denies; going to 7 will need a genuinely different
   gadget.* That ceiling statement is a strength, not a weakness — it converts "small result" into
   "sharp result for a natural method, plus a clear programme".
2. **The bridge is not ours.** Nechushtan's and Cantwell's arguments are α = 2 arguments in effect
   (Cantwell's Clebsch complement has α = 2; Nechushtan's 10-point set has α = 2), and the
   Larman–Rogers-type lower bounds for f(d) are the same route run on SRG-like point sets. So we must
   present the bridge as an *organising observation*, with the honest attribution, and claim only the
   d = 4 instance and the explicit exact realisation. A referee will recognise the pattern instantly;
   pre-empting that is essential. Suggestions for the wording: "the following elementary observation
   seems to be the common thread in the constructions of [Moser], [Nechushtan], [Cantwell]; it makes
   the ℝ⁴ case an immediate corollary of the existence of an almost-equidistant set, and we are not
   aware of an explicit ℝ⁴ instance in the literature".

## 4. Claims to make, claims to avoid

**Say:**
- χ_unit(4) ≥ 6, with an explicit 11-sphere packing in ℚ(√5)² coordinates, min centre distance exactly
  1 (proved exactly, no floating point), α = 2 (exhaustive triple check), explicit 6-colouring, so
  χ = 6 exactly; the graph is vertex-critical (every sphere essential), degrees 8×6 / 6×5, ω = 4.
- 6 > 5 = the lifted bound, and no lifting argument can reach 6 for unit spheres in ℝ⁴ (the raising
  lemma needs arbitrary radii), so the construction is not obtainable from the published toolkit.
- 6 = ⌈n/2⌉ is forced by pigeonhole, i.e. the certificate needs no SAT for the lower bound; SAT is
  used only for the (easy) upper bound and for criticality, and both are re-checked by an independent
  verifier. Emphasise: the lower bound is a three-line proof, the content is the geometry.
- The exact reproduction commands, and the standalone verifier that recomputes everything from
  coordinates only.
- ω = 4 < 5: the object is not a clique-based (Kaplansky-type) construction, and its 6-chromaticity is
  genuinely a consequence of α = 2, not of a large clique.

**Do not say:**
- "new method" / "first to observe α = 2 ⇒ χ ≥ n/2" (see §3).
- "χ_marble(4) = 6" — we have only the lower bound; the upper bound is κ(4) + 1 = 25 at best, and
  nothing like 6 is known.
- "extremal" or "optimal" for the α = 2 route without the caveat that it depends on the conjectured
  f(4) = 12 (12-point sets are known to exist; ours is not the largest).
- anything about d ≠ 4 except the exact d = 5 certificate (§5) and the table.
- any claim that d = 5, 6, 7 bounds are improved. They are not.
- the 10 ≤ χ(6) comparison without the phrase "for balls of arbitrary radii" — that is Chen's
  Bagchi–Datta-type lemma, and conflating the two models is exactly the error the project has been
  careful to avoid everywhere else.

## 5. Higher dimensions: what we can now support, and what we cannot

**Solid, exact, new as a certificate (not as a theorem): d = 5.** The 16 even-weight sign vectors
a/(2√2) ∈ ℝ⁵ give 16 unit spheres with *all squared distances exactly rational* — Hamming distance
2 ⇒ squared distance 1 (80 contacts), Hamming distance 4 ⇒ squared distance 2. The contact graph is
the halved 5-cube (10-regular, α = 2 because every one of the 560 triples contains a distance-2 pair),
so χ ≥ 8, and an explicit 8-colouring (8 classes of 2) gives χ = 8. This reproduces Cantwell's bound
as an integer-arithmetic certificate: `python3 -m packchrom.r5_halved` →
`results/r5_halved5cube_certificate.json`. It is a *verification*, not a new bound, and must be
described that way — but it is a valuable anchor: it shows the whole method (α = 2 → pigeonhole) and
it makes the paper's d = 4 claim sit in a family rather than alone.

**Dead ends, now measured (do not retry):**
- Cross-polytope bases in d = 3…7 plus all apexes: χ = d + 1 exactly. No gain.
- Demihypercube bases plus apexes: d = 4 → 24 points, χ = 5 (worse than our 11-point χ = 6);
  d = 5 → 32 points, α jumps to 16, χ = 8 (no gain). Apexes over any base with χ_base ≤ d + 1 cannot
  beat d + 1, which is why the 600-cell (χ_base = 5 > d + 1 = 4) was special.
- Max-α≤2 ILP over the apex-extended demihypercube pools: exactly 16 in d = 5, 10 in d = 4 — i.e. the
  base itself is the largest almost-equidistant subset of these pools.

**The live lever for d ≥ 6 (needs a literature check before any claim).** χ_unit(d) ≥ χ(½Q_d): the
demihypercube of dimension d is *always* a unit packing in ℝ^d, so every chromatically-difficult
halved cube is a sphere-packing certificate. Known values of χ(½Q_n) are 4, 8, 8, 8, 8, 13, [13,14],
≥15 (n = 4,…,11). Reading off d = n: d = 6 → 8, d = 7 → 8, d = 8 → 8, **d = 9 → 13**, d = 10 →
[13,14], d = 11 → ≥15. At d = 9 this appears to beat the generic d + 3 = 12; whether it beats the
actual record at d = 9 is *not* something I could confirm, and the halved-cube chromatic numbers are
themselves partly open (Kokkala–Östergård 2018 compute up to n ≈ 13). This is a cheap, real avenue:
it needs a literature check of the current record at d = 9…13, and then possibly a *new* halved-cube
colouring/independence computation. It is the strongest route to a second, genuinely higher-dimensional
result, and it does not require any new geometry at all.

**The real long-term lever** remains almost-equidistant sets: f(10) ≥ 26 gives χ ≥ 13, f(22) ≥ 100
gives χ ≥ 50, if those sets (Yi–Bu–Gill 2026, from Hoffman–Singleton/Gewirtz/M₂₂/Higman–Sims) are
realisable with all pairwise distances ≥ 1 — they are built for the "no two closer than 1" convention,
so this is plausible and worth checking carefully. If it works, d = 10 and d = 22 are brand-new
territory.

## 6. Suggested paper

- **Title:** *A 6-chromatic packing of congruent spheres in four dimensions* (avoids "unit-sphere
  contact graph" jargon in the title; states the result).
- **Length:** 8–12 pages, arXiv math.MG with math.CO cross-list. Not a journal first submission —
  post, then decide. (Chen's paper is the natural home journal-wise; a note in *Discrete Mathematics*
  or *Geometriae Dedicata* is plausible if the framing is right.)
- **Sections:** (1) introduction, the table of known bounds, statement of the theorem, the two model
  distinctions (congruent vs arbitrary radii; contact graphs vs point-colouring graphs) spelled out so
  no reader conflates them; (2) the elementary observation α = 2 ⇒ χ ≥ ⌈n/2⌉ with attribution to the
  Moser/Nechushtan/Cantwell instances; (3) the ℝ⁴ construction: 600-cell, apexing over the 600 K₄
  cells, the explicit 11 spheres in ℚ(√5), the exact packing proof, α = 2, the 6-colouring,
  vertex-criticality; (4) why 6 is sharp for the method (f(4) ≤ 13, the vertex-cover obstruction to a
  12th point, the conjecture); (5) the ℝ⁵ anchor (16 spheres, χ = 8 = Cantwell) and a short subsection
  on why apexing collapses in higher dimensions; (6) reproducibility appendix: exact fields, the
  verifier, the commands.
- **What must be in the appendix:** the coordinate table, the 36 contact pairs, the colouring, and the
  verifier invocation. Our `results/r4_eleven.py` is already structured as a self-contained
  certificate — reuse it nearly verbatim.

## 7. Referee-risk register

| risk | severity | mitigation |
|---|---|---|
| "α = 2 ⇒ χ ≥ n/2 is folklore" | high | concede immediately; put the weight on the explicit ℝ⁴ object, the exactness, and the sharpness/ceiling analysis |
| "d = 4 is subsumed by some MO answer / unpublished note" | medium | claim no priority; phrase as "we are not aware of"; the certificate stands alone regardless |
| "6 is a small number" | medium | the ceiling analysis turns it into "the best this natural method can do, unless f(4) = 13"; emphasise 6 > 5 = lifted, and the absence of any other route in d = 4 |
| conflation with arbitrary-radius ball packings | high if sloppy | explicit model section; never quote χ(6) ≥ 10 without "arbitrary radii" |
| the 11-point set is not the largest almost-equidistant ℝ⁴ set | medium | say so ourselves, cite f(4) ≥ 12 |
| exactness claims | low | every arithmetic step is in ℚ(√5) or ℤ; the verifier is independent code |

## 8. Bottom line for the next session

1. The d = 4 claim is publishable with the §6 framing; write it as a construction paper with a sharpness
   section, not as a method paper.
2. Add the d = 5 exact certificate as the anchor example (done: `packchrom/r5_halved.py`).
3. Before posting, do one literature pass on (a) the current record at d = 9…13 (for the halved-cube
   route), (b) whether Yi–Bu–Gill's f(10) ≥ 26 / f(22) ≥ 100 sets are unit-separated packings — those
   are the two candidate follow-up results, and the second would dwarf this note.
4. Do not spend more time on apex sweeps over symmetric bases; that mechanism is measured out (§5).
