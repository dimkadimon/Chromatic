# The srg route: exact chromatic numbers in ℝ⁴, ℝ⁵, ℝ²⁰, ℝ²¹, ℝ²²

**One-line summary.** Every triangle-free strongly regular graph gives an exact packing of
congruent unit spheres in a computable dimension, and the α = 2 pigeonhole then pins the
chromatic number to *exactly* ⌈n/2⌉. Run on the Higman–Sims graph this gives

$$\boxed{\chi_{\mathrm{unit}}(22)\ \ge\ 50,\ \text{in fact exactly } 50}$$

against a published record of 45 at d = 22 (Chen's Delsarte entry) and 80/3 ≈ 27 for the very
same Higman–Sims row of Chen's table. It also gives χ = 8 exactly in ℝ⁵ (Cantwell's bound,
reproduced) and χ = 5 in ℝ⁴ (which our 600-cell object improves to 6).

---

## 1. The mechanism

Let G be a connected regular **triangle-free** graph on n vertices with adjacency matrix A and
smallest eigenvalue λ, of multiplicity m. Put

$$Q=\prod_{\mu\neq\lambda}\frac{A-\mu I}{\lambda-\mu}\qquad(\text{orthogonal projector onto the }\lambda\text{-eigenspace}).$$

The n rows q₁,…,q_n of Q are rational vectors spanning ℝ^m, and

$$|q_i-q_j|^2 \;=\; \begin{cases} t_{\text{adj}} & i\sim j\\ t_{\text{non}} & i\nsim j\end{cases}
\qquad\text{with } t_{\text{non}}<t_{\text{adj}}.$$

Rescaling by $t_{\text{non}}^{-1/2}$ therefore gives **n points in ℝ^m with all pairwise
distances ≥ 1 and minimum exactly 1** — a packing of congruent unit spheres — whose contact
graph is the **complement** of G. Because G is triangle-free, ω(G) = 2, so the contact graph has
independence number 2: every colour class has at most two spheres. Hence

$$\chi \;\ge\; \lceil n/2\rceil,$$

and a perfect matching of G (its pairs are at the *far* distance) is an explicit colouring with
⌈n/2⌉ colours. So **χ = ⌈n/2⌉ exactly**, with no computer search at all.

Two remarks that make this a *method* and not a trick:

- It is the general form of Cantwell's ℝ⁵ construction (Clebsch graph, 16 spheres, χ = 8) —
  which we reproduce exactly here — and of the two-distance almost-equidistant sets of
  Yi–Bu–Gill (2026), whose Theorem is exactly the "short-free" property we need (their
  distances are 1 and a > 1, so after scaling nothing is closer than 1).
- It is *stronger than the Hoffman bound* that the literature applies to the same graphs.
  Chen's Table 1 gives 1 − k/s for each Smith graph; for the Higman–Sims complement that is
  80/3 ≈ 26.67, whereas α = 2 gives 50. The pigeonhole uses only triangle-freeness, which the
  spectral bound does not see.

Everything is exact rational arithmetic: for every triangle-free srg the two non-principal
eigenvalues are integers, so Q is a rational matrix, the squared distances are rationals, and
all comparisons are exact.

## 2. The verified table

Dimension d = m (multiplicity of the smallest eigenvalue = n − 1 − multiplicity of λ₂),
chromatic number ⌈n/2⌉. "published at that d" quotes Chen's Table 1 (Hoffman bounds, the same
constructions) and the 2026 congruent-ball bound 2d at d = q²−q+1.

| graph | n | d | α | **χ = ⌈n/2⌉** | published at that d | status here |
|---|---|---|---|---|---|---|
| Petersen srg(10,3,0,1) | 10 | **4** | 2 | **5** | 5 (lifting / Chen) | exact, but our 600-cell gives **6** |
| Clebsch srg(16,5,0,2) | 16 | **5** | 2 | **8** | 8 (Cantwell) | exact, reproduced |
| Gewirtz srg(56,10,0,2) | 56 | **20** | 2 | **28** | 27 (Chen row (120,77,52,44): 80/3) | ↑ **improvement**, graph not yet built |
| Hoffman–Singleton srg(50,7,0,1) | 50 | 21 | 2 | 25 | 42 (Ismailescu–Lee–Lee: 2d) | no improvement |
| M22 srg(77,16,0,4) | 77 | 21 | 2 | 39 | 42 | no improvement |
| **Higman–Sims srg(100,22,0,6)** | 100 | **22** | 2 | **50** | **45** (Chen, Delsarte row) and 80/3 for the HS row itself | ↑ **record, fully verified** |

## 3. The ℝ²² result in detail (verified)

`python3 -m packchrom.r22_higman` → `results/r22_higman_sims_certificate.json`;
independent verifier: `python3 results/r22_verify.py`.

1. **Witt design.** The 77 hexads of S(3,6,22) are hard-coded in the module (they were found
   once by a randomised exact-cover search); the module re-verifies that every one of the 1540
   triples of 22 points lies in exactly one hexad.
2. **Higman–Sims.** Vertices = 22 points ∪ 77 hexads ∪ {∞}; ∞ adjacent to all points, a point
   adjacent to the hexads containing it, two hexads adjacent iff disjoint. Exact counting
   verifies srg(100,22,0,6): 1100 edges, every edge in no triangle (λ = 0), every non-edge in 6
   triangles.
3. **Exact projector** Q = (A−22I)(A−2I)/300 onto the −8 eigenspace; verified symmetric,
   idempotent, QA = −8Q, trace 22. The 100 rows span ℝ²².
4. **Two squared distances only**: 2/5 (non-adjacent pairs, 3850 of them) and 3/5 (the 1100
   HS edges); ratio 3/2. Scaling by $\sqrt{5/2}$ makes the minimum distance exactly 1, so we
   have 100 congruent unit spheres in ℝ²², 3850 contacts.
5. **α = 2**, checked on all C(100,3) = 161 700 triples ⇒ χ ≥ 50.
6. **Perfect matching** of the Higman–Sims graph: 50 far pairs, hence 50 colour classes of
   size 2, each independent in the contact graph ⇒ χ ≤ 50.
7. Hence **χ = 50 exactly**. The verifier re-derives all of this from the stored rational
   coordinates alone (4950 squared distances, exact fractions, rank, α, colouring).

The same machinery on the M22 graph (77 hexads, adjacent iff disjoint) gives srg(77,16,0,4),
77 spheres in ℝ²¹, χ = 39 exactly; on Petersen it gives 10 spheres in ℝ⁴ with χ = 5.

## 4. What this means for the two candidate papers

- **d = 22 is now the stronger result.** χ_unit(22) = 50 for an explicit packing, versus the
  published 45, and versus 80/3 for the same graph under the literature's spectral bound. It is
  an *equality*, not just a lower bound, and it needs no SAT solving.
- **d = 4 remains the more surprising one** (a gap in every table, a different mechanism) but is
  numerically small and its method is elementary.
- The natural paper now has **two theorems and one method**: the α = 2 evaluation of
  Smith-graph packings (d = 5 as the sanity anchor, d = 22 as the record), plus the
  geometric mechanism in ℝ⁴ that reaches 6 where the spectral route reaches only 5.
- **Novelty caveat.** The *construction* at d = 22 is in the literature (Chen's Table 1 lists the
  Higman–Sims complement in dimension 22, with Hoffman's 80/3; the MO answer of 2009 lists the
  same row); what is new is the exact value 50 and the observation that the α = 2 pigeonhole
  dominates Hoffman for this row. A referee will note that the argument is Cantwell's, applied
  to a different Smith graph. That is a legitimate but modest novelty claim — much safer than
  claiming a new method.
- Before writing: (i) re-read Chen's Table 1 rows to quote the exact published values at
  d = 20, 21, 22 (I quote 45 as the Delsarte row at d = 22 — confirm); (ii) confirm the 2026
  congruent-ball paper (2d at d = q²−q+1) does not also cover d = 22 (it covers 7, 21, 43, 73);
  (iii) build the Gewirtz graph to add d = 20 (χ = 28) to the table.

## 5. Dead ends from the same session (do not repeat)

- **Rd = 4, χ ≥ 7 via α = 2.** A 13-point almost-equidistant *packing* in ℝ⁴ would give 7 (and
  would settle f(4) = 13 against the BPSSV conjecture f(4) = 12). Two attempts failed: a
  soft-min L-BFGS search (12 and 13 points, 400 restarts, objective = "every triple has a unit
  pair") found nothing — admittedly a failure of the search, not evidence of non-existence; and
  our certified 11-sphere object is provably saturated (a 12th sphere needs 7 simultaneous
  unit-distance constraints). No srg route reaches d = 4 with more than 10 points (Petersen is
  the only triangle-free srg with n − 1 − m = 4 in the known list).
- **Halved cubes in high dimensions.** χ(½Q_n) is 4, 8, 8, 8, 8, 13, [13,14], ≥15 for
  n = 4,…,11 (Godsil; Kokkala–Östergård). The demihypercube is a unit packing in ℝ^n, so this
  gives χ_unit(9) ≥ 13, above the generic d + 3 = 12 — but *not* by the α = 2 route (α(½Q_n) ≥ 4
  for n ≥ 6, so the pigeonhole gives only ≈ 8). Proving 13 requires a real 12-colouring
  infeasibility computation on 256 vertices, which is beyond a casual SAT run, and at d = 21 the
  published 2d = 42 dwarfs it. **Verdict: check the record at d = 9–13 before investing.**
- **Direct sums / extended sets** of Yi–Bu–Gill give f(6) ≥ 18, f(7) ≥ 20, f(8), f(9) ≥ 24, but
  their paper states those are *not* short-free in general, so the α = 2 pigeonhole does not
  apply to them. Only the two-distance (srg) sets are safe.
