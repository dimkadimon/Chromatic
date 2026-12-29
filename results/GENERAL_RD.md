# The general problem χ(ℝ^d): what our tools can and cannot do

**Question.** Can the machinery of this repository (α = 2, almost-equidistant sets, exact
two-distance constructions) make progress on the *general* chromatic number of ℝ^d — the
Hadwiger–Nelson problem and its d-dimensional analogues?

**Answer.** No, and the reason is structural rather than a matter of effort. The device is not
merely related to the general problem: **it is the classical method for it**, and that method is
provably capped at a subexponential rate while χ(ℝ^d) is known to grow exponentially. Concretely,
our two theorems transfer as χ(ℝ^22) ≥ 50 and χ(ℝ^4) ≥ 6, both far below the known bounds 9 and
(well over) 50.

---

## 1. The transfer, and its name in the literature

A finite set P ⊂ ℝ^d with no independent triple (α = 2) has unit-distance graph with independence
number 2, so every colour class of any proper colouring of ℝ^d contains at most 2 points of P and

$$\chi(\mathbb{R}^d)\ \ge\ \lceil |P|/2\rceil .$$

No packing condition is needed here — unlike for contact graphs (χ_c), where the minimum-distance
constraint is part of the model.

This is exactly Rogers' framework of critical configurations (Larman–Rogers, *Mathematika* 19
(1972)): an **(M, D, δ)-critical configuration** is a set of M points such that among any D+1 of
them some pair is at distance δ. Then χ(ℝ^d) ≥ M/D, and the aim is to maximise M/D. The case
D = 2 is precisely an **almost-equidistant set**, which is why Balko–Pór–Scheucher–Swanepoel–Valtr
study f(d) in the first place.

So our α = 2 pivot and the general problem share one and the same device. What our exact
certificates add is *certainty about specific sets*, not a new route.

## 2. Where our numbers stand

Best known lower bounds for χ(ℝ^d) (Cherkashin–Kulikov–Raigorodskii, arXiv:1512.03472, and the
sources below), against what the (M, 2, 1) route gives from the best almost-equidistant sets we can
certify:

| d | known χ(ℝ^d) ≥ | (M,2,1) route: ⌈M/2⌉ | our certificate |
|---|---|---|---|
| 2 | **5** (de Grey 2018; a 2026 argument of OpenAI claims ≥ 6 without exhibiting a graph) | 4 | Moser spindle, 7 pts (not a packing, but valid here) |
| 3 | **6** (Nechushtan) | 5 | f(3) = 10 |
| 4 | **9** (Exoo–Ismailescu–Lim 2014) | 6 | our 11 spheres, α = 2 |
| 5 | **9** | 8 | Clebsch, 16 pts |
| 6 | **11** | 9 | f(6) ≥ 18 |
| 7 | **15** | 10 | f(7) ≥ 20 |
| 8 | **19** | 12 | f(8) ≥ 24 |
| 9 | **22** | 12 | f(9) ≥ 24 |
| 10 | **30** | 13 | Yi–Bu–Gill, f(10) ≥ 26 |
| 11 | **35** | — | — |
| 12 | **37** | — | — |
| 20 | ≫ 28 | 28 | Gewirtz, 56 pts |
| 21 | ≫ 39 | 39 | M22, 77 pts |
| 22 | ≫ 50 | **50** | **Higman–Sims, 100 pts** |
| d → ∞ | **(1.239…)^d** (Raigorodskii) | O(d^{4/3}) | — |

The route is *uniformly dominated*: the best known bound exceeds ⌈M/2⌉ in every dimension where
both are known, and the gap widens with d.

## 3. Why it can never catch up

f(d) ≤ c·d^{4/3} (Kupavskii–Mustafa–Swanepoel 2019, improving Balko et al.'s d^{3/2}), and
Polyanskii conjectures f(d) = O(d). Hence the (M, 2, 1) route can only ever prove

$$\chi(\mathbb{R}^d)\ \ge\ \tfrac12 f(d)\ =\ O(d^{4/3}),$$

while Raigorodskii's bound, refined from Frankl–Wilson, gives χ(ℝ^d) ≥ (1.239…)^{d} for large d.
**The α = 2 device is therefore provably worthless for the general problem in high dimensions** —
subexponential against exponential. There is no clever choice of almost-equidistant set that fixes
this; it is an upper bound on the method.

Neither does the packing refinement help: χ_c(d) ≤ χ(ℝ^d), so everything we prove for congruent
sphere packings transfers *upward* only, and weakly.

## 4. What would actually be progress, and what it costs

| avenue | what it needs | realistic in this setup? |
|---|---|---|
| Improve a small-d record (χ(ℝ²) ∈ [6,7], χ(ℝ³) ∈ [6,15], χ(ℝ⁴) ∈ [9,54]) | de Grey/Polymath16-style search over dense overlapping unit-distance gadgets; thousands to millions of graph-minimisation steps, weeks of CPU | no — each historical step took months |
| Certify a published record independently (Parts 509-vertex / Heule 449-vertex 5-chromatic plane graphs; the 65-vertex 9-chromatic ℝ⁴ graph) | DRAT proofs of UNSAT for 4-colouring / 8-colouring | **yes**, moderately: reproducibility, not new bounds; needs the graph data |
| Improve f(d) itself (BPSSV programme) | new almost-equidistant constructions; helps χ(ℝ^d) only in low d, and capped as in §3 | marginal: we already reproduce the best known values (Clebsch, Higman–Sims, M22) |
| Fractional/measurable variants | m₁(ℝ^d) density bounds, LP on unit-distance graphs | possible but a different, hard literature |

## 5. Bottom line for the paper

State the transfer honestly — one sentence: our sets also give χ(ℝ^22) ≥ 50 and χ(ℝ^4) ≥ 6, but
these are dominated by the classical constructions (9 in ℝ⁴; exponential in ℝ²²) — and add the
ceiling of §3 as a remark, so that no reader mistakes the packing results for statements about the
Hadwiger–Nelson problem. This is a *scope* statement, and it strengthens rather than weakens the
paper: the packing model is where exact values are attainable, and that is precisely the point.

## References

- Larman, Rogers, *Mathematika* 19 (1972) 1–24 — (M, D, δ)-critical configurations.
- Balko, Pór, Scheucher, Swanepoel, Valtr, *Almost-equidistant sets*, Graphs Combin. 36 (2020).
- Kupavskii, Mustafa, Swanepoel, *Combin. Probab. Comput.* 28 (2019) 280–286 — f(d) ≤ O(d^{4/3}).
- Cherkashin, Kulikov, Raigorodskii, arXiv:1512.03472 — the table of small-dimensional bounds.
- Exoo, Ismailescu, Lim, *Discrete Comput. Geom.* 52 (2014) 416–423 — χ(ℝ⁴) ≥ 9.
- de Grey, arXiv:1804.02385 (2018) — χ(ℝ²) ≥ 5.
- Raigorodskii, *Uspekhi Mat. Nauk* 55 (2000) — χ(ℝ^d) ≥ (1.239…)^{d}.
- Frankl, Wilson, *Combinatorica* 1 (1981) 357–368.
