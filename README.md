# Chromatic — exact chromatic numbers for contact graphs of congruent sphere packings

What is the largest chromatic number of the contact graph of a packing of congruent unit spheres in
$\mathbb{R}^d$? Write it $\chi_c(d)$. This repository contains certified constructions, the code
that produces them, and the accompanying paper.

Everything here is **exact**: coordinates in $\mathbb{Q}$, $\mathbb{Q}(\sqrt5)$ or $\mathbb{Q}(\sqrt2)$,
distance comparisons by exact arithmetic, colourings exhibited explicitly, and lower bounds that are
either pigeonhole arguments or UNSAT certificates. No result rests on numerical optimisation alone.

## Results

| $d$ | result | object | certificate |
|---|---|---|---|
| **22** | $\chi_c(22) \ge 50$, **exactly 50** | 100 unit spheres, 3850 contacts, two squared distances $2/5$ and $3/5$, rational coordinates | `results/r22_higman_sims_certificate.json` |
| **4** | $\chi_c(4) \ge 6$, **exactly 6** | 11 unit spheres, 36 contacts, $\alpha=2$, $\omega=4$, vertex-critical, coordinates in $\mathbb{Q}(\sqrt5)$ | `results/r4_11cell_certificate.json` |
| 5 | $\chi_c(5) \ge 8$, **exactly 8** | 16 unit spheres (halved 5-cube / Clebsch), squared distances exactly $\mathrm{Hamming}/2$ | `results/r5_halved5cube_certificate.json` |
| 3 | $\chi_c(3) \ge 5$ | 21 unit spheres, 46 contacts, three independent proofs of 5-colouring | `results/five_chromatic_certificate.json` |

Context: the published bounds are 8 at $d=5$ (Cantwell), 9 at $d=6$ (Chen), 14 at $d=7$ and 42 at
$d=21$ (Ismailescu–Lee–Lee), and 45 at $d=22$ (Chen, Delsarte graph). Dimension 4 had only the
lifted value 5. For the very graph we use in dimension 22, Chen's table records only Hoffman's
$80/3 \approx 26.7$; our exact value is 50.

The mechanism behind $d=22$ and $d=4$ is the same one line: **a packing with no independent triple
has $\chi \ge \lceil n/2 \rceil$**. In dimension 22 the packing is a two-distance set built from the
Higman–Sims graph (so the hypothesis is structural); in dimension 4 it is a geometric construction
from the 600-cell (apex on each of the 600 tetrahedral cells, giving $K_5$), with the hypothesis
verified exhaustively.

## Paper

- [`paper/main.pdf`](paper/main.pdf) — **the compiled paper** (6 pages).
- [`paper/main.tex`](paper/main.tex) — arXiv source (LaTeX, `amsart`; compile with `pdflatex` or
  `tectonic -X compile main.tex`).
- [`paper/PAPER.md`](paper/PAPER.md) — the same content in Markdown, for reading here.
- [`results/REPORT.md`](results/REPORT.md) — the full technical report (dimensions 3, 4 and 5, plus
  the structural obstructions).
- [`results/SRG_ROUTE.md`](results/SRG_ROUTE.md) — the strongly-regular-graph route in detail.
- [`results/NOVELTY.md`](results/NOVELTY.md) — what is new, what is folklore, and how to frame it.
- [`results/GENERAL_RD.md`](results/GENERAL_RD.md) — the relation to χ(ℝ^d) (Hadwiger–Nelson): why
  the α = 2 device is the classical (M, D, δ)-critical-configuration method and why it is capped at
  O(d^{4/3}) against the exponential lower bounds.

## Reproduce

```bash
pip install numpy scipy pysat networkx

# dimension 22: build, verify, then re-verify independently from the certificate only
python3 -m packchrom.r22_higman
python3 results/r22_verify.py

# dimension 4
python3 -m packchrom.r4_eleven
python3 results/r4_six_verify.py results/r4_11cell_certificate.json

# dimension 5 (integer arithmetic only)
python3 -m packchrom.r5_halved

# the srg route on the classical triangle-free strongly regular graphs
python3 -m packchrom.srgpack
```

The larger objects (316- and 91-sphere packings in dimension 4, which the 11-sphere object was
reduced from) are rebuilt with `python3 -u -m packchrom.r4_six` (≈150 s) and
`python3 -m packchrom.r4_core`. The dimension-3 results are reproduced with
`python3 -m packchrom.exactchain` and `python3 -m packchrom.final`.

## Layout

```
paper/            arXiv source and Markdown rendering
packchrom/        the code (import from the repository root; the package is not installed)
  r22_higman.py      dimension 22: Witt design S(3,6,22), Higman-Sims, exact projector, chi = 50
  srgpack.py         the general lemma: triangle-free srg -> exact packing -> chi = n/2
  r4_eleven.py       dimension 4: the 11 spheres, self-contained certificate
  r4_exact.py        exact arithmetic in Q(sqrt5), the 600-cell, apexes, contact graphs
  r4_six.py          the 316-sphere packing (chi = 6) the 11-sphere object was reduced from
  r4_core.py         vertex-critical reduction
  r5_halved.py       dimension 5: the halved 5-cube, integer certificate
  exactchain.py      dimension 3: the certified 21-sphere, 5-chromatic packing
  nechushtan.py, final.py, chainscan.py, ...  dimension-3 experiments (see REPORT.md)
results/          certificates (.json), independent verifiers (.py), reports (.md), figures
external/         third-party source material (graphs and papers used for cross-checks)
```

## Licence

MIT — see [LICENSE](LICENSE).
