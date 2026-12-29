# Key results (machine-checkable summary)

chi_unit(3) = sup over finite equal-sphere packings P in R^3 of chi(tangency graph of P).
Also called the chromatic number of a "marble graph".

LITERATURE RANGE:  5 <= chi_unit(3) <= 9   (exact value OPEN)
  lower bound: Maehara, Graphs Combin. 23 (2007) 307-320.
  upper bound: Kertesz (1994); one-sided kissing number = 8  =>  contact graph is
               8-degenerate  =>  9 colours always suffice.
  Ordinary kissing number tau_3 = 12 would only give 13.

================================================================================
DIMENSION 4 (new, exact):   chi_unit(4) >= 6
================================================================================
  HEADLINE OBJECT: 11 congruent unit spheres in R^4, min centre distance exactly 1,
  36 unit contacts, contact graph chromatic number EXACTLY 6.
    Certificate: results/r4_11cell_certificate.json
    Self-contained reproduction: python3 -m packchrom.r4_eleven
    Independent verifier (reads only the JSON, own exact arithmetic + both SAT solvers):
      python3 results/r4_six_verify.py results/r4_11cell_certificate.json

  PROOF.  Indices are the pairs of the 6-colouring {0,10},{1,4},{2,5},{3,6},{7,8},{9}.
    * alpha = 2: all C(11,3) = 165 triples of centres contain a pair at distance exactly 1
      (brute-force checked; the graph is not complete, omega = 4), so every colour class
      has at most 2 spheres  =>  chi >= ceil(11/2) = 6.   [pigeonhole, no computer needed]
    * a proper 6-colouring exists: p0,p10 -> 0; p1,p4 -> 1; p2,p5 -> 2; p3,p6 -> 3;
      p7,p8 -> 4; p9 -> 5   =>  chi <= 6.
    * Cross-checks: CaDiCaL and Glucose both say 5-colouring UNSAT, 6-colouring SAT;
      an independent backtracking search agrees; the graph is vertex-critical
      (deleting any one sphere leaves a 5-colourable graph).

  COORDINATES (phi=(1+sqrt5)/2, h=phi/2, g=(3+sqrt5)/4, e=(sqrt5-1)/4; all in Q(sqrt5)):
    p0=(-h,h,h,h)          p1=(-1/2,0,g,h)        p2=(0,1/2,h,g)
    p3=(0,h,g,1/2)         p4=(0,g,1/2,h)         p5=(-1/2,phi,g,h)
    p6=(-1/2,g,h,phi)      p7=(-h,1/2,g,phi)      p8=(e,g,g,g)
    p9=(-h,h,h+1,h)        p10=(0,1/2,h+1,g)
    36 contacts: (0,1)(0,2)(0,3)(0,4)(0,5)(0,6)(0,7)(0,9)(1,2)(1,3)(1,7)(1,9)(1,10)
                 (2,3)(2,4)(2,6)(2,7)(2,8)(2,10)(3,4)(3,5)(3,8)(3,9)(3,10)(4,5)(4,6)
                 (4,8)(5,6)(5,8)(5,9)(6,7)(6,8)(7,9)(7,10)(8,10)(9,10)

  ORIGIN: 5 spheres are vertices of the 600-cell scaled by phi, 6 are apex spheres of its
  tetrahedral cells; the object was extracted by vertex-critical reduction from a
  316-sphere packing (120 + 196 apexes, 1955 contacts, chi = 6)
  -> results/r4_six_chromatic_certificate.json, packchrom/r4_six.py, packchrom/r4_core.py.

  WHY IT WORKS IN R^4 AND NOT IN R^3 (the dimension in Theorem C above):
    k points at mutual distance 1 span a (k-1)-space, so the equidistant locus has
    dimension d-(k-1).  For a K4:  d=3 -> a point at sqrt(6)/4 = 0.6124 != 1 (Theorem C,
    no apex);  d=4 -> a line, and the two points at distance exactly 1 exist
    (height sqrt(1-3/8) = sqrt(10)/4 = 0.7906).  Apex + K4 = K5 = largest possible clique
    of a congruent unit-sphere contact graph in R^4 (K6 would need a regular 5-simplex,
    i.e. R^5).  Each sphere tangent to a K4 is forced onto the one colour missing from
    that K4, and two tangent apexes over cells sharing an edge cannot take the same colour.

  600-CELL BASELINE (results/sixhundredcell_certificate.json, packchrom/r4_600cell.py):
    120 unit spheres, 720 contacts, 12-regular, every neighbourhood an icosahedron
    (alpha = 3, chi = 4), chi = 5 exactly (neighbourhood bound 4+1; alpha = 24 gives
    ceil(120/24) = 5; explicit 5-colouring with five classes of 24; 4-colouring ILP-infeasible).
    On its own this only reproduces the lifted bound 5; the apexes are what give 6.

  LITERATURE: explicit congruent-unit constructions start at dimension 6 (Maehara/Chen:
    q^3-q^2+q, chi = q^3+1) and 7 (Ismailescu-Lee-Lee 2026: q^2-q+1, chi >= 2d).
    Dimension 4 is not covered by either; the 9-chromatic "R^4" graphs of
    Exoo-Ismailescu-Lim are distance graphs whose point sets are not packings.

================================================================================
DIMENSION 22 (new, exact):   chi_unit(22) >= 50  -- and EXACTLY 50
================================================================================
  Published record at d=22 is 45 (Chen, Delsarte graph row); Chen's own Higman-Sims row
  gives only Hoffman's 80/3 = 26.67 for the very same graph.  We evaluate it exactly.
    Certificate: results/r22_higman_sims_certificate.json
    Reproduction: python3 -m packchrom.r22_higman
    Independent verifier (reads only the JSON, exact Fractions):
      python3 results/r22_verify.py
  OBJECT: 100 congruent unit spheres in R^22, min distance exactly 1, 3850 contacts,
    alpha = 2, chromatic number exactly 50.
  HOW: Q = (A-22I)(A-2I)/300 for the Higman-Sims graph srg(100,22,0,6) is an exact
    rational projector of rank 22; its 100 rows are the points, at exactly two squared
    distances 2/5 (non-adjacent pairs = the 3850 contacts) and 3/5 (= the 1100 HS edges).
    Scale by sqrt(5/2): a packing with the COMPLEMENT of the Higman-Sims graph as contact
    graph.  HS is triangle-free (lambda = 0) => omega = 2 => alpha = 2 => chi >= 50.
    A perfect matching of HS (50 far pairs) is an explicit 50-colouring => chi <= 50.
    Hence chi = 50 EXACTLY -- no SAT solver needed, all arithmetic rational.
  The Higman-Sims graph is built from the Witt design S(3,6,22): 22 points, 77 hexads,
    1 extra vertex; the 77 hexads are hard-coded in packchrom/r22_higman.py and re-verified
    (each of the 1540 triples lies in exactly one hexad).
  SAME ROUTE, other dimensions (python3 -m packchrom.srgpack):
    Petersen  srg(10,3,0,1)  ->  10 spheres in R^4,  chi = 5   (our 600-cell object: 6)
    Clebsch   srg(16,5,0,2)  ->  16 spheres in R^5,  chi = 8   = Cantwell, exact
    Gewirtz   srg(56,10,0,2) ->  56 spheres in R^20, chi = 28  (published 27; graph not yet built)
    M22       srg(77,16,0,4) ->  77 spheres in R^21, chi = 39  (published 42: no gain)
    H-S       srg(50,7,0,1)  ->  50 spheres in R^21, chi = 25  (published 42: no gain)
  Full account: results/SRG_ROUTE.md

================================================================================
DIMENSION 5 (verified, exact — reproduces Cantwell's bound as a certificate)
================================================================================
  chi_unit(5) >= 8 (Cantwell, MathOverflow 8488; published bound, NOT improved here).
    Certificate: results/r5_halved5cube_certificate.json
    Reproduction: python3 -m packchrom.r5_halved            (0.2 s, integer arithmetic)
  OBJECT: the 16 sign vectors of {+-1}^5 with an even number of minus signs, as points
    p(a) = a/(2*sqrt2).  Then |p(a)-p(b)|^2 = Hamming(a,b)/2  (exactly):
      Hamming 2  ->  squared distance 1  (a contact)         80 contacts
      Hamming 4  ->  squared distance 2  (no contact)
    so this is a genuine packing of 16 congruent unit spheres with min distance exactly 1.
    Contact graph = halved 5-cube (Clebsch complement): 16 vertices, 80 edges, 10-regular.
    alpha = 2 (all C(16,3) = 560 triples contain a distance-2 pair)  =>  chi >= 8.
    Explicit 8-colouring, 8 classes of 2: [0,1,2,3,3,2,1,0,4,5,6,7,7,6,5,4]  =>  chi <= 8.
    Hence chi = 8 exactly.  Squared distances are rational, so nothing here is numerical.

================================================================================
PER-DIMENSION TABLE (congruent unit spheres only; other models excluded)
================================================================================
  d | best known chi | how
  2 | 4              | Moser spindle (7 points, alpha = 2)
  3 | 5              | Nechushtan 10-point set (alpha = 2); certified 21 spheres here
  4 | 6  <-- OURS    | 11 spheres in Q(sqrt5)^4, alpha = 2, exact
  5 | 8              | halved 5-cube / Clebsch (Cantwell); exact certificate above
  6 | 9              | Chen: d = q^3-q^2+q, chi = q^3+1, q = 2
  7 | 14             | Ismailescu-Lee-Lee 2026: d = q^2-q+1, chi >= 2d
  9 | >= 13          | halved 9-cube chi = 13 (Godsil; Kokkala-Ostergard) embeds as unit packing
  NB: d+2 (trivial), d+3 (Maehara), d+4 for d = 2^k-2 (Linial-Meshulam-Tarsi), and
  10 <= chi(6) via Cantwell + Bagchi-Datta -- the last one is for BALLS OF ARBITRARY
  RADII and must never be quoted as a unit-sphere bound.
  NOTE THE PATTERN: for d <= 5 every best bound is an alpha = 2 (almost-equidistant)
  construction; from d = 6 the spectral/Smith-graph method wins.

================================================================================
SHARPNESS OF THE R^4 RESULT INSIDE THE METHOD
================================================================================
  * f(4) <= 13 (Balko-Por-Scheucher-Swanepoel-Valtr, Graphs Combin. 2020), so no
    alpha = 2 packing in R^4 exceeds 13 points and chi <= 7 by pigeonhole; under their
    conjecture f(4) = 12 the method caps at 6 = our value.
  * Our 11 spheres are maximal: a 12th sphere must be tangent to one endpoint of every
    one of the 19 non-contact pairs, whose graph has MINIMUM VERTEX COVER 7 (exact ILP)
    -> seven simultaneous unit-distance constraints in R^4.  Checked: 0 of the 316
    spheres of the surrounding packing can be added while keeping alpha <= 2.
  * Hence chi = 7 in R^4 needs a different gadget, not a larger copy of this one.
  * Apex mechanism boundary (measured, do not retry):
      cross-polytope bases d = 3..7 + all apexes  ->  chi = d+1 exactly
      demihypercube d = 4: 8 pts, alpha 2, chi 4  + apexes -> 24 pts, alpha 16, chi 5
      demihypercube d = 5: 16 pts, alpha 2, chi 8 + apexes -> 32 pts, alpha 16, chi 8
      max-alpha<=2 ILP over those pools returns the base itself (16 in d=5, 10 in d=4)
    Apexes help only when chi_base > d+1; the 600-cell (chi_base = 5 > 4) was the
    unique opportunity in the dimensions we scanned.

  NEXT TARGETS (literature-first): (1) chi_unit(d) >= chi(half-cube Q_d) gives >= 13 at
  d = 9; check the record there.  (2) Yi-Bu-Gill 2026: f(10) >= 26, f(22) >= 100 -> if
  those sets are unit-separated packings, chi >= 13 in R^10 and chi >= 50 in R^22.

  PUBLISHABILITY: see results/NOVELTY.md (verdict: publishable as a construction note
  about d = 4; the alpha = 2 pigeonhole itself is elementary and related to the Moser /
  Nechushtan / Cantwell devices, so do not claim it as a new method).

================================================================================
MAIN RESULT HERE (new, exact):
  * An explicit packing of 21 congruent unit spheres whose tangency graph has
    chromatic number exactly 5.  Machine-checkable certificate:
      - results/five_chromatic_certificate.json
      - results/five_chromatic_points.npy
      - packchrom/exactchain.py  (run: python3 -m packchrom.exactchain)
  * Construction: planar chain of k=5 links of length L = 2*sqrt(2/3), constant turning
    angle gamma = 2*arcsin(sqrt((5-sqrt(5+sqrt(6)))/8)) = 64.383601995 deg, common base
    triangle azimuth alpha = pi; one equilateral triangle per link in the link's
    perpendicular-bisector plane.
  * 21 points, 46 unit contacts, minimum pairwise distance exactly 1, smallest
    non-structural distance >= 1.074365815616 (rigorous interval lower bound),
    chi = 5 (exhaustive DSATUR).
  * Symbolic closing-chord proof: with b = sqrt(5+sqrt(6)),
    sin(5u)/sin(u) = 16s^4-20s^2+5 = sqrt(6)/4 with s^2=(5-b)/8, so |X_0 X_5|^2 = 1.
  * Colouring argument: each link's triangle T_j together with X_{j-1} and X_j is a K4,
    so every proper 4-colouring forces colour(X_{j-1}) = colour(X_j); chaining forces
    all six anchors to one colour, contradicting the edge X_0 X_5.  chi >= 5, and the
    explicit colouring X_j = j mod 2, T_j = {2,3,4} gives chi <= 5.

MINIMALITY INSIDE THE FAMILY (packchrom/chainscan.py):
  k links -> points -> best min non-structural distance (over all roots of the closure
  equation and all azimuths):
    k=2: 9 points,  0.599242  (overlaps)
    k=3: 13 points, 0.590722  (overlaps)
    k=4: 17 points, 0.898118  (overlaps)
    k=5: 21 points, 1.074366  VALID   <-- the construction
    k=6: 25 points, 1.186679
    k=7: 29 points, 1.263614
    k=8: 33 points, 1.319172

COMPUTED (results/final_results.json):
  * 10 explicit constructions + 300 random contact-rich growth packings: all valid,
    all chi <= 4.
  * 300 packings x 3 directions: max strictly-higher neighbours = 8 (matches the
    one-sided kissing number), max height-greedy colours = 7, max clique = 4.
  * Raiskii graph (8 vertices, 18 edges, chi = 5): exact R^3 realisation recovered;
    rigid (4 congruent realisations); all 18 edges = 1 (error < 4e-8) BUT two vertices
    are 0.0978 apart  =>  NOT a packing.
  * Moser spindle (7 vertices, chi = 4): min pairwise distance 0.4574  =>  not a
    penny graph (confirmed in the literature too).
  * Shukla 2026 (108 vertices, 590 edges, chi = 6, coords in Q(sqrt5)^3, exact
    integer check): 1503 of 5778 pairs at distance < 1 (min 0.00929)  =>  not a packing.
  * de Grey-Haugstrup 2022 (47 vertices, 146 edges, chi = 6): 375 of 1081 pairs at
    distance < 1 (min 0.10220)  =>  not a packing.
  * Nechushtan graph (10 vertices, 26 edges, chi = 5), exact embedding from the Wolfram
    notebook: all 26 edges = 1, but 7 of 19 non-edges are < 1 (min 0.586302)  =>  NOT a
    packing.  Khalladi (2026): every realisation is congruent up to relabeling, so no
    overlap-free realisation exists; hence the 6-chromatic graphs built from Nechushtan
    clamps (de Grey 2020, de Grey-Haugstrup 2022, Khalladi 2026) are not marble graphs.
    Its forcing structure: two tritetrahedral gadgets (three K4's around a common edge)
    sharing the non-adjacent pair {6,9}; gadget A forces colour(6)=colour(4), gadget B
    forces colour(6)=colour(3), and 3-4 is an edge  =>  zero proper 4-colourings.
  * One-edge extension of the 21-vertex 5-chromatic graph: all 164 possible added
    tangencies leave the graph 5-colourable  =>  no 6-chromatic supergraph this way.
  * Crowding threshold for two gadgets sharing an anchor: turn angle >= ~102-104 deg.
  * 3000 random valid packings (12-26 spheres): chromatic number 4 in every case.

STRUCTURAL OBSTRUCTIONS TO A 6-CHROMATIC PACKING (packchrom/sixstruct.py):
  * Theorem A.  The "two apices over a 4-chromatic core" scheme (which would give a
    6-chromatic marble graph) is geometrically IMPOSSIBLE: two spheres tangent to every
    vertex of a core put the core on the circle S(u,1) n S(v,1), and a graph on a circle
    has chromatic number <= 3, so the core cannot be 4-chromatic.
  * Theorem B (strengthened).  NO palette argument can force two spheres to share a
    colour in every 5-colouring, at any distance: the common neighbourhood of two
    spheres is the circle {p : |p-x| = |p-y| = 1}, so it is coplanar and the graph it
    induces is a subgraph of a union of paths and cycles -- chi <= 3, omega <= 3.  A set
    can be forced to use four colours only if it contains a K4, which the circle cannot
    contain.  (The weaker distance form: four common neighbours need d <= sqrt(2),
    while the chain link is 2*sqrt(2/3) = 1.63299 > sqrt(2); the "witness sphere tangent
    to both apices" variant fails too, the best witness being 0.577272 from the nearest
    vertex of the base triangle.)
  * Theorem C.  A K4 of an R^3 marble graph has NO common neighbour: four mutually tangent
    spheres are a regular tetrahedron of side 1, and the only point equidistant from
    four affinely independent points is the circumcentre, at distance sqrt(6)/4 =
    0.6123724 != 1.  DIMENSION CAVEAT: the equidistant locus of a K4 has dimension d-3,
    so this is a 3-dimensional statement.  In R^4 the locus is a line and the apex DOES
    exist -- this is precisely what the dimension-4 construction below exploits.  So the "two apexes over a K4" gadget -- the only natural way to
    force colour equality at the 5-colour level -- does not exist.
  * Theorem D (packchrom/splice2cert.py).  The ONE-POINT tritetrahedral splice is
    never a packing.  The family is TWO-dimensional: alpha = azimuth of the arm 6->3 on
    the cone of half angle arccos(13/16), and psi = position of gadget B's outer-circle
    centre on the circle of radius sqrt(3)/6 about mid(6,3) (an earlier version of this
    work froze that centre at two points and scanned only a one-dimensional slice).
    Interval arithmetic (mpmath.iv) over a complete adaptive cover of [0,2pi)^2:
    13554 cells certified, 0 undecided, certified upper bound for the minimum
    non-structural distance 0.928594 < 1.  Numerically the best member reaches
    0.599468 (alpha = 1.550783, psi = 5.779600), 25 contacts, chi = 5.
  * Pair splice (packchrom/ttsplice.py): the equation |3-4| = 1 has exactly two roots in
    the one-parameter family and both are the published Nechushtan realisation (26 unit
    pairs, 7 overlaps, min 0.586302) => no non-overlapping variant either.
  * Only the "hub" scheme survives: G = R + {h} with R 5-chromatic and h tangent to
    every vertex of R.  It needs R to have <= 12 vertices (kissing number), omega <= 3,
    and to lie on a unit sphere; the smallest 5-chromatic graph with omega = 3 is
    Mycielski(K4) with 9 vertices.  No such spherical 5-chromatic unit-distance graph
    is known.
  * Colour-class-size method (the newest published method, Ismailescu-Lee-Lee,
    arXiv:2611.23767, Nov 2026: chi >= |V|/alpha; their d=7 example gives 56 balls
    with alpha = 4, i.e. 14 colours).  Applied to R^3 in packchrom/alphasearch.py:
    the certified 21-sphere chain has alpha = 5 (n/alpha = 4.20); the densest
    packings (FCC, HCP) have 4-colourable contact graphs, so alpha >= n/4 there.
    Best n/alpha found: 4.20 -- far short of the 6 that would give a 6-chromatic
    marble graph by this route.  The new paper covers d in {7,21,43,73}; dimension 3
    is untouched, and the range there is still 5 <= chi <= 9.

CONCLUSION: the exact value of chi_unit(3) is unknown; 5 <= chi_unit(3) <= 9.
The lower bound is here given by an explicit exactly-verified packing.  The recent
6-chromatic unit-distance results in R^3 do NOT transfer to packings -- and for the
Nechushtan component they provably cannot.
