"""Figures for the report."""
import math
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, "/home/user")
from packchrom import core, raiskii as RK
from packchrom.experiments import double_tetrahedron, tetrahelix


def edges_of(P, tol=1e-7):
    adj = core.contact_graph(np.asarray(P, float), tol=tol)[0]
    return [(u, v) for u, nbrs in enumerate(adj) for v in nbrs if u < v]


def draw(ax, P, title, contact_colour="#2b6cb0", bad=(), bad_colour="#b7791f"):
    P = np.asarray(P, float)
    for (u, v) in edges_of(P):
        ax.plot([P[u, 0], P[v, 0]], [P[u, 1], P[v, 1]], [P[u, 2], P[v, 2]],
                color=contact_colour, lw=1.3, alpha=.85, zorder=1)
    for (u, v) in bad:
        ax.plot([P[u, 0], P[v, 0]], [P[u, 1], P[v, 1]], [P[u, 2], P[v, 2]],
                color=bad_colour, lw=3.0, alpha=.95, zorder=4)
    ax.scatter(P[:, 0], P[:, 1], P[:, 2], s=55, c="#e53e3e",
               edgecolors="k", linewidths=.5, depthshade=True, zorder=3)
    lim = P.max(axis=0) - P.min(axis=0)
    c = (P.max(axis=0) + P.min(axis=0)) / 2
    r = max(lim.max(), 1e-9) * 0.62
    ax.set_xlim(c[0] - r, c[0] + r)
    ax.set_ylim(c[1] - r, c[1] + r)
    ax.set_zlim(c[2] - r, c[2] + r)
    ax.set_title(title, fontsize=8.5)
    ax.set_axis_off()


def main():
    fig = plt.figure(figsize=(17, 9))

    # --- row 1: genuine marble graphs (valid packings), chi = 4 ----------
    t = (1 + math.sqrt(5)) / 2
    V = np.array([(0, 1, t), (0, -1, t), (0, 1, -t), (0, -1, -t), (1, t, 0), (-1, t, 0),
                  (1, -t, 0), (-1, -t, 0), (t, 0, 1), (t, 0, -1), (-t, 0, 1), (-t, 0, -1)], float)
    V = V / np.linalg.norm(V[0] - V[1])
    ax = fig.add_subplot(2, 5, 1, projection="3d")
    draw(ax, V, "icosahedron: 12 spheres, 30 contacts\nchi = 4   (valid packing)")

    ax = fig.add_subplot(2, 5, 2, projection="3d")
    draw(ax, tetrahelix(16), "tetrahedral helix: 16 spheres, 42 contacts\nchi = 4   (valid packing)")

    ax = fig.add_subplot(2, 5, 3, projection="3d")
    draw(ax, double_tetrahedron(),
         "double tetrahedron: 8 spheres, 18 contacts\nchi = 4   (valid packing)")

    # *** THE RESULT: the 5-chromatic packing ***
    from packchrom import exactchain
    Pc = exactchain.numeric_points()
    ax = fig.add_subplot(2, 5, 4, projection="3d")
    draw(ax, Pc, "NEW: 5-link double-tetrahedron chain\n21 spheres, 46 contacts, chi = 5\nVALID PACKING (min distance 1)",
         contact_colour="#2f855a")

    from packchrom.dgh47 import load as dgh_load
    txt = open("/home/user/external/se_body.txt", encoding="utf-8",
               errors="replace").read()
    order, P = dgh_load()
    D = core.dist_matrix(P)
    bad = [(i, j) for i in range(len(P)) for j in range(i + 1, len(P))
           if D[i, j] < 1.0 - 1e-9][:60]
    ax = fig.add_subplot(2, 5, 5, projection="3d")
    draw(ax, P, "de Grey-Haugstrup 47-vertex 6-chromatic\nunit-distance graph: 375 overlapping\npairs -> NOT a packing",
         contact_colour="#805ad5", bad=bad)

    # --- row 2: the chi = 5 candidates and why they fail ---------------
    Rp = np.load("/home/user/results/raiskii_pts.npy")
    D = core.dist_matrix(Rp)
    worst = int(np.argmin(D + np.eye(8) * 9))
    j = int(np.argmin(D[worst]))
    ax = fig.add_subplot(2, 5, 6, projection="3d")
    draw(ax, Rp, "Raiskii spindle (chi = 5): rigid realisation,\nvertices 1 and 3 are 0.098 apart\n-> NOT a packing",
         contact_colour="#b7791f", bad=[(worst, j)])

    # the Nechushtan graph: the 10-vertex 5-chromatic unit-distance graph
    from packchrom import nechushtan as NH
    npts = NH.exact_points()
    labels = sorted(npts)
    Pn = np.array([[float(x) for x in npts[l]] for l in labels])
    Dn = core.dist_matrix(Pn)
    badn = [(i, j) for i in range(len(Pn)) for j in range(i + 1, len(Pn))
            if Dn[i, j] < 1.0 - 1e-9]
    ax = fig.add_subplot(2, 5, 7, projection="3d")
    draw(ax, Pn, "Nechushtan graph (chi = 5): 26 exact contacts\nbut 7 pairs overlap (min 0.586)\n-> NOT a packing",
         contact_colour="#805ad5", bad=badn)

    # the corrected one-point tritetrahedral splice
    import json
    sp = json.load(open("/home/user/results/splice2.json"))
    Ps = np.array(sp["coordinates"], float)
    labs = sp["labels"]
    iw, jw = sp["worst_pair"]
    ax = fig.add_subplot(2, 5, 8, projection="3d")
    draw(ax, Ps, "one-point tritetrahedral splice (2 parameters):\nbest member still overlaps (0.599 < 1)\ncertified impossible -> NOT a packing",
         contact_colour="#805ad5",
         bad=[(labs.index(iw), labs.index(jw))])

    # the one-sided kissing number picture: 8 neighbours in an open hemisphere
    ax = fig.add_subplot(2, 5, 9, projection="3d")
    rng = np.random.default_rng(3)
    pts = []
    for i in range(8):
        v = rng.normal(size=3)
        v[2] = abs(v[2]) + 0.15
        v = v / np.linalg.norm(v)
        pts.append(v)
    P = np.vstack([[0.0, 0, 0], np.array(pts)])
    for (u, v) in edges_of(P):
        ax.plot([P[u, 0], P[v, 0]], [P[u, 1], P[v, 1]], [P[u, 2], P[v, 2]],
                color="#2b6cb0", lw=1.2, alpha=.85)
    ax.scatter(P[:, 0], P[:, 1], P[:, 2], s=55, c="#e53e3e", edgecolors="k", linewidths=.5)
    ax.set_title("8 neighbours in an open half space\n-> contact graph is 8-degenerate -> 9 colours",
                 fontsize=8.5)
    ax.set_axis_off()

    ax = fig.add_subplot(2, 5, 10)
    ax.axis("off")
    txt = ("What is established\n\n"
           "  5  <=  chi_unit(3)  <=  9\n\n"
           "lower bound  Maehara (2007)\n"
           "upper bound  Kertesz (1994): a lowest\n"
           "            sphere has <= 8 higher\n"
           "            neighbours, so the contact\n"
           "            graph is 8-degenerate\n\n"
           "the exact value is OPEN\n\n"
           "NEW HERE: an explicit 21-sphere packing\n"
           "whose contact graph has chi = 5\n"
           "(5-link double-tetrahedron chain,\n"
           " exact coordinates, 46 contacts)\n\n"
           "the classical chi = 5 and chi = 6\n"
           "unit-distance witnesses all overlap\n"
           "themselves -> not packings\n\n"
           "routes to chi = 6 closed by theorems:\n"
           "  A double apex     (common nbr = circle)\n"
           "  B palette at 5    (common nbr coplanar)\n"
           "  C K4 has no common neighbour\n"
           "  D tritetrahedral splice (certified)")
    ax.text(0.02, 0.98, txt, va="top", ha="left", fontsize=8.6, family="monospace",
            bbox=dict(boxstyle="round", fc="#f7fafc", ec="#a0aec0"))

    fig.suptitle("Colouring packings of congruent unit spheres in R^3", fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    out = "/home/user/results/constructions.png"
    fig.savefig(out, dpi=140)
    print("wrote", out)


if __name__ == "__main__":
    main()
