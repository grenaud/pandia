"""Figure 1 of the manuscript: overview of Pandia (variation-graph version).

python analysis/fig_overview.py [OUT.pdf]
python analysis/fig_overview.py docs/overview.svg     # the README figure

Writes a vector PDF (default: fig_overview.pdf in the current directory), or an SVG if OUT ends
in .svg, and a PNG preview next to it. Same size, fonts and colors as the overview figure of
version 1.0.0 (docs/make_overview.py at tag v1.0.0).
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Polygon, Rectangle

plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["svg.fonttype"] = "path"  # SVG text as outlines: the README figure must not depend on installed fonts
plt.rcParams["svg.hashsalt"] = "pandia"  # fixed SVG ids: the same figure gives the same file (with the same matplotlib version)

INK = "#222222"
MUTED = "#6b6b6b"
BAR = "#d9d9d9"
GENE_A = "#2a6fbb"   # first marker gene
GENE_B = "#e07b28"   # second marker gene
NEW = "#2e9e5b"      # bases added to the graph by the new genome
POA = "#2a6fbb"      # partial-order alignment between anchors (drawn transparent)
W, H = 980, 300

fig = plt.figure(figsize=(W / 100, H / 100), dpi=100)
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W)
ax.set_ylim(H, 0)
ax.axis("off")
ax.add_patch(FancyBboxPatch((2, 2), W - 4, H - 4, boxstyle="round,pad=0,rounding_size=10",
                            facecolor="white", edgecolor="#e5e5e5", lw=1, zorder=0))


def text(x, y, s, size=10, color=INK, **kw):
    ax.text(x, y, s, fontsize=size, color=color, family="DejaVu Sans", **kw)


def title(x, num, s):
    text(x, 30, f"{num}", size=11, weight="bold", va="center")
    text(x + 14, 30, s, size=10.5, weight="bold", va="center")


def foot(x, s):
    text(x, 252, s, size=8, color=MUTED, ha="center", va="top", linespacing=1.3)


def gene(x0, y, w, h, forward, color):
    """Gene drawn as an arrow-shaped box pointing in its reading direction."""
    tip = min(6, w / 2)
    if forward:
        pts = [(x0, y - h / 2), (x0 + w - tip, y - h / 2), (x0 + w, y), (x0 + w - tip, y + h / 2), (x0, y + h / 2)]
    else:
        pts = [(x0 + w, y - h / 2), (x0 + tip, y - h / 2), (x0, y), (x0 + tip, y + h / 2), (x0 + w, y + h / 2)]
    ax.add_patch(Polygon(pts, closed=True, facecolor=color, edgecolor="none"))


L = 120            # record length in px
GH = 12            # gene height
GENES = [(6, 22, GENE_A), (56, 22, GENE_B)]   # (offset, width, color) on the reference frame
NAMES = "ABCDE"


def record(x, y, rot, forward, name):
    """A circular genome linearized at an arbitrary point (rot) on either strand."""
    ax.add_patch(Rectangle((x, y - 3), L, 6, facecolor=BAR, edgecolor="none"))
    for off, w, col in GENES:
        p = (off + rot) % L
        if not forward:
            p = (L - p - w) % L
        if p + w <= L:
            gene(x + p, y, w, GH, forward, col)
        else:                                   # feature wraps around the linearization point
            a = L - p                           # part before the end of the record
            if forward:                         # arrow tip is on the part after the wrap
                ax.add_patch(Rectangle((x + p, y - GH / 2), a, GH, facecolor=col, edgecolor="none"))
                gene(x, y, w - a, GH, True, col)
            else:                               # arrow tip is on the part before the wrap
                gene(x + p, y, a, GH, False, col)
                ax.add_patch(Rectangle((x, y - GH / 2), w - a, GH, facecolor=col, edgecolor="none"))
    text(x - 9, y, name, size=9.5, color=MUTED, ha="right", va="center")


def chevron(x, y=150):
    ax.add_patch(FancyArrowPatch((x, y), (x + 20, y), arrowstyle="-|>,head_length=6,head_width=4",
                                 color=MUTED, lw=1.6, mutation_scale=1))


def node(x, y, w, h=14, face="white", edge=INK, lw=1.3, z=3):
    ax.add_patch(FancyBboxPatch((x, y - h / 2), w, h, boxstyle="round,pad=0,rounding_size=3",
                                facecolor=face, edgecolor=edge, lw=lw, zorder=z))


def link(x0, y0, x1, y1, color=MUTED, lw=1.2, z=1, ls="-"):
    ax.plot([x0, x1], [y0, y1], color=color, lw=lw, zorder=z, ls=ls, solid_capstyle="round")


ROWS = [80, 115, 150, 185, 220]

# ---------------------------------------------------------------- 1  input
X1 = 38
title(14, 1, "Input")
inp = [(0, True), (70, False), (108, True), (88, False), (33, True)]
for y, (rot, fwd), n in zip(ROWS, inp, NAMES):
    record(X1, y, rot, fwd, n)
foot(X1 + L / 2, "circular genomes cut at\narbitrary positions,\non either strand")

chevron(170)

# ---------------------------------------------------------------- 2  k-mer tree
X2 = 204
title(X2 - 4, 2, "k-mer tree")
leaf_x = X2 + 76
ys = dict(zip("ABCDE", ROWS))


def tline(x0, y0, x1, y1):
    ax.plot([x0, x1], [y0, y1], color=INK, lw=1.6, solid_capstyle="round")


# ladderized NJ tree, midpoint rooted: ((A,B),(C,(D,E)))
nAB, nDE = X2 + 46, X2 + 54
nCDE = X2 + 28
root = X2 + 8
for n in "AB":
    tline(nAB, ys[n], leaf_x, ys[n])
tline(nAB, ys["A"], nAB, ys["B"])
for n in "DE":
    tline(nDE, ys[n], leaf_x, ys[n])
tline(nDE, ys["D"], nDE, ys["E"])
tline(nCDE, ys["C"], leaf_x, ys["C"])
yDE = (ys["D"] + ys["E"]) / 2
tline(nCDE, yDE, nDE, yDE)
tline(nCDE, ys["C"], nCDE, yDE)
yAB = (ys["A"] + ys["B"]) / 2
yCDE = (ys["C"] + yDE) / 2
tline(root, yAB, nAB, yAB)
tline(root, yCDE, nCDE, yCDE)
tline(root, yAB, root, yCDE)
ax.plot([root], [(yAB + yCDE) / 2], "o", color=INK, ms=5)
for i, n in enumerate(NAMES):
    text(leaf_x + 6, ys[n], f"{n} {i + 1}", size=9.5, va="center")
foot(X2 + 50, "NJ tree of k-mer\ndistances; 1–5 =\nprogressive order")

chevron(320)

# ---------------------------------------------------------------- 3  alignment to the graph
X3 = 360
title(X3 - 6, 3, "Graph alignment")
gy = 106            # graph row
qy = 196            # new genome (4) below the graph
BR = 15             # bubble branch offset
# nodes (x, y, w) of the graph built from genomes 1-3; a bubble after n0 and a long node n3
n0 = (X3, gy, 30)
n1a = (X3 + 42, gy - BR, 18)
n1b = (X3 + 42, gy + BR, 18)
n2 = (X3 + 72, gy, 34)
n3 = (X3 + 118, gy, 26)
n4 = (X3 + 156, gy, 40)
nnew = (X3 + 118, gy + 2 * BR + 2, 26)      # base added by genome 4 (substitution in n3)


def r(nd):
    return nd[0] + nd[2], nd[1]


def l(nd):
    return nd[0], nd[1]


for a, b in [(n0, n1a), (n0, n1b), (n1a, n2), (n1b, n2), (n2, n3), (n3, n4)]:
    link(*r(a), *l(b))
for a, b in [(n2, nnew), (nnew, n4)]:
    link(*r(a), *l(b), color=NEW, lw=1.4, z=2)
for nd in (n0, n1a, n1b, n2, n3, n4):
    node(*nd)
node(*nnew, face=NEW, edge=NEW)
# closing edge: last node back to the first, above the graph
ax.add_patch(FancyArrowPatch((n4[0] + n4[2], gy - 4), (n0[0], gy - 4), connectionstyle="arc3,rad=0.42",
                             arrowstyle="-|>,head_length=5,head_width=3", color=MUTED, lw=1.1,
                             mutation_scale=1, zorder=1))
# genome 4: bar with anchor runs (black) tied to graph bases, POA between them
QX0, QX1 = X3, n4[0] + n4[2]
ax.add_patch(Rectangle((QX0, qy - 3), QX1 - QX0, 6, facecolor=BAR, edgecolor="none", zorder=2))
text(QX0 - 9, qy, "4", size=9.5, color=MUTED, ha="right", va="center")
anchors = [(n0[0] + 6, n0[0] + 24), (n2[0] + 6, n2[0] + 28), (n4[0] + 6, n4[0] + 34)]
for (a0, a1) in anchors:
    ax.add_patch(Rectangle((a0, qy - 4), a1 - a0, 8, facecolor=INK, edgecolor="none", zorder=4))
    for x in (a0 + 3, (a0 + a1) / 2, a1 - 3):
        link(x, qy - 4, x, gy + 7, color=MUTED, lw=0.6, z=1.5)
# POA pieces: query stretch between anchors against every branch between the anchor nodes
for (a, b), (top, bot) in [((anchors[0][1], anchors[1][0]), (gy - BR - 7, gy + BR + 7)),
                           ((anchors[1][1], anchors[2][0]), (gy - 7, nnew[1] + 7))]:
    pts = [(a, qy - 4), (b, qy - 4), (b, bot), (a, bot)]
    ax.add_patch(Polygon(pts, closed=True, facecolor=POA, edgecolor="none", alpha=0.16, zorder=0.5))
    ax.add_patch(Rectangle((a, top), b - a, bot - top, facecolor=POA, edgecolor="none", alpha=0.16, zorder=0.5))
text((anchors[0][1] + anchors[1][0]) / 2, qy - 16, "POA", size=8.5, color=INK, ha="center", va="center")
text((anchors[1][1] + anchors[2][0]) / 2, qy - 16, "POA", size=8.5, color=INK, ha="center", va="center")
text((anchors[1][0] + anchors[1][1]) / 2, qy + 17, "anchors", size=8.5, color=INK, ha="center", va="center")
text(nnew[0] + nnew[2] / 2, nnew[1] + 15, "new", size=8.5, color=NEW, ha="center", va="center")
text(X3 - 9, gy, "1–3", size=9.5, color=MUTED, ha="right", va="center")
foot(X3 + 98, "genome aligned to the graph\nbetween anchors, then\nadded as a new path")

chevron(572)

# ---------------------------------------------------------------- 4  start on the paths
X4 = 628
title(X4 - 14, 4, "Start")
# compacted graph: node columns (x, w); each genome is a row of the nodes its path visits.
cols = [(X4, 20), (X4 + 26, 16), (X4 + 48, 30), (X4 + 84, 18), (X4 + 108, 28), (X4 + 142, 16)]
# per row: node face per column (None = node not visited: deletion)
W_, G_, N_ = "white", BAR, NEW
paths = [
    [W_, W_, W_, W_, W_, W_],     # 1 (seed)
    [W_, G_, W_, W_, W_, W_],     # 2
    [W_, G_, W_, W_, W_, None],   # 3
    [W_, W_, W_, N_, W_, W_],     # 4
    [W_, G_, W_, W_, W_, G_],     # 5
]
for y, faces, n in zip(ROWS, paths, "12345"):
    prev = None
    for (x, w), f in zip(cols, faces):
        if f is None:
            continue
        if prev is not None:
            link(prev, y, x, y, lw=1.1)
        node(x, y, w, h=12, face=f, edge=NEW if f == N_ else INK, lw=1.1)
        prev = x + w
    text(X4 - 9, y, n, size=9.5, color=MUTED, ha="right", va="center")
text(X4 - 9, ROWS[0] - 15, "seed", size=8, color=INK, ha="right", va="center")
# start: position 0 of the seed (in a node not shared by all paths, nearer to the next node than
# to the previous one), snapped to the nearest node shared by all, then projected onto every path
s0 = cols[1][0] + 11
sx = cols[2][0] + 4
ax.plot([s0], [ROWS[0] - 9], marker="v", color=INK, ms=5, zorder=5)
ax.add_patch(FancyArrowPatch((s0, ROWS[0] - 16), (sx, ROWS[0] - 16), arrowstyle="-|>,head_length=4,head_width=2.5",
                             color=INK, lw=1.0, mutation_scale=1, zorder=5))
ax.plot([sx, sx], [ROWS[0] - 24, ROWS[-1] + 12], color=INK, lw=1.4, ls=(0, (2, 2)), zorder=6)
text(sx + 4, ROWS[0] - 26, "start", size=8.5, color=INK, ha="left", va="center")
foot(X4 + 79, "start moved to a node shared\nby all paths and projected\nonto every path")

chevron(800)

# ---------------------------------------------------------------- 5  output
X5 = 846
title(X5 - 20, 5, "Output")
for y, n in zip(ROWS, NAMES):
    record(X5, y, 0, True, n)
ax.plot([X5, X5], [62, 238], color=INK, lw=1.2, ls=(0, (2, 2)))
foot(X5 + L / 2, "one start, one strand:\nFASTA ready for MSA")

out = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else "fig_overview.pdf")
# no time stamps, so that the files only change when the figure does
svg = os.path.splitext(out)[1].lower() == ".svg"
fig.savefig(out, metadata={"Date": None} if svg else {"CreationDate": None, "ModDate": None})
fig.savefig(os.path.splitext(out)[0] + ".png", dpi=200)
