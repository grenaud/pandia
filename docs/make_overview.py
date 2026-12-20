"""Draw the README overview figure (docs/overview.svg and docs/overview.png).

python docs/make_overview.py
"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Polygon, Rectangle

INK = "#222222"
MUTED = "#6b6b6b"
BAR = "#d9d9d9"
GENE_A = "#2a6fbb"   # first marker gene
GENE_B = "#e07b28"   # second marker gene
W, H = 980, 300

fig = plt.figure(figsize=(W / 100, H / 100), dpi=100)
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W)
ax.set_ylim(H, 0)
ax.axis("off")
ax.add_patch(FancyBboxPatch((2, 2), W - 4, H - 4, boxstyle="round,pad=0,rounding_size=10",
                            facecolor="white", edgecolor="#e5e5e5", lw=1))


def text(x, y, s, size=10, color=INK, **kw):
    ax.text(x, y, s, fontsize=size, color=color, family="DejaVu Sans", **kw)


def title(x, num, s):
    text(x, 30, f"{num}", size=11, weight="bold", va="center")
    text(x + 16, 30, s, size=10.5, weight="bold", va="center")


def gene(x0, y, w, h, forward, color):
    """Gene drawn as an arrow-shaped box pointing in its reading direction."""
    tip = min(7, w / 2)
    if forward:
        pts = [(x0, y - h / 2), (x0 + w - tip, y - h / 2), (x0 + w, y), (x0 + w - tip, y + h / 2), (x0, y + h / 2)]
    else:
        pts = [(x0 + w, y - h / 2), (x0 + tip, y - h / 2), (x0, y), (x0 + tip, y + h / 2), (x0 + w, y + h / 2)]
    ax.add_patch(Polygon(pts, closed=True, facecolor=color, edgecolor="none"))


L = 170            # record length in px
GENES = [(8, 30, GENE_A), (78, 30, GENE_B)]   # (offset, width, color) on the reference frame
NAMES = "ABCDE"


def record(x, y, rot, forward, name):
    """A circular genome linearized at an arbitrary point (rot) on either strand."""
    ax.add_patch(Rectangle((x, y - 3), L, 6, facecolor=BAR, edgecolor="none"))
    for off, w, col in GENES:
        p = (off + rot) % L
        if not forward:
            p = (L - p - w) % L
        if p + w <= L:
            gene(x + p, y, w, 14, forward, col)
        else:                                   # feature wraps around the linearization point
            a = L - p                           # part before the end of the record
            if forward:                         # arrow tip is on the part after the wrap
                ax.add_patch(Rectangle((x + p, y - 7), a, 14, facecolor=col, edgecolor="none"))
                gene(x, y, w - a, 14, True, col)
            else:                               # arrow tip is on the part before the wrap
                gene(x + p, y, a, 14, False, col)
                ax.add_patch(Rectangle((x, y - 7), w - a, 14, facecolor=col, edgecolor="none"))
    text(x - 12, y, name, size=9.5, color=MUTED, ha="right", va="center")


def chevron(x, y=150):
    ax.add_patch(FancyArrowPatch((x, y), (x + 22, y), arrowstyle="-|>,head_length=6,head_width=4",
                                 color=MUTED, lw=1.6, mutation_scale=1))


ROWS = [80, 115, 150, 185, 220]

# 1  input
X1 = 40
title(20, 1, "Input")
inp = [(0, True), (95, False), (150, True), (120, False), (45, True)]
for y, (rot, fwd), n in zip(ROWS, inp, NAMES):
    record(X1, y, rot, fwd, n)
text(X1 + L / 2, 252, "circular genomes cut at arbitrary\npositions, on either strand",
     size=8, color=MUTED, ha="center", va="top", linespacing=1.3)

chevron(228)

# 2  k-mer tree
X2 = 270
title(X2 - 4, 2, "k-mer tree")
leaf_x = X2 + 120
ys = dict(zip("ABCDE", ROWS))


def hline(x0, x1, y):
    ax.plot([x0, x1], [y, y], color=INK, lw=1.6, solid_capstyle="round")


def vline(x, y0, y1):
    ax.plot([x, x], [y0, y1], color=INK, lw=1.6, solid_capstyle="round")


# ladderized NJ tree, midpoint rooted: ((A,B),(C,(D,E)))
nAB, nDE = X2 + 75, X2 + 90
nCDE = X2 + 50
root = X2 + 15
for n in "AB":
    hline(nAB, leaf_x, ys[n])
vline(nAB, ys["A"], ys["B"])
for n in "DE":
    hline(nDE, leaf_x, ys[n])
vline(nDE, ys["D"], ys["E"])
hline(nCDE, leaf_x, ys["C"])
yDE = (ys["D"] + ys["E"]) / 2
hline(nCDE, nDE, yDE)
vline(nCDE, ys["C"], yDE)
yAB = (ys["A"] + ys["B"]) / 2
yCDE = (ys["C"] + yDE) / 2
hline(root, nAB, yAB)
hline(root, nCDE, yCDE)
vline(root, yAB, yCDE)
ax.plot([root], [(yAB + yCDE) / 2], "o", color=INK, ms=5)
for i, n in enumerate(NAMES):
    text(leaf_x + 8, ys[n], f"{n}  {i + 1}", size=9.5, va="center")
text(X2 + 80, 252, "k-mers of both strands, NJ, midpoint\nroot, ladderized; 1–5 = insertion order",
     size=8, color=MUTED, ha="center", va="top", linespacing=1.3)

chevron(432)

# 3  progressive graph
X3 = 475
title(X3 - 4, 3, "Progressive graph")
gy = 150
nodes = [(X3 + 10, gy, 26), (X3 + 52, gy - 22, 20), (X3 + 52, gy + 22, 20), (X3 + 88, gy, 30),
         (X3 + 134, gy - 22, 18), (X3 + 134, gy + 22, 18), (X3 + 168, gy, 26)]
edges = [(0, 1), (0, 2), (1, 3), (2, 3), (3, 4), (3, 5), (4, 6), (5, 6)]


def node_mid(i, side):
    x, y, w = nodes[i]
    return (x + w, y) if side == "r" else (x, y)


for a, b in edges:
    (x0, y0), (x1, y1) = node_mid(a, "r"), node_mid(b, "l")
    ax.plot([x0, x1], [y0, y1], color=MUTED, lw=1.3, zorder=1)
for i, (x, y, w) in enumerate(nodes):
    ax.add_patch(FancyBboxPatch((x, y - 8), w, 16, boxstyle="round,pad=0,rounding_size=4",
                                facecolor="white", edgecolor=INK, lw=1.4, zorder=2))
# circular closure: last node back to the first
x_end = nodes[-1][0] + nodes[-1][2]
ax.add_patch(FancyArrowPatch((x_end, gy), (nodes[0][0], gy), connectionstyle="arc3,rad=0.55",
                             arrowstyle="-|>,head_length=5,head_width=3", color=MUTED, lw=1.2,
                             mutation_scale=1, zorder=1))
# common start projected through the graph
sx = nodes[0][0] + 4
ax.plot([sx, sx], [gy - 40, gy - 10], color=INK, lw=1.4, ls=(0, (2, 2)))
text(sx, gy - 46, "start", size=8.5, color=INK, ha="center")
text(X3 + 102, 75, "seed = genome 1", size=9, color=INK, ha="center")
text(X3 + 102, 225, "add 2, 3, 4, 5 in tree order", size=8.5, color=INK, ha="center")
text(X3 + 102, 252, "aligned with vg giraffe, added with\nvg augment; start projected to all",
     size=8, color=MUTED, ha="center", va="top", linespacing=1.3)

chevron(708)

# 4  output
X4 = 765
title(X4 - 22, 4, "Output")
for y, n in zip(ROWS, NAMES):
    record(X4, y, 0, True, n)
ax.plot([X4, X4], [62, 238], color=INK, lw=1.2, ls=(0, (2, 2)))
text(X4 + L / 2, 252, "one start, one strand:\nFASTA ready for MSA",
     size=8, color=MUTED, ha="center", va="top", linespacing=1.3)

out = os.path.dirname(os.path.abspath(__file__))
fig.savefig(os.path.join(out, "overview.svg"), metadata={"Date": None})
fig.savefig(os.path.join(out, "overview.png"), dpi=200)
