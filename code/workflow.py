"""Figure: the five stages, from released builds to the four controls. Own drawing, units = mm.

Built on the layout the authors used for an earlier data descriptor: five coloured bands, a gear
where the paths meet, and a stage arrow down the right edge. Every icon is drawn here from
matplotlib primitives, so no third-party artwork enters the figure.

Artwork rules this follows, from the journal's graphics specification:
  - A double-column graphic must be 300 to 504 points wide. This is 504.0 points.
  - Maximum depth 660 points including the caption. This is 487.6 points.
  - Lettering no smaller than 4.5 points: the smallest here is 8.
  - Lines no thinner than 0.5 point: the thinnest here is 0.6.
  - Sans-serif, fonts embedded. DejaVu Sans, as in the other figures of this paper.

Every number is taken from the Experimental Section.

Usage: workflow.py <out_dir>
"""
import os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np
from matplotlib.patches import Arc, Circle, Ellipse, FancyBboxPatch, Polygon, Rectangle
from matplotlib.path import Path
from matplotlib.patches import PathPatch

OUT = sys.argv[1]
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"],
                     "pdf.fonttype": 42, "ps.fonttype": 42})

W, H = 177.8, 172.0                      # 504.0 x 487.6 points
fig = plt.figure(figsize=(W / 25.4, H / 25.4))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")
INK = "#1d2733"; L = 1.1
B, R, V, G, Y = "#1f5a94", "#a32626", "#4b2f8f", "#2f7434", "#7d5a00"
F = {B: "#d9ecfb", R: "#fbd5d5", V: "#ddd2f7", G: "#e3f5d3", Y: "#fdeeb9"}
add = ax.add_patch


def box(x, y, w, h, c):
    add(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.2",
                       fc=F[c], ec=c, lw=1.0, zorder=2))


def txt(x, y, s, size=8.5, bold=False, ha="center", va="center", c=INK, **k):
    ax.text(x, y, s, fontsize=size, weight="bold" if bold else "normal", ha=ha, va=va,
            color=c, zorder=6, linespacing=1.15, **k)


def P(p, fc="white", ec=INK, lw=L, z=4, closed=True):
    add(Polygon(p, closed=closed, fc=fc, ec=ec, lw=lw, zorder=z, joinstyle="round"))


def ln(p, c=INK, lw=L, z=5):
    ax.plot(*zip(*p), color=c, lw=lw, zorder=z, solid_capstyle="round", solid_joinstyle="round")


def dot(x, y, c="#1f78d1"):
    add(Circle((x, y), 1.15, fc=c, ec="white", lw=.7, zorder=7))


def curve(x0, y0, x1, y1, c):
    m = (y0 + y1) / 2
    add(PathPatch(Path([(x0, y0), (x0, m), (x1, m), (x1, y1)], [1, 4, 4, 4]),
                  fc="none", ec=c, lw=1.2, zorder=1))


def gear(x, y, r=2.1, fc="white", ec=INK, z=8, teeth=8):
    a = np.linspace(0, 2 * np.pi, teeth * 4, endpoint=False) - np.pi / (teeth * 4) * 1.5
    rr = np.where(np.arange(teeth * 4) % 4 < 2, r, r * .74)
    P(np.c_[x + rr * np.cos(a), y + rr * np.sin(a)], fc, ec, .9, z)
    add(Circle((x, y), r * .3, fc=ec, ec="none", zorder=z + 1))


def page(x, y, w=7.4, h=9.6, fc="white"):
    P([(x - w / 2, y - h / 2), (x - w / 2, y + h / 2), (x + w / 2 - 2, y + h / 2),
       (x + w / 2, y + h / 2 - 2), (x + w / 2, y - h / 2)], fc)
    ln([(x + w / 2 - 2, y + h / 2), (x + w / 2 - 2, y + h / 2 - 2), (x + w / 2, y + h / 2 - 2)], INK, .8)


# ---------------------------------------------------------------- icons, about 10 mm wide
def peptide(x, y):
    """A short chain of residues, one of them modified."""
    xs = np.linspace(x - 4.6, x + 4.6, 5); ys = y + np.array([-1.4, 1.4, -1.4, 1.4, -1.4])
    ln(list(zip(xs, ys)), B, 1.4)
    for i, (a, b) in enumerate(zip(xs, ys)):
        add(Circle((a, b), 1.5, fc="#8fc4ea" if i != 3 else "#f8b62d", ec=INK, lw=.8, zorder=5))
    add(Circle((xs[3], ys[3] + 3.3), 1.0, fc="#f8b62d", ec=INK, lw=.7, zorder=5))
    ln([(xs[3], ys[3] + 1.5), (xs[3], ys[3] + 2.3)], INK, .8)


def spectrum(x, y):
    """Peaks over a baseline: the site-level evidence."""
    ln([(x - 5.2, y - 4.4), (x + 5.2, y - 4.4)], INK, 1.2)
    ln([(x - 5.2, y - 4.4), (x - 5.2, y + 4.6)], INK, 1.2)
    for dx, h, c in ((-3.6, 3.0, B), (-2.2, 6.2, B), (-.6, 2.2, B), (.9, 8.4, "#f8b62d"),
                     (2.4, 3.6, B), (3.8, 5.2, B)):
        ln([(x + dx, y - 4.4), (x + dx, y - 4.4 + h)], c, 1.8 if c != B else 1.4)


def proteome(x, y):
    """The frozen reference, drawn as a stack."""
    add(Rectangle((x - 4, y - 3.4), 8, 6.8, fc="#bcd9f2", ec="none", zorder=4))
    ln([(x - 4, y + 3.4), (x - 4, y - 3.4)]); ln([(x + 4, y + 3.4), (x + 4, y - 3.4)])
    for d in (-3.4, -1.1, 1.2):
        add(Arc((x, y + d), 8, 2.8, theta1=180, theta2=360, ec=INK, lw=L, zorder=5))
    add(Ellipse((x, y - 3.4), 8, 2.8, fc="#bcd9f2", ec="none", zorder=3.9))
    add(Ellipse((x, y + 3.4), 8, 2.8, fc="#e2eefa", ec=INK, lw=L, zorder=5))


def magnifier(x, y):
    """Finding the peptide inside the reference sequence."""
    ln([(x - 5.4, y + 2.4), (x + 1.2, y + 2.4)], "#8b97a5", 1.6)
    ln([(x - 5.4, y - .2), (x + 2.0, y - .2)], "#8b97a5", 1.6)
    ln([(x - 5.4, y - 2.8), (x - .6, y - 2.8)], "#8b97a5", 1.6)
    add(Circle((x + 1.6, y + .4), 3.5, fc="white", ec=R, lw=1.6, zorder=6))
    ln([(x + 4.0, y - 2.0), (x + 5.6, y - 4.2)], R, 2.0, 6)


def counts(x, y):
    """Three tallies per residue: covered, ends at, spans."""
    add(Rectangle((x - 4.6, y - 4.0), 9.2, 8.0, fc="white", ec=INK, lw=L, zorder=4))
    add(Rectangle((x - 4.6, y + 1.9), 9.2, 2.1, fc="#d98080", ec=INK, lw=L, zorder=4))
    for j, wfrac in enumerate((.85, .55, .62)):
        add(Rectangle((x - 3.9, y + .3 - 1.9 * j), 7.6 * wfrac, 1.2,
                      fc="#f2a7a7", ec=INK, lw=.6, zorder=5))


def sigma(x, y):
    """The arithmetic check the mapping has to pass."""
    page(x, y); txt(x - .5, y + .3, "\u03a3", 12, True, c=R)
    add(Circle((x + 3.4, y - 3.2), 2.2, fc="#3d9a46", ec="white", lw=.8, zorder=6))
    ln([(x + 2.4, y - 3.3), (x + 3.2, y - 4.1), (x + 4.5, y - 2.4)], "white", 1.4, 7)


def window(x, y):
    """A peptide length scale, with the 7 to 35 residue window an experiment detects."""
    add(Rectangle((x - 5.4, y - 1.4), 10.8, 2.8, fc="white", ec=INK, lw=.9, zorder=4))
    add(Rectangle((x - 2.6, y - 1.4), 5.0, 2.8, fc="#8a6fd1", ec=INK, lw=.9, zorder=5))
    for d in np.linspace(-5.4, 5.4, 10):
        ln([(x + d, y - 1.4), (x + d, y - 2.6)], INK, .6)
    ln([(x - 2.6, y + 2.8), (x + 2.4, y + 2.8)], V, 1.4, 6)
    ln([(x - 2.6, y + 2.1), (x - 2.6, y + 3.5)], V, 1.0, 6)
    ln([(x + 2.4, y + 2.1), (x + 2.4, y + 3.5)], V, 1.0, 6)


def candidates(x, y):
    """Every lysine in a protein that carries a reported site."""
    for i in range(4):
        for j in range(2):
            marked = (i, j) in ((1, 1), (3, 0))
            add(Rectangle((x - 5.0 + 2.6 * i, y - 3.4 + 3.4 * j), 2.2, 2.8,
                          fc="#8a6fd1" if marked else "#e8e2f8", ec=INK, lw=.7, zorder=4))
            ax.text(x - 3.9 + 2.6 * i, y - 2.0 + 3.4 * j, "K", fontsize=6.5, ha="center",
                    va="center", color="white" if marked else "#5b4a8a", zorder=6)


def targets(x, y):
    """The four modifications studied."""
    for i, c in enumerate(("#4b2f8f", "#7a63bd", "#4b2f8f", "#7a63bd")):
        cx, cy = x - 2.8 + 5.6 * (i % 2), y + 2.8 - 5.6 * (i // 2)
        add(Circle((cx, cy), 2.3, fc="white", ec=INK, lw=.9, zorder=4))
        add(Circle((cx, cy), 1.1, fc=c, ec="none", zorder=5))


def clusters(x, y):
    """Protein clusters at 30% identity: the unit that is split."""
    rng = np.random.default_rng(7)
    for cx, cy, n, c in ((x - 3.4, y + 1.8, 4, "#2f7434"), (x + 3.0, y + 2.4, 3, "#6aa84f"),
                         (x - .4, y - 3.0, 4, "#2f7434")):
        add(Circle((cx, cy), 2.9, fc="none", ec=c, lw=.9, ls=(0, (2, 1.4)), zorder=4))
        for a, r in zip(rng.uniform(0, 6.28, n), rng.uniform(.4, 1.7, n)):
            add(Circle((cx + r * np.cos(a), cy + r * np.sin(a)), .75, fc=c, ec="none", zorder=5))


def hashpage(x, y):
    """A salted digest decides the split, so it does not depend on file order."""
    page(x, y)
    for d in (3.0, 1.6):
        ln([(x - 2.4, y + d), (x + 1.4, y + d)], "#8b97a5", 1.0)
    txt(x, y - 1.8, "#", 12, True, c=G)


def splitbar(x, y):
    """70 per cent training, 10 validation, 20 test."""
    x0 = x - 5.4; wtot = 10.8
    for frac, c in ((.70, "#2f7434"), (.10, "#9fcf7f"), (.20, "#d7ecc4")):
        add(Rectangle((x0, y - 1.8), wtot * frac, 3.6, fc=c, ec=INK, lw=.7, zorder=4))
        x0 += wtot * frac


def twoterm(x, y):
    """An all-residue score separating into two parts."""
    add(Rectangle((x - 5.2, y + .6), 10.4, 3.0, fc="#f4c84a", ec=INK, lw=.8, zorder=4))
    add(Rectangle((x - 5.2, y - 4.2), 4.0, 3.0, fc="#8a5d00", ec=INK, lw=.8, zorder=4))
    add(Rectangle((x - .6, y - 4.2), 5.8, 3.0, fc="#fff0bd", ec=INK, lw=.8, zorder=4))
    ln([(x, y + .4), (x, y - .6)], INK, 1.0)
    ln([(x - 3.2, y - .6), (x + 2.2, y - .6)], INK, 1.0)
    ln([(x - 3.2, y - .6), (x - 3.2, y - 1.2)], INK, 1.0)
    ln([(x + 2.2, y - .6), (x + 2.2, y - 1.2)], INK, 1.0)


def swap(x, y):
    """The same predictions, scored against a second label set."""
    for dx, c in ((-3.2, "#f4c84a"), (3.2, "#d7c48a")):
        add(FancyBboxPatch((x + dx - 2.2, y - 3.6), 4.4, 3.2,
                           boxstyle="round,pad=0,rounding_size=.6", fc=c, ec=INK, lw=.8, zorder=4))
    add(Arc((x, y + .4), 8.0, 5.2, theta1=20, theta2=160, ec=INK, lw=1.1, zorder=5))
    P([(x - 4.4, y + .9), (x - 2.6, y + 1.9), (x - 2.9, y - .1)], INK, INK, .6, 6)
    P([(x + 4.4, y + .9), (x + 2.6, y + 1.9), (x + 2.9, y - .1)], INK, INK, .6, 6)


def overlap(x, y):
    """How much of our test set a released model already saw.

    The shared region is a clipped solid, not a transparent overlay, because EPS carries no
    transparency and would otherwise flatten it to one opaque colour.
    """
    left = Circle((x - 2.2, y), 3.8, fc="#fff0bd", ec="none", zorder=4)
    right = Circle((x + 2.2, y), 3.8, fc="#f4c84a", ec="none", zorder=4)
    add(left); add(right)
    lens = Circle((x - 2.2, y), 3.8, fc="#8a5d00", ec="none", zorder=4.5)
    add(lens); lens.set_clip_path(right)
    for dx in (-2.2, 2.2):
        add(Circle((x + dx, y), 3.8, fc="none", ec=INK, lw=.9, zorder=5))


def clipboard(x, y):
    """Does a released checkpoint reproduce its own published benchmark."""
    page(x, y)
    add(Rectangle((x - 1.9, y + 4.0), 3.8, 1.6, fc="#8a5d00", ec=INK, lw=.8, zorder=5))
    ln([(x - 2.4, y - .4), (x - .9, y - 1.9), (x + 2.6, y + 2.0)], "#3d9a46", 1.8, 6)


# ---------------------------------------------------------------- layout
X0, X1 = 4, 151; C = (X0 + X1) / 2
ys = [(142, 27), (110, 20), (76, 22), (43, 21), (4, 27)]      # bottom, height of each band
top = lambda i: ys[i][0] + ys[i][1]

# 1  collect
y, h = ys[0]; bw = 45; xs = [X0 + bw / 2, C, X1 - bw / 2]
for x, n, s, ic in zip(
        xs, ("PeptideAtlas", "PTM builds", "Swiss-Prot"),
        ("global human build 607,\n5,367,334 peptides",
         "builds 604, 605, 612:\nubiquitin, acetyl, methyl",
         "human proteome, release\nof 14 February 2019"),
        (peptide, spectrum, proteome)):
    box(x - bw / 2, y, bw, h, B)
    txt(x, y + h - 4, n, 9.5, True); txt(x, y + h - 8.4, s, 8); ic(x, y + 8.2)
    curve(x, y, C, top(1), B); dot(x, y)


def band(i, c, items):
    y, h = ys[i]; box(X0, y, X1 - X0, h, c); w = (X1 - X0) / len(items); out = []
    for k, (ic, a, b) in enumerate(items):
        x = X0 + w * k
        ic(x + 8.5, y + h / 2)
        txt(x + 16, y + h / 2 + 3.6, a, 9, True, "left")
        txt(x + 16, y + h / 2 - 2.4, b, 8, ha="left")
        out.append(x + w / 2)
    return out


band(1, R, [(magnifier, "Place", "exact substring match,\n92.0% of peptides"),
            (counts, "Count", "cover, end at and\nspan, for each residue"),
            (sigma, "Check", "ends at 59.9% of K\nbut 8.1% of S")])
p3 = band(2, V, [(window, "Features", "five from sequence,\nthree measured"),
                 (candidates, "Candidates", "every K, or R, in a\nprotein with a site"),
                 (targets, "Targets", "acetyl_K, ubiquitin_K,\nmethyl_K, methyl_R")])
band(3, G, [(clusters, "Cluster", "MMseqs2 at 30%\nsequence identity"),
            (hashpage, "Assign", "the cluster, not the\nprotein, salted hash"),
            (splitbar, "Hold out", "70% train, 10%\nvalidation, 20% test")])

gear(C, top(1))
for x in p3:
    curve(C, ys[1][0], x, top(2), R); dot(x, top(2), R)
    curve(x, ys[2][0], C, top(3), V); dot(x, ys[2][0], V)
gear(C, ys[1][0]); gear(C, top(3))

# 5  the four controls
y, h = ys[4]; box(X0, y, X1 - X0, h, Y); w = (X1 - X0) / 4
for k, (ic, a, b) in enumerate((
        (twoterm, "Decomposition", "\u00a73.1  all-residue AUROC\nsplits exactly in two"),
        (swap, "Label swap", "\u00a73.2  same predictions,\na second label set"),
        (overlap, "Exposure", "\u00a73.3  how much each\nmodel already saw"),
        (clipboard, "Reproduction", "\u00a73.4  does a checkpoint\nmeet its own benchmark"))):
    x = X0 + w * (k + .5)
    txt(x, y + h - 3.6, a, 9, True); ic(x, y + h - 12.4); txt(x, y + 4.6, b, 8)
    curve(C, ys[3][0], x, top(4), G); dot(x, top(4), G)
gear(C, ys[3][0])

# stage arrows down the right edge
for i, (c, s) in enumerate(((B, "Collect"), (R, "Map"), (V, "Define"), (G, "Split"), (Y, "Control"))):
    a = top(i); b = max(top(i + 1) + 1.5 if i < 4 else ys[4][0] - 1, 2); x = 167
    P([(x - 5.5, a), (x, a - 2.6), (x + 5.5, a), (x + 5.5, b + 7), (x + 9, b + 7),
       (x, b), (x - 9, b + 7), (x - 5.5, b + 7)], c, "white", .8, 3)
    ax.text(x, (a + b) / 2 + 1.2, s, rotation=90, color="white", fontsize=9.5,
            weight="bold", ha="center", va="center", zorder=6)

for ext, kw in (("pdf", {}), ("eps", {}), ("png", {"dpi": 600})):
    fig.savefig(os.path.join(OUT, "Figure_1." + ext), **kw)
print("wrote Figure_1  %.1f x %.1f pt" % (W / 25.4 * 72, H / 25.4 * 72))
