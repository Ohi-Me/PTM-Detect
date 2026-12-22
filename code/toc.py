"""Table-of-contents / abstract graphic for the Journal of Proteome Research.

The journal's specification for this graphic is narrow, and every point of it is met here:
  - It must fit an area no larger than 3.25 by 1.75 inches, submitted at the size it will be used.
    The saved page is exactly that, with the drawing centred in it.
  - A sans-serif face such as Helvetica, preferably 8 pt and never below 6 pt. DejaVu Sans is used
    and nothing here is smaller than 6 pt.
  - The file must be TIFF at 300 dpi for colour, or EPS in RGB with fonts embedded. Both are
    written, alongside a PDF and a PNG for drafting and for the manuscript file itself.
  - The graphic should not repeat a figure from the paper. This one is drawn only from the three
    head-mean AUROC values and shows no per-head detail, so it duplicates no figure.

Usage: toc.py [audit_dir] [out_dir]
"""
import sys, os, json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox

AUD = sys.argv[1] if len(sys.argv) > 1 else 'results/audit'
OUT = sys.argv[2] if len(sys.argv) > 2 else 'results/figures'
os.makedirs(OUT, exist_ok=True)

TARGET_W, TARGET_H = 3.25, 1.75          # inches, the largest area the journal allows

plt.rcParams.update({
    'font.family': 'sans-serif', 'font.sans-serif': ['DejaVu Sans'], 'font.size': 7,
    'pdf.fonttype': 42, 'ps.fonttype': 42,
    'axes.spines.top': False, 'axes.spines.right': False,
})

NAVY, RED, GREY = '#1f3b57', '#c0392b', '#7f8c8d'

fig, ax = plt.subplots(figsize=(TARGET_W, TARGET_H))

# Means over the seven residue-specific heads, read from decomp_summary.py's output so the
# graphic can never disagree with the paper.
_S = json.load(open(os.path.join(AUD, 'decomp_summary.json')))['summary']
reported, null_, mod = _S['mean_reported_auroc_all'], _S['mean_null_auroc_all'], _S['mean_auroc_mod']
bars = [('Reported\n(all residues)', reported, NAVY),
        ('Amino-acid\nletter only', null_, RED),
        ('Modifiable\nresidues only', mod, '#8fa9c4')]

for i, (lab, v, c) in enumerate(bars):
    ax.bar(i, v, width=0.6, color=c)
    ax.text(i, v - 0.012, f'{v:.3f}', ha='center', va='top', fontsize=7,
            color=('white' if i < 2 else '#1f3b57'), fontweight='bold')

ax.set_xticks(range(3))
ax.set_xticklabels([b[0] for b in bars], fontsize=6.5)
ax.set_ylim(0.5, 1.085)
ax.set_yticks([0.5, 0.75, 1.0])
ax.set_ylabel('AUROC', fontsize=7)
ax.axhline(0.5, ls=':', lw=0.8, color=GREY)

ax.annotate('', xy=(1, 1.010), xytext=(0, 1.010),
            arrowprops=dict(arrowstyle='<->', color=RED, lw=0.9))
# The above-chance margin, not the raw ratio: (null - 0.5) / (reported - 0.5).
_share = (null_ - 0.5) / (reported - 0.5) * 100
ax.text(0.5, 1.020, f'{_share:.0f}% of the above-chance margin, no biology',
        ha='center', va='bottom', fontsize=6.0, color=RED)

ax.set_title('What does a PTM benchmark measure?', fontsize=7.5, pad=4)
ax.tick_params(labelsize=6.5, length=2)

# Fit the drawing inside the allowed area, then pad out to exactly that area, so the file is
# submitted at the size it will be used and nothing is clipped or rescaled later.
pad = 0.02
fig.canvas.draw()
bb = fig.get_tightbbox(fig.canvas.get_renderer())
s = min((TARGET_W - 2 * pad) / bb.width, (TARGET_H - 2 * pad) / bb.height, 1.0)
if s < 1.0:
    w, h = fig.get_size_inches()
    fig.set_size_inches(w * s, h * s)
    fig.canvas.draw()
    bb = fig.get_tightbbox(fig.canvas.get_renderer())
dx, dy = (TARGET_W - bb.width) / 2.0, (TARGET_H - bb.height) / 2.0
box = Bbox.from_extents(bb.x0 - dx, bb.y0 - dy, bb.x1 + dx, bb.y1 + dy)

base = os.path.join(OUT, 'TOC_graphic')
fig.savefig(base + '.pdf', bbox_inches=box)
fig.savefig(base + '.png', dpi=600, bbox_inches=box)
fig.savefig(base + '.eps', bbox_inches=box)          # EPS, RGB, fonts embedded as TrueType
fig.savefig(base + '.tif', dpi=300, bbox_inches=box, pil_kwargs={'compression': 'tiff_lzw'})
print('wrote TOC_graphic at %.3f x %.3f in (%.1f x %.1f pt)'
      % (box.width, box.height, box.width * 72, box.height * 72))
