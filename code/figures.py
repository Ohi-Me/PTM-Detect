"""Manuscript figures for the Journal of Proteome Research, as vector PDF.

Artwork rules this script follows, taken from the journal's own graphics specification:
  - A double-column graphic must be between 300 and 504 points wide, that is between 4.167 and
    7 inches. Every figure here is written at exactly 504 points, the maximum, so that none is
    rescaled on the way into the page and the type keeps the size set below.
  - The maximum depth is 660 points (9.167 inches) including the caption. All figures here are far
    below that.
  - Lettering must be no smaller than 4.5 points in the final printed format, and lines no thinner
    than 0.5 point. The smallest type used here is 6.3 points and the thinnest rule 0.5 point.
  - A sans-serif face is asked for. DejaVu Sans is used throughout and embedded as TrueType.
  - Vector drawings may be supplied as EPS or PDF with fonts embedded, which avoids the raster
    resolution minimums entirely. Each figure is written as PDF, and as a 600 dpi PNG for drafting.
  - Each figure is a SEPARATE file named Figure_2 ... Figure_5 (Figure_1 is drawn by workflow.py), with no subpanels.
  - Colours stay distinguishable in greyscale and under common colour-vision deficiencies.

Usage: figures.py <audit_dir> <out_dir>
"""
import sys, os, json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
import numpy as np

AUD, OUT = sys.argv[1:3]
os.makedirs(OUT, exist_ok=True)

MM = 1 / 25.4
FULL = 504 / 72.0        # 504 pt, the widest a double-column graphic may be
plt.rcParams.update({
    'font.size': 8, 'axes.labelsize': 8, 'axes.titlesize': 9,
    'xtick.labelsize': 7.5, 'ytick.labelsize': 7.5, 'legend.fontsize': 7.5,
    'font.family': 'sans-serif', 'font.sans-serif': ['DejaVu Sans'],
    'axes.spines.top': False, 'axes.spines.right': False,
    'pdf.fonttype': 42, 'ps.fonttype': 42,      # embed fonts as TrueType, not Type 3
})
# greyscale-safe, CVD-safe
C_REPORTED = '#1b3a5c'   # dark navy
C_NULL     = '#d1495b'   # red
C_MOD      = '#8aa6c1'   # light blue
C_OURS     = '#1b3a5c'
C_THEIRS   = '#e8a33d'   # amber
GREY       = '#6e6e6e'


def save(fig, name, target_w=FULL, max_h=660 / 72.0, pad=0.02):
    """Write the figure at exactly `target_w` inches wide.

    Cropping to the drawn content and then setting an exact width are done in one step. The tight
    bounding box of everything drawn is measured first; if the content is wider than the target the
    whole figure is scaled down until it fits, which moves the drawing closer together but leaves
    every type size in points untouched. The box is then widened symmetrically to the target, so the
    saved page is exactly the requested width with the drawing centred and nothing clipped.
    """
    fig.canvas.draw()
    bb = fig.get_tightbbox(fig.canvas.get_renderer())
    if bb.width > target_w or bb.height + 2 * pad > max_h:
        s = min(target_w / bb.width, (max_h - 2 * pad) / bb.height)
        w, h = fig.get_size_inches()
        fig.set_size_inches(w * s, h * s)
        fig.canvas.draw()
        bb = fig.get_tightbbox(fig.canvas.get_renderer())
    dx = (target_w - bb.width) / 2.0
    box = Bbox.from_extents(bb.x0 - dx, bb.y0 - pad, bb.x1 + dx, bb.y1 + pad)
    p = os.path.join(OUT, name + '.pdf')
    fig.savefig(p, bbox_inches=box)
    fig.savefig(os.path.join(OUT, name + '.eps'), bbox_inches=box)   # vector, fonts embedded
    fig.savefig(os.path.join(OUT, name + '.png'), dpi=600, bbox_inches=box)
    plt.close(fig)
    print('wrote %s  %.1f x %.1f pt' % (p, box.width * 72, box.height * 72), flush=True)


# ---------------------------------------------------------------- Figure 1
g1 = json.load(open(os.path.join(AUD, 'gate1_protocol.json')))
rows = [(k, v) for k, v in g1['per_ptm'].items() if 'auroc_modifiable' in v]
rows.sort(key=lambda kv: kv[1]['inflation'], reverse=True)
names = [k.replace(' Glycosylation', ' glyc.').replace('-linked', '-link.') for k, _ in rows]
rep = np.array([v['auroc_all'] for _, v in rows])
nul = np.array([v['null_auroc_all'] for _, v in rows])
mod = np.array([v['auroc_modifiable'] for _, v in rows])
wv = np.array([v['w_modifiable_negatives'] for _, v in rows])

fig, ax = plt.subplots(figsize=(FULL, 78 * MM))
x = np.arange(len(rows)); w = 0.27
ax.bar(x - w, rep, w, label='Reported (all residues)', color=C_REPORTED)
ax.bar(x, nul, w, label='Residue-identity null (no biology)', color=C_NULL)
ax.bar(x + w, mod, w, label='Modifiable residues only', color=C_MOD)
# The axis floor is 0.5, so the baseline of every bar is chance itself and the
# height of a bar is the margin a reader should actually judge.
for i, (r, m) in enumerate(zip(rep, mod)):
    ax.annotate('', xy=(i + w, m), xytext=(i - w, r),
                arrowprops=dict(arrowstyle='-', lw=0.5, color=GREY, ls='--'))
    ax.text(i - w, r + 0.006, f'−{r - m:.3f}', ha='center', va='bottom',
            fontsize=6.6, color='#8a2b36')
for i, wd in enumerate(wv):
    ax.text(i, 1.082, f'w={wd:.3f}', ha='center', fontsize=6.5, color=GREY)
ax.set_xticks(x); ax.set_xticklabels(names, rotation=18, ha='right')
ax.set_ylabel('AUROC  (0.5 = chance)')
ax.set_ylim(0.5, 1.125)
ax.set_yticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
ax.legend(loc='lower left', frameon=False, ncol=3, bbox_to_anchor=(0.0, -0.46))
save(fig, 'Figure_2')

# ---------------------------------------------------------------- Figure 2
g4 = json.load(open(os.path.join(AUD, 'gate4_symmetric.json')))
order = ['acetyl_K', 'ubiquitin_K', 'methyl_K', 'methyl_R']
lab = {'acetyl_K': 'acetyl-K', 'ubiquitin_K': 'ubiquitin-K',
       'methyl_K': 'methyl-K', 'methyl_R': 'methyl-R'}
both = [g4[t]['label_agreement']['both_positive'] for t in order]
th = [g4[t]['label_agreement']['theirs_only'] for t in order]
ou = [g4[t]['label_agreement']['ours_only'] for t in order]

fig, ax = plt.subplots(figsize=(FULL, 70 * MM))
x = np.arange(len(order)); w = 0.26
b1 = ax.bar(x - w, both, w, label='Positive in BOTH label sets', color=C_REPORTED)
b2 = ax.bar(x, th, w, label='Positive only in theirs (COMPASS-PTM)', color=C_THEIRS)
b3 = ax.bar(x + w, ou, w, label='Positive only in ours (PeptideAtlas-derived)', color=C_MOD)
for bars in (b1, b2, b3):
    for r in bars:
        h = r.get_height()
        ax.text(r.get_x() + r.get_width() / 2, max(h, 0.6) * 1.12, f'{int(h)}',
                ha='center', fontsize=6.8)
ax.set_yscale('log')
ax.set_ylim(0.3, 9000)
# The overlap figure is the point of the panel, so it goes in the clear band above the bars
# rather than across them, where dark red on a dark bar would be hard to read.
for i, t in enumerate(order):
    tot = both[i] + th[i] + ou[i]
    j = (both[i] / tot * 100) if tot else 0.0
    ax.text(i, 3400, f'overlap {j:.1f}%', ha='center', va='center',
            fontsize=7, color='#8a2b36', fontweight='bold')
ax.set_xticks(x); ax.set_xticklabels([lab[t] for t in order])
ax.set_ylabel('Positive sites (log scale)')
ax.legend(loc='upper center', frameon=False, ncol=3, bbox_to_anchor=(0.5, -0.11))
save(fig, 'Figure_3')

# ---------------------------------------------------------------- Figure 3
pairs = [t for t in order if 'under_their_labels' in g4[t]]
fig, ax = plt.subplots(figsize=(FULL, 68 * MM))
x = np.arange(len(pairs) * 2, dtype=float)
x[2:] += 0.6
w = 0.34
ours_v, their_v, ours_e, their_e = [], [], [], []


def _arm(block, key):
    """Half-widths of the stored 95% interval, or zeros when none was stored."""
    rec = block[key]
    ci = rec.get('auroc_ci95')
    if not ci:
        return (0.0, 0.0)
    return (rec['auroc'] - ci[0], ci[1] - rec['auroc'])


for t in pairs:
    ours_v += [g4[t]['under_our_labels']['ours_esm+obs']['auroc'],
               g4[t]['under_their_labels']['ours_esm+obs']['auroc']]
    their_v += [g4[t]['under_our_labels']['compass']['auroc'],
                g4[t]['under_their_labels']['compass']['auroc']]
    ours_e += [_arm(g4[t]['under_our_labels'], 'ours_esm+obs'),
               _arm(g4[t]['under_their_labels'], 'ours_esm+obs')]
    their_e += [_arm(g4[t]['under_our_labels'], 'compass'),
                _arm(g4[t]['under_their_labels'], 'compass')]
err = np.array([[a for a, _ in ours_e], [b for _, b in ours_e]])
err_t = np.array([[a for a, _ in their_e], [b for _, b in their_e]])
ax.bar(x - w / 2, ours_v, w, yerr=err, capsize=2.2, label='Our model',
       color=C_OURS, error_kw=dict(lw=0.7, ecolor=GREY))
ax.bar(x + w / 2, their_v, w, yerr=err_t, capsize=2.2, label='COMPASS-PTM',
       color=C_THEIRS, error_kw=dict(lw=0.7, ecolor=GREY))
ax.axhline(0.5, color=GREY, lw=0.8, ls=':')
# Label the chance line in the empty corridor between the two target groups, where no bar or
# error bar can reach it.
ax.text((x[1] + x[2]) / 2, 0.515, 'chance', fontsize=7, color=GREY, ha='center')
ax.set_xticks(x)
ax.set_xticklabels(['our\nlabels', 'their\nlabels'] * len(pairs))
for i, t in enumerate(pairs):
    ax.text(x[2 * i] + (x[2 * i + 1] - x[2 * i]) / 2, 0.955, lab[t],
            ha='center', fontsize=8.5, fontweight='bold')
ax.set_ylabel('AUROC on identical rows')
ax.set_ylim(0.3, 1.0)
ax.legend(loc='upper center', frameon=False, ncol=2, bbox_to_anchor=(0.5, -0.14))
save(fig, 'Figure_4')

# ---------------------------------------------------------------- Figure 4
g2 = json.load(open(os.path.join(AUD, 'gate2_compass_seen.json')))['per_target']
# OmniK/DeepMVP pooled exposure, from the cross-model contamination map. Two definitions:
# the site was a training POSITIVE for the same modification (filled marker), or it appears in the
# training table at all, whatever its label (open marker).
_cm = json.load(open(os.path.join(AUD, 'contamination_map.json')))
V2 = {t: _cm[t]['positive']['either_pct'] for t in order}
V2any = {t: _cm[t]['any_row']['either_pct'] for t in order}
keys = [('positives_in_compass_training_for_this_ptm', 'exact site, this PTM'),
        ('positives_in_compass_training_any_ptm', 'site labelled, any PTM'),
        ('positives_inside_a_compass_training_peptide', 'inside a training peptide'),
        ('positives_whose_protein_compass_saw', 'protein seen')]
fig, ax = plt.subplots(figsize=(FULL, 72 * MM))
x = np.arange(len(order)); w = 0.17
shades = ['#1b3a5c', '#3d6a94', '#8aa6c1', '#c8d6e3']
for k, (key, name) in enumerate(keys):
    vals = [g2[t][key] * 100 for t in order]
    bars = ax.bar(x + (k - 1.5) * w, vals, w, label=f'COMPASS-PTM: {name}', color=shades[k])
    for r, v in zip(bars, vals):
        ax.text(r.get_x() + r.get_width() / 2, v + 1.6, f'{v:.0f}', ha='center', fontsize=6.3)
ax.plot(x, [V2any[t] for t in order], 'D', ms=5, mfc='white', mec=C_NULL, mew=1.0, zorder=5,
        label='OmniK or DeepMVP: site in training table, any label')
ax.plot(x, [V2[t] for t in order], 'D', ms=5, color=C_NULL, zorder=6,
        label='OmniK or DeepMVP: training positive, same PTM')
for i, t in enumerate(order):
    # Place the filled diamond's value above it, unless a bar top or the open diamond sits just
    # above (ubiquitin-K: 94.5 against 87.2; methyl-R: 73.5 against 68.8), in which case put it
    # beside the marker, where the two short bars leave the space clear.
    near = [g2[t][k] * 100 for k, _ in keys] + [V2any[t]]
    clash = any(0 <= v - V2[t] <= 9 for v in near)
    if clash:
        ax.text(i - 0.10, V2[t], f'{V2[t]:.1f}', ha='right', va='center',
                fontsize=7, color='#8a2b36', fontweight='bold')
    else:
        ax.text(i, V2[t] + 2.8, f'{V2[t]:.1f}', ha='center', va='baseline',
                fontsize=7, color='#8a2b36', fontweight='bold')
ax.set_xticks(x); ax.set_xticklabels([lab[t] for t in order])
ax.set_ylabel('Test positives already seen in training (%)')
ax.set_ylim(0, 108)
ax.legend(loc='upper center', frameon=False, ncol=2, bbox_to_anchor=(0.5, -0.12))
save(fig, 'Figure_5')
print('ALL FIGURES WRITTEN', flush=True)
