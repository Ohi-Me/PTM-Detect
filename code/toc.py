"""ACS TOC / abstract graphic for JPR.
Spec: must fit 3.25 in wide x 1.75 in high, legible at that size, vector PDF."""
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 7,
    'pdf.fonttype': 42, 'ps.fonttype': 42,
    'axes.spines.top': False, 'axes.spines.right': False,
    'savefig.bbox': 'tight', 'savefig.pad_inches': 0.02,
})

NAVY, RED, GREY = '#1f3b57', '#c0392b', '#7f8c8d'

fig, ax = plt.subplots(figsize=(3.25, 1.75))

# Means over the seven residue-specific heads, read from decomp_summary.py's output so the
# graphic can never disagree with the paper.
_S = json.load(open('results/audit/decomp_summary.json'))['summary']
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

fig.savefig('results/figures/TOC_graphic.pdf')
fig.savefig('results/figures/TOC_graphic.png', dpi=600)
print('wrote TOC_graphic.pdf')
