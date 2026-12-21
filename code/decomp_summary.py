"""Summary statistics for the all-residue AUROC decomposition (paper section 3.1, SI section S1).

Recomputes every number quoted in section 3.1 from the saved COMPASS-PTM test arrays, unrounded,
so that no mean or ratio in the paper is derived from already-rounded table entries.

For each residue-specific head it reports:
  auroc_all, auprc_all        on every residue, as the benchmark scores it
  auroc_mod, auprc_mod        on residues that can carry the modification only
  null_auroc_all              a predictor scoring 1 on modifiable residues and 0 elsewhere
  w                           modifiable share of the negatives
  f                           share of positives lying on a residue outside the modifiable set
  null_closed_form_simple     1 - w/2, exact when f = 0
  null_closed_form_general    (1 - f)(1 - w/2) + f(1 - w)/2, exact for any f

and across the seven residue-specific heads: means, the ratio of means on the raw scale and above
chance, the mean of the per-head ratios, and the AUPRC change on restriction.

Usage: decomp_summary.py <gate1_compass_test_arrays.npz> <out_json>
"""
import sys, json
import numpy as np
from sklearn.metrics import roc_auc_score, average_precision_score

NPZ, OUT = sys.argv[1:3]
HEADS = ['Acetylation', 'Methylation', 'Phosphorylation', 'Succinylation', 'Ubiquitination',
         'O-linked Glycosylation', 'N-linked Glycosylation', 'Other']
MODIFIABLE = {'Acetylation': 'K', 'Ubiquitination': 'K', 'Methylation': 'KR', 'Succinylation': 'K',
              'Phosphorylation': 'STY', 'O-linked Glycosylation': 'ST', 'N-linked Glycosylation': 'N',
              'Other': None}

d = np.load(NPZ)
P = d['probs'].astype(np.float32)
Y = d['labels'].astype(np.int8)
R = d['residues'].astype(str)
assert P.shape == Y.shape and len(R) == len(P)

per = {}
for j, ptm in enumerate(HEADS):
    y = Y[:, j].astype(int)
    s = P[:, j]
    rec = {'n_pos': int(y.sum()),
           'auroc_all': float(roc_auc_score(y, s)),
           'auprc_all': float(average_precision_score(y, s))}
    mod = MODIFIABLE[ptm]
    if mod:
        m = np.isin(R, list(mod))
        nm = int((m & (y == 0)).sum())
        nx = int((~m & (y == 0)).sum())
        w = nm / (nm + nx)
        f = float(((~m) & (y == 1)).sum()) / rec['n_pos']
        rec.update({
            'auroc_mod': float(roc_auc_score(y[m], s[m])),
            'auprc_mod': float(average_precision_score(y[m], s[m])),
            'null_auroc_all': float(roc_auc_score(y, m.astype(np.float32))),
            'w': w, 'f_pos_off_residue': f,
            'null_closed_form_simple': 1 - w / 2,
            'null_closed_form_general': (1 - f) * (1 - w / 2) + f * (1 - w) / 2,
        })
        rec['inflation'] = rec['auroc_all'] - rec['auroc_mod']
        rec['null_share_raw'] = rec['null_auroc_all'] / rec['auroc_all']
        rec['null_share_above_chance'] = (rec['null_auroc_all'] - 0.5) / (rec['auroc_all'] - 0.5)
        rec['auprc_change_on_restriction'] = rec['auprc_mod'] - rec['auprc_all']
    per[ptm] = rec

seven = [p for p in HEADS if MODIFIABLE[p]]
mean = lambda k: float(np.mean([per[p][k] for p in seven]))
rep, nul, mo = mean('auroc_all'), mean('null_auroc_all'), mean('auroc_mod')
dauprc = [abs(per[p]['auprc_change_on_restriction']) for p in seven]
summary = {
    'heads': seven,
    'mean_reported_auroc_all': rep,
    'mean_null_auroc_all': nul,
    'mean_auroc_mod': mo,
    'mean_inflation': mean('inflation'),
    'ratio_of_means_raw': nul / rep,
    'ratio_of_means_above_chance': (nul - 0.5) / (rep - 0.5),
    'mean_of_ratios_raw': mean('null_share_raw'),
    'mean_of_ratios_above_chance': mean('null_share_above_chance'),
    'per_head_null_share_raw_range': [min(per[p]['null_share_raw'] for p in seven),
                                      max(per[p]['null_share_raw'] for p in seven)],
    'mean_w': mean('w'),
    'mean_null_closed_form_simple': mean('null_closed_form_simple'),
    'mean_null_closed_form_general': mean('null_closed_form_general'),
    'max_abs_closed_form_general_error': max(abs(per[p]['null_closed_form_general']
                                                 - per[p]['null_auroc_all']) for p in seven),
    'auprc_abs_change_on_restriction': dict(zip(seven, dauprc)),
    'auprc_heads_unchanged_to_4dp': [p for p in seven
                                     if round(per[p]['auprc_all'], 4) == round(per[p]['auprc_mod'], 4)],
    'auprc_max_abs_change': max(dauprc),
}
out = {'n_residues': int(len(P)), 'per_head': per, 'summary': summary}
with open(OUT, 'w') as fh:
    json.dump(out, fh, indent=1)
for k, v in summary.items():
    print(k, v, flush=True)
