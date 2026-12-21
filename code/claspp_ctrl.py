"""Positive control for CLASPP: score its released checkpoint on its own published benchmark files.

Inputs are the two files written for and by the authors' own command-line tool:
  keys.csv        one row per benchmark 21-mer, with its label, PTM type and centre residue,
                  in the order the peptides were passed to the tool (built by claspp_prep.py
                  from the benchmark files in the authors' archive, Zenodo 10.5281/zenodo.17674057)
  claspp_out.csv  the tool's output (claspp_forward.py -S 0), one row per input peptide, in input
                  order, with one probability per PTM head (read by position; see below)

Each benchmark is scored with the head matching its PTM type and centre residue. Thresholded
metrics are given at 0.5, the tool's own decision rule, and with the top fraction equal to the
benchmark's positive rate called positive; CLASPP ships no validation predictions to fit one on.

Usage: claspp_ctrl.py <keys.csv> <claspp_out.csv> <out_json>
"""
import sys, json
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score, average_precision_score, f1_score, matthews_corrcoef

KEYS, PRED, OUT = sys.argv[1:4]
k = pd.read_csv(KEYS)
# The tool's writer emits 21 fields per row under a 19-field header, so its columns are read by
# POSITION, as in allcmp.py: field 0 is the peptide, then 20 values in the order of the tool's own
# label slicing. Rows are in input order. Index of each head among the 20 values:
IDX = {'K_Ubiquitination': 2, 'K_Acetylation': 4, 'R_Methylation': 8, 'K_Methylation': 9}
rows = [ln.rstrip('\n').split(',') for ln in open(PRED)][1:]
assert len(rows) == len(k), f'row count mismatch: {len(k)} keys, {len(rows)} predictions'
assert all(len(r) == 21 for r in rows), 'expected 21 fields per row'
peps = [r[0] for r in rows]
agree = float(np.mean([a == b for a, b in zip(peps, k['21mer_Peptide'])]))
assert agree == 1.0, f'peptide order mismatch, agreement {agree:.4f}'
V = np.array([[float(x) for x in r[1:]] for r in rows])
# residue gating proves the column order: arginine methylation must be exactly 0 on a lysine
# centre, and lysine methylation exactly 0 on an arginine centre
isK = (k['centre'] == 'K').values; isR = (k['centre'] == 'R').values
assert V[isK, IDX['R_Methylation']].max() == 0 and V[isR, IDX['K_Methylation']].max() == 0, \
    'column order wrong'

HEAD = {'Acetylation(K)': lambda c: 'K_Acetylation',
        'Ubiquitination': lambda c: 'K_Ubiquitination',
        'Methylation': lambda c: f'{c}_Methylation'}

res = {'peptides_in_order': agree, 'residue_gating_verified': True, 'threshold': 0.5,
       'benchmarks': {}}
for ptm, g in k.groupby('PTM_Type'):
    s = np.array([V[i, IDX[HEAD[ptm](c)]] for i, c in zip(g.index, g['centre'])], dtype=float)
    y = g['label'].astype(int).values
    yhat = (s >= 0.5).astype(int)
    res['benchmarks'][ptm] = {
        'n': int(len(y)), 'pos': int(y.sum()), 'prevalence': round(float(y.mean()), 4),
        'centre_residues': g['centre'].value_counts().to_dict(),
        'auroc': round(float(roc_auc_score(y, s)), 4),
        'auprc': round(float(average_precision_score(y, s)), 4),
        'f1_at_0.5': round(float(f1_score(y, yhat)), 4),
        'mcc_at_0.5': round(float(matthews_corrcoef(y, yhat)), 4),
    }
    # second rule: call the top-scoring fraction equal to the benchmark's positive rate positive,
    # the rule used for every external model whose validation predictions we do not have
    order = np.argsort(-s, kind='stable'); yk = np.zeros_like(y); yk[order[:int(y.sum())]] = 1
    res['benchmarks'][ptm]['f1_at_prevalence'] = round(float(f1_score(y, yk)), 4)
    res['benchmarks'][ptm]['mcc_at_prevalence'] = round(float(matthews_corrcoef(y, yk)), 4)
    print(ptm, res['benchmarks'][ptm], flush=True)
with open(OUT, 'w') as fh:
    json.dump(res, fh, indent=1)
