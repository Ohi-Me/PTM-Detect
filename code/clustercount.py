"""Split sizes and independent protein-cluster counts on the exact evaluation rows (paper Table 2).

A row belongs to a target's evaluation set when its protein is in scope for that target
(inscope_<target> == 1: the protein carries at least one site for the target at the one-PSM
threshold). Positives are y_<target> (at least two PSMs). Counts are reported per split.

Usage: clustercount.py <candidates_dir> <out_json>
"""
import os, sys, json
import pandas as pd

D, OUT = sys.argv[1:3]
TARGETS = {'candidates_K.parquet': ['acetyl_K', 'ubiquitin_K', 'methyl_K'],
           'candidates_R.parquet': ['methyl_R']}
out = {}
for fname, targets in TARGETS.items():
    df = pd.read_parquet(os.path.join(D, fname))
    # the splits are defined on clusters; no cluster may appear in two splits
    spans = df.groupby('cluster').split.nunique()
    assert int((spans > 1).sum()) == 0, f'{fname}: clusters spanning splits'
    for t in targets:
        sub = df[df[f'inscope_{t}'] == 1]
        rec = {'in_scope_rows': int(len(sub)),
               'positives_2psm': int(sub[f'y_{t}'].sum()),
               'positives_1psm': int(sub[f'y1_{t}'].sum())}
        for sp in ('train', 'val', 'test'):
            s = sub[sub.split == sp]
            rec[sp] = {'rows': int(len(s)),
                       'clusters': int(s.cluster.nunique()),
                       'proteins': int(s.protein.nunique()),
                       'positives': int(s[f'y_{t}'].sum()),
                       'clusters_with_a_positive': int(s.loc[s[f'y_{t}'] == 1, 'cluster'].nunique()),
                       'prevalence': round(float(s[f'y_{t}'].mean()), 4)}
        out[t] = rec
        print(t, json.dumps(rec), flush=True)
with open(OUT, 'w') as fh:
    json.dump(out, fh, indent=1)
