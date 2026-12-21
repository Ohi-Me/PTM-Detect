"""Cross-model training exposure of our test positives (paper section 3.3, SI section S4).

For every positive in our test split, look up its exact (protein, position) in the released
training data of OmniK (train.csv and val.csv) and of DeepMVP (<prefix>_training.tsv), and record
the label that model was trained on at that site for the same modification:

  OmniK    1 = positive, 0 = negative, -1 = unknown (masked from OmniK's loss), or absent
  DeepMVP  1 = positive, 0 = sampled negative, or absent

Two exposure definitions are reported, so the paper can say exactly which one a number uses:
  any_row    the site appears in the training table, whatever its label  (row-level exposure)
  positive   the site was a training POSITIVE for the same modification   (label-level exposure)

OmniK predicts lysine modifications only, so arginine methylation is outside its label space.

Usage: contamination_map.py <candidates_dir> <omnik_data_dir> <deepmvp_all_data_dir> <out_json>
"""
import os, sys, json
import pandas as pd

CDIR, ODIR, DDIR, OUT = sys.argv[1:5]
TARGETS = {'acetyl_K': ('candidates_K.parquet', 'acetylation', 'acet_k'),
           'ubiquitin_K': ('candidates_K.parquet', 'ubiquitination', 'ubi_k'),
           'methyl_K': ('candidates_K.parquet', 'methylation', 'met_k'),
           'methyl_R': ('candidates_R.parquet', None, 'met_r')}

om_cols = ['uniprot_id', 'position', 'acetylation', 'ubiquitination', 'methylation']
om = pd.concat([pd.read_csv(os.path.join(ODIR, f), usecols=om_cols) for f in ('train.csv', 'val.csv')])
om['key'] = list(zip(om.uniprot_id.astype(str), om.position.astype(int)))
assert om.key.is_unique, 'a site appears twice in OmniK train+val'
om = om.set_index('key')

cache = {}
out = {}
for t, (fname, om_task, dprefix) in TARGETS.items():
    if fname not in cache:
        cache[fname] = pd.read_parquet(os.path.join(CDIR, fname),
                                       columns=None)
    df = cache[fname]
    te = df[(df[f'inscope_{t}'] == 1) & (df.split == 'test') & (df[f'y_{t}'] == 1)]
    keys = list(zip(te.protein.astype(str), te.pos.astype(int)))
    n = len(keys)

    if om_task:
        lab = om[om_task].reindex(keys)
        om_any = lab.notna().values
        om_pos = (lab == 1).values
        om_break = {'positive': int((lab == 1).sum()), 'negative': int((lab == 0).sum()),
                    'unknown': int((lab == -1).sum()), 'absent': int(lab.isna().sum())}
    else:
        om_any = om_pos = [False] * n
        om_break = {'outside_label_space': n}

    dm = pd.read_csv(os.path.join(DDIR, f'{dprefix}_training.tsv'), sep='\t',
                     usecols=['protein', 'pos', 'y'])
    dm = dm.groupby([dm.protein.astype(str), dm.pos.astype(int)]).y.max()
    dlab = dm.reindex(pd.MultiIndex.from_tuples(keys))
    dm_any = dlab.notna().values
    dm_pos = (dlab == 1).values
    dm_break = {'positive': int((dlab == 1).sum()), 'negative': int((dlab == 0).sum()),
                'absent': int(dlab.isna().sum())}

    pct = lambda m: round(100.0 * sum(bool(x) for x in m) / n, 1)
    either_any = [a or b for a, b in zip(om_any, dm_any)]
    either_pos = [a or b for a, b in zip(om_pos, dm_pos)]
    out[t] = {
        'n_pos': n,
        'omnik_labels': om_break, 'deepmvp_labels': dm_break,
        'any_row': {'omnik_pct': pct(om_any), 'deepmvp_pct': pct(dm_any),
                    'either_pct': pct(either_any),
                    'n_neither': n - sum(bool(x) for x in either_any)},
        'positive': {'omnik_pct': pct(om_pos), 'deepmvp_pct': pct(dm_pos),
                     'either_pct': pct(either_pos),
                     'n_neither': n - sum(bool(x) for x in either_pos)},
    }
    # backwards-compatible fields read by figures.py: the row-level definition
    out[t].update({'omnik_pct': out[t]['any_row']['omnik_pct'],
                   'deepmvp_pct': out[t]['any_row']['deepmvp_pct'],
                   'either_pct': out[t]['any_row']['either_pct'],
                   'neither_pct': round(100 - out[t]['any_row']['either_pct'], 1),
                   'n_neither': out[t]['any_row']['n_neither']})
    print(t, json.dumps(out[t]), flush=True)

with open(OUT, 'w') as fh:
    json.dump(out, fh, indent=1)
