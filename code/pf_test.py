"""Peptide filtering: does restricting negatives to OBSERVED residues remove the geometry advantage?

This is a direct, pre-specified test of a disagreement in the literature against our own data.

Zuallaert et al. 2022 (bioRxiv 10.1101/2022.11.28.518163) propose "peptide filtering": keep a
negative only if the candidate residue was actually seen in an LC-MS peptide but never as
modified. They report it reduces the protease bias a model can exploit. Our own well-covered-half
restriction pointed the other way: the geometry gain SURVIVED it. The two restrictions are not
identical, so this script applies THEIR rule to OUR data and measures the geometry contrast on
both sides of it.

Our candidate table already carries the two-channel observability map, so their filter is exactly
`n_spans >= 1`: at least one observed peptide spans this residue. A residue with n_spans == 0 was
never observable, so labelling it "not modified" rests on no evidence at all -- which is also how
OmniK (2026) treats unknown lysine labels, masking them rather than calling them negative.

Four regimes, each with the matched-marginal shuffle control so the comparison is not about head
width or noise:
    train ALL / test ALL      the regime used everywhere else in this project
    train ALL / test PF       same model, evaluated only where negatives have evidence
    train PF  / test PF       their proposed protocol end to end
    train PF  / test ALL      transfer back, to see what the filter costs elsewhere

The decisive quantity is (esm+geo - esm+shuf) in each regime. If peptide filtering removes the
geometry advantage, that contrast collapses under train PF / test PF. If it does not, our
well-covered-half result stands and the disagreement is real.

Coverage features (n_cover, n_ends_at, n_spans) are deliberately EXCLUDED from every model here:
under PF the filter is defined by n_spans, so including it would make the comparison circular.

Usage: pf_test.py <candidates_dir> <out_json> <target>
"""
import sys, os, json, time
import numpy as np, pandas as pd
import lightgbm as lgb
from sklearn.metrics import roc_auc_score, average_precision_score

CDIR, OUT, TARGET = sys.argv[1:4]
BOOT = 500
GEO = ['len_cleaved', 'len_missed', 'obs_cleaved', 'obs_missed', 'before_in_pep', 'loglen', 'relpos']
aa = 'R' if TARGET.endswith('_R') else 'K'

d = pd.read_parquet(os.path.join(CDIR, f'candidates_{aa}.parquet'))
d = d[d[f'inscope_{TARGET}'] == 1].reset_index(drop=True)
y = d[f'y_{TARGET}'].values.astype(int)
sp = d.split.values
observed = (d.n_spans.values >= 1)
# PF keeps every positive and only the negatives that were actually observed in a peptide
pf = (y == 1) | observed

print(f'{TARGET}: {len(d)} in-scope, {y.sum()} pos', flush=True)
print(f'  negatives with >=1 spanning peptide: {int((observed & (y==0)).sum())} / {int((y==0).sum())}'
      f' ({100*(observed & (y==0)).sum()/max(1,(y==0).sum()):.1f}%)', flush=True)
print(f'  PF keeps {int(pf.sum())} of {len(d)} rows ({100*pf.mean():.1f}%)', flush=True)

idx = pd.read_parquet(os.path.join(CDIR, f'esm_{aa}_index.parquet'))
key = {(p, int(q)): int(r) for p, q, r in zip(idx.protein, idx.pos, idx.row)}
rowmap = np.array([key[(p, int(q))] for p, q in zip(d.protein, d['pos'])])

G = d[GEO].values.astype(np.float32)
rng0 = np.random.default_rng(0)
Gsh = G.copy()
for s in ['train', 'val', 'test']:                 # permute within split: same marginals, no info
    ii = np.where(sp == s)[0]
    Gsh[ii] = G[rng0.permutation(ii)]
E = np.load(os.path.join(CDIR, f'esm_{aa}.f16.npy'), mmap_mode='r')
esm = np.asarray(E[rowmap], dtype=np.float32)
del E

MATS = {'esm': esm, 'esm+geo': np.hstack([esm, G]), 'esm+shuf': np.hstack([esm, Gsh]), 'geo': G}

res = json.load(open(OUT)) if os.path.exists(OUT) else {}
rec = res.get(TARGET, {})
rec['n_inscope'] = int(len(d)); rec['n_pos'] = int(y.sum())
rec['neg_observed_frac'] = round(float((observed & (y == 0)).mean() / max(1e-9, (y == 0).mean())), 4)
rec['pf_keeps_frac'] = round(float(pf.mean()), 4)

for trreg in ['ALL', 'PF']:
    trm = (sp == 'train') & (pf if trreg == 'PF' else True)
    vam = (sp == 'val') & (pf if trreg == 'PF' else True)
    scores = {}
    for name, X in MATS.items():
        p = dict(objective='binary', metric='average_precision', learning_rate=0.05,
                 num_leaves=31, min_data_in_leaf=200, feature_fraction=0.3,
                 bagging_fraction=0.8, bagging_freq=1, verbose=-1, num_threads=8, seed=0,
                 force_row_wise=True, lambda_l2=5.0)
        m = lgb.train(p, lgb.Dataset(X[trm], label=y[trm]), num_boost_round=2000,
                      valid_sets=[lgb.Dataset(X[vam], label=y[vam])],
                      callbacks=[lgb.early_stopping(100, verbose=False)])
        scores[name] = m.predict(X[sp == 'test'])
        print(f'  [train {trreg}] {name}: best_iter {m.best_iteration}', flush=True)

    yte = y[sp == 'test']; clte = d.cluster.astype(str).values[sp == 'test']
    pfte = pf[sp == 'test']
    for tereg in ['ALL', 'PF']:
        sel = np.ones(len(yte), bool) if tereg == 'ALL' else pfte
        ys, cs = yte[sel], clte[sel]
        cell = {'n': int(sel.sum()), 'n_pos': int(ys.sum()), 'point': {}}
        for name in MATS:
            s = scores[name][sel]
            cell['point'][name] = {'auroc': round(float(roc_auc_score(ys, s)), 4),
                                   'auprc': round(float(average_precision_score(ys, s)), 4)}
        uc = np.unique(cs); bycl = {c: np.where(cs == c)[0] for c in uc}
        rng = np.random.default_rng(0)
        dr = {k: [] for k in MATS}
        for _ in range(BOOT):
            pick = rng.choice(uc, len(uc), replace=True)
            ii = np.concatenate([bycl[c] for c in pick])
            if ys[ii].min() == ys[ii].max():
                continue
            for k in MATS:
                dr[k].append(roc_auc_score(ys[ii], scores[k][sel][ii]))
        cell['paired_delta_auroc'] = {}
        for a, b in [('esm+geo', 'esm+shuf'), ('esm+geo', 'esm'), ('esm+shuf', 'esm')]:
            v = np.array(dr[a]) - np.array(dr[b])
            cell['paired_delta_auroc'][f'{a} - {b}'] = {
                'mean': round(float(v.mean()), 4),
                'ci95': [round(float(np.percentile(v, 2.5)), 4),
                         round(float(np.percentile(v, 97.5)), 4)]}
        rec[f'train{trreg}_test{tereg}'] = cell
        print(f'  == train {trreg} / test {tereg}: n={cell["n"]} pos={cell["n_pos"]}', flush=True)
        for k, v in cell['point'].items():
            print(f'       {k}: {v}', flush=True)
        for k, v in cell['paired_delta_auroc'].items():
            print(f'       delta {k}: {v}', flush=True)
        res[TARGET] = rec
        json.dump(res, open(OUT, 'w'), indent=1)

json.dump(res, open(OUT, 'w'), indent=1)
print('wrote', OUT, flush=True)
