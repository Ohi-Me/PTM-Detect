"""GATE 3: seed variance of the LightGBM heads, so no head-to-head margin rests on one fit.

improve.py fitted every head with seed=0. A margin over a published model is only meaningful if it
is larger than the spread we get from refitting our own model with a different random seed, and that
spread was never measured. This refits the same blocks on the same frozen splits across several
seeds, changing ONLY the seed (LightGBM's `seed` also seeds bagging and feature subsampling), and
reports mean, sd and the full range of every metric plus the per-seed test predictions.

Nothing about the data changes: splits, labels, in-scope flags and the validation-fitted threshold
procedure are identical to improve.py. Predictions for every seed are written before any statistic
is computed.

Usage: improve_seeds.py <candidates_dir> <out_json> <target> <nseeds> [--blocks obs,esm+obs]
"""
import sys, os, json, time
import numpy as np, pandas as pd
import lightgbm as lgb
from sklearn.metrics import (roc_auc_score, average_precision_score, f1_score,
                             matthews_corrcoef, brier_score_loss)

CDIR, OUT, TARGET, NSEED = sys.argv[1:5]
NSEED = int(NSEED)
BLOCKS = ['obs', 'esm+obs']
for a in sys.argv[5:]:
    if a.startswith('--blocks'):
        BLOCKS = a.split('=', 1)[1].split(',')

GEO = ['len_cleaved', 'len_missed', 'obs_cleaved', 'obs_missed', 'before_in_pep']
COV = ['n_cover', 'n_ends_at', 'n_spans']
aa = 'R' if TARGET.endswith('_R') else 'K'

d = pd.read_parquet(os.path.join(CDIR, f'candidates_{aa}.parquet'))
d = d[d[f'inscope_{TARGET}'] == 1].reset_index(drop=True)
y = d[f'y_{TARGET}'].values.astype(int)
split = d.split.values
tr, va, te = split == 'train', split == 'val', split == 'test'
print(f'{TARGET}: {len(d)} rows, {y.sum()} pos; train {tr.sum()} val {va.sum()} test {te.sum()}',
      flush=True)

idx = pd.read_parquet(os.path.join(CDIR, f'esm_{aa}_index.parquet'))
key = {(p, int(q)): int(r) for p, q, r in zip(idx.protein, idx.pos, idx.row)}
rows = np.array([key[(p, int(q))] for p, q in zip(d.protein, d['pos'])])
assert (rows >= 0).all()


def build(name):
    geo = d[GEO + ['loglen', 'relpos']].values.astype(np.float32)
    if name == 'obs':
        return np.hstack([geo, d[COV].values.astype(np.float32)])
    E = np.load(os.path.join(CDIR, f'esm_{aa}.f16.npy'), mmap_mode='r')
    esm = np.asarray(E[rows], dtype=np.float32)
    if name == 'esm':
        return esm
    return np.hstack([esm, geo, d[COV].values.astype(np.float32)])


res = json.load(open(OUT)) if os.path.exists(OUT) else {}
rec = res.get(TARGET, {})
npzp = OUT.replace('.json', f'_{TARGET}_seedpreds.npz')
store = {}

for name in BLOCKS:
    X = build(name)
    per = []
    for seed in range(NSEED):
        t0 = time.time()
        dtr = lgb.Dataset(X[tr], label=y[tr])
        dva = lgb.Dataset(X[va], label=y[va], reference=dtr)
        params = dict(objective='binary', metric='average_precision', learning_rate=0.05,
                      num_leaves=63, min_data_in_leaf=100, feature_fraction=0.5,
                      bagging_fraction=0.8, bagging_freq=1, verbose=-1, num_threads=8,
                      seed=seed, force_row_wise=True)
        m = lgb.train(params, dtr, num_boost_round=3000, valid_sets=[dva],
                      callbacks=[lgb.early_stopping(100, verbose=False)])
        pv, pt = m.predict(X[va]), m.predict(X[te])
        del dtr, dva
        cand = np.quantile(pv, np.linspace(0.80, 0.9995, 120))
        f1s = [f1_score(y[va], (pv >= c).astype(int), zero_division=0) for c in cand]
        thr = float(cand[int(np.argmax(f1s))])
        hard = (pt >= thr).astype(int)
        store[f'lgbm_{name}_seed{seed}'] = pt.astype(np.float32)
        np.savez_compressed(npzp, y=y[te], cluster=d.cluster.values[te].astype(str),
                            protein=d.protein.values[te].astype(str), **store)
        r = {'seed': seed,
             'auroc': round(float(roc_auc_score(y[te], pt)), 4),
             'auprc': round(float(average_precision_score(y[te], pt)), 4),
             'f1': round(float(f1_score(y[te], hard, zero_division=0)), 4),
             'mcc': round(float(matthews_corrcoef(y[te], hard)), 4),
             'brier': round(float(brier_score_loss(y[te], np.clip(pt, 0, 1))), 4),
             'best_iteration': int(m.best_iteration), 'seconds': round(time.time() - t0, 1)}
        wp = [roc_auc_score(g.y, g.s) for _, g in
              pd.DataFrame({'y': y[te], 's': pt, 'g': d.protein.values[te]}).groupby('g')
              if g.y.nunique() == 2]
        r['within_protein_auroc'] = round(float(np.mean(wp)), 4)
        per.append(r)
        print(f'  lgbm_{name} seed {seed}: AUROC {r["auroc"]:.4f} AUPRC {r["auprc"]:.4f} '
              f'wp {r["within_protein_auroc"]:.4f} ({r["seconds"]}s)', flush=True)
        rec[f'lgbm_{name}'] = {'per_seed': per}
        res[TARGET] = rec
        json.dump(res, open(OUT, 'w'), indent=1)
    del X
    summ = {}
    for k in ('auroc', 'auprc', 'f1', 'mcc', 'brier', 'within_protein_auroc'):
        v = np.array([p[k] for p in per], dtype=float)
        summ[k] = {'mean': round(float(v.mean()), 4), 'sd': round(float(v.std(ddof=1)), 4)
                   if len(v) > 1 else 0.0,
                   'min': round(float(v.min()), 4), 'max': round(float(v.max()), 4),
                   'range': round(float(v.max() - v.min()), 4)}
    rec[f'lgbm_{name}'] = {'per_seed': per, 'summary': summ, 'n_seeds': len(per)}
    print(f'  == lgbm_{name} over {len(per)} seeds: AUROC {summ["auroc"]["mean"]:.4f} '
          f'+- {summ["auroc"]["sd"]:.4f} (range {summ["auroc"]["range"]:.4f}) | '
          f'AUPRC {summ["auprc"]["mean"]:.4f} +- {summ["auprc"]["sd"]:.4f}', flush=True)
    res[TARGET] = rec
    json.dump(res, open(OUT, 'w'), indent=1)
print('wrote', OUT, flush=True)
