"""Stronger heads and full metrics for all four PTM tasks, on the frozen leakage-safe splits.

The frozen comparison used one MLP head everywhere so that models differed ONLY in which features
the head saw. That was right for attributing information, but it is not the strongest head: a
mixture of 1280 dense embedding dimensions with 8 hand-built count/length features is exactly the
regime where gradient boosting usually beats a small MLP. This script fits LightGBM on the same
feature blocks and reports the metrics the MLP comparison did not: F1, MCC, Brier, and calibration
error, alongside AUROC and AUPRC with cluster bootstrap intervals.

Thresholded metrics (F1, MCC) use a threshold fitted on the VALIDATION split, never the test
split. Calibration is reported raw and after an isotonic fit on validation, again never on test.

Splits, labels and in-scope flags are READ from the frozen candidates parquet; nothing is
re-drawn. Predictions are written to npz BEFORE any statistic is computed, because earlier runs
in this project were killed mid-bootstrap and lost completed fits.

Usage: improve.py <candidates_dir> <out_json> <target> [--blocks obs,esm,esm+obs]
"""
import sys, os, json, time
import numpy as np, pandas as pd
import lightgbm as lgb
from sklearn.metrics import (roc_auc_score, average_precision_score, f1_score,
                             matthews_corrcoef, brier_score_loss)
from sklearn.isotonic import IsotonicRegression

CDIR, OUT, TARGET = sys.argv[1:4]
BLOCKS = ['obs', 'esm', 'esm+obs']
for a in sys.argv[4:]:
    if a.startswith('--blocks'):
        BLOCKS = a.split('=', 1)[1].split(',')
BOOT = 500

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


def metrics(yt, p, thr):
    hard = (p >= thr).astype(int)
    return {'auroc': round(float(roc_auc_score(yt, p)), 4),
            'auprc': round(float(average_precision_score(yt, p)), 4),
            'f1': round(float(f1_score(yt, hard, zero_division=0)), 4),
            'mcc': round(float(matthews_corrcoef(yt, hard)), 4),
            'brier': round(float(brier_score_loss(yt, np.clip(p, 0, 1))), 4),
            'threshold': round(float(thr), 4),
            'pred_pos_rate': round(float(hard.mean()), 4)}


def ece(yt, p, bins=10):
    e, n = 0.0, len(yt)
    edges = np.linspace(0, 1, bins + 1)
    for i in range(bins):
        m = (p >= edges[i]) & (p < edges[i + 1] if i < bins - 1 else p <= 1.0)
        if m.sum():
            e += m.sum() / n * abs(yt[m].mean() - p[m].mean())
    return round(float(e), 4)


res = json.load(open(OUT)) if os.path.exists(OUT) else {}
rec = res.get(TARGET, {})
preds = {}
npzp = OUT.replace('.json', f'_{TARGET}_preds.npz')

for name in BLOCKS:
    t0 = time.time()
    X = build(name)
    dtr = lgb.Dataset(X[tr], label=y[tr])
    dva = lgb.Dataset(X[va], label=y[va], reference=dtr)
    params = dict(objective='binary', metric='average_precision', learning_rate=0.05,
                  num_leaves=63, min_data_in_leaf=100, feature_fraction=0.5,
                  bagging_fraction=0.8, bagging_freq=1, verbose=-1, num_threads=8,
                  seed=0, force_row_wise=True)
    m = lgb.train(params, dtr, num_boost_round=3000, valid_sets=[dva],
                  callbacks=[lgb.early_stopping(100, verbose=False)])
    pv, pt = m.predict(X[va]), m.predict(X[te])
    del X, dtr, dva

    # threshold chosen on VALIDATION to maximise F1 -- never on test
    cand = np.quantile(pv, np.linspace(0.80, 0.9995, 120))
    f1s = [f1_score(y[va], (pv >= c).astype(int), zero_division=0) for c in cand]
    thr = float(cand[int(np.argmax(f1s))])

    iso = IsotonicRegression(out_of_bounds='clip').fit(pv, y[va])
    pt_cal = iso.predict(pt)

    preds[f'lgbm_{name}'] = pt
    preds[f'lgbm_{name}_cal'] = pt_cal
    np.savez_compressed(npzp, y=y[te], cluster=d.cluster.values[te].astype(str),
                        protein=d.protein.values[te].astype(str), **preds)

    r = metrics(y[te], pt, thr)
    r['best_iteration'] = int(m.best_iteration)
    r['ece_raw'] = ece(y[te], pt)
    r['ece_isotonic'] = ece(y[te], pt_cal)
    r['brier_isotonic'] = round(float(brier_score_loss(y[te], np.clip(pt_cal, 0, 1))), 4)
    wp = [roc_auc_score(g.y, g.s) for _, g in
          pd.DataFrame({'y': y[te], 's': pt, 'g': d.protein.values[te]}).groupby('g')
          if g.y.nunique() == 2]
    r['within_protein_auroc'] = round(float(np.mean(wp)), 4)
    r['n_proteins'] = len(wp)
    r['seconds'] = round(time.time() - t0, 1)
    rec[f'lgbm_{name}'] = r
    print(f'  lgbm_{name}: {r}', flush=True)
    res[TARGET] = rec
    json.dump(res, open(OUT, 'w'), indent=1)

# cluster bootstrap for AUROC / AUPRC and paired deltas, from the saved predictions
z = np.load(npzp, allow_pickle=True)
yt, cl = z['y'], z['cluster'].astype(str)
uc = np.unique(cl)
bycl = {c: np.where(cl == c)[0] for c in uc}
names = [k for k in preds if not k.endswith('_cal')]
rng = np.random.default_rng(0)
draws = {k: [] for k in names}
apdraws = {k: [] for k in names}
for _ in range(BOOT):
    pick = rng.choice(uc, len(uc), replace=True)
    ii = np.concatenate([bycl[c] for c in pick])
    yy = yt[ii]
    if yy.min() == yy.max():
        continue
    for k in names:
        draws[k].append(roc_auc_score(yy, preds[k][ii]))
        apdraws[k].append(average_precision_score(yy, preds[k][ii]))
for k in names:
    rec[k]['auroc_ci95'] = [round(float(np.percentile(draws[k], 2.5)), 4),
                            round(float(np.percentile(draws[k], 97.5)), 4)]
    rec[k]['auprc_ci95'] = [round(float(np.percentile(apdraws[k], 2.5)), 4),
                            round(float(np.percentile(apdraws[k], 97.5)), 4)]
dl = {}
for a, b in [('lgbm_esm+obs', 'lgbm_esm'), ('lgbm_esm+obs', 'lgbm_obs'), ('lgbm_obs', 'lgbm_esm')]:
    if a in draws and b in draws:
        v = np.array(draws[a]) - np.array(draws[b])
        dl[f'{a} - {b}'] = {'mean': round(float(v.mean()), 4),
                            'ci95': [round(float(np.percentile(v, 2.5)), 4),
                                     round(float(np.percentile(v, 97.5)), 4)]}
        print(f'  delta {a} - {b}: {dl[f"{a} - {b}"]}', flush=True)
rec['paired_deltas'] = dl
res[TARGET] = rec
json.dump(res, open(OUT, 'w'), indent=1)
print('wrote', OUT, flush=True)
