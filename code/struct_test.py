"""Do AlphaFold structural features add anything to esm+obs, independently?

Three 2025-2026 methods add structure (OmniK via ESM-IF1, MeToken via micro-environment tokens,
AstraPTM2 via AlphaFold2) and Zuallaert et al. report predicted PTM probability tracking solvent
accessibility. None of that establishes that structure adds anything ON TOP of a protein language
model plus our observability features -- ESM-2 embeddings are known to encode a good deal of
structure already, so the honest question is incremental, not absolute.

Arms, all LightGBM so the comparison isolates features rather than head:
    esm+obs             the incumbent
    struct              the 8 structural features alone, as a sanity floor
    obs+struct          structure without the language model
    esm+obs+struct      the test arm
    esm+obs+struct_shuf matched-marginal control: the same 8 columns permuted WITHIN split, so the
                        head has identical width and identical feature distributions but no
                        structural information. Without this arm, any gain could be capacity.

Decisive quantity: (esm+obs+struct) - (esm+obs+struct_shuf), paired cluster bootstrap.
FAIL CONDITION, pre-specified: if that interval contains 0 on a target, structure adds nothing
there beyond capacity, and we report it as adding nothing.

Rows with no AlphaFold model (168 accessions absent from AFDB) are dropped from ALL arms equally,
so every arm sees identical rows; the count is reported.

Usage: struct_test.py <candidates_dir> <struct_parquet> <out_json> <target>
"""
import sys, os, json
import numpy as np, pandas as pd
import lightgbm as lgb
from sklearn.metrics import (roc_auc_score, average_precision_score, f1_score,
                             matthews_corrcoef, brier_score_loss)

CDIR, SPQ, OUT, TARGET = sys.argv[1:5]
BOOT = 500
GEO = ['len_cleaved', 'len_missed', 'obs_cleaved', 'obs_missed', 'before_in_pep', 'loglen', 'relpos']
COV = ['n_cover', 'n_ends_at', 'n_spans']
STR = ['plddt', 'plddt_w9', 'rsa', 'cn10', 'cn14', 'ss_H', 'ss_E', 'ss_L']
aa = 'R' if TARGET.endswith('_R') else 'K'

d = pd.read_parquet(os.path.join(CDIR, f'candidates_{aa}.parquet'))
d = d[d[f'inscope_{TARGET}'] == 1].reset_index(drop=True)

st = pd.read_parquet(SPQ)
st['pos'] = st['pos'].astype(int)
# guard: the structural residue must be the residue we think it is, else positions are misaligned
mm = st.merge(d[['protein', 'pos']].assign(_k=1), on=['protein', 'pos'], how='inner')
if len(mm):
    agree = float((mm.res_aa == aa).mean())
    print(f'residue-identity check on merged rows: {agree:.4f} are {aa}', flush=True)
    if agree < 0.95:
        json.dump({TARGET: {'error': f'structure position mismatch {agree:.3f}'}},
                  open(OUT, 'w'), indent=1)
        sys.exit(f'ABORT: structure positions disagree with sequence ({agree:.3f})')

n0 = len(d)
d = d.merge(st[['protein', 'pos'] + STR], on=['protein', 'pos'], how='inner').reset_index(drop=True)
print(f'{TARGET}: {n0} in-scope rows, {len(d)} with an AlphaFold model '
      f'({100*len(d)/n0:.1f}%), dropped {n0-len(d)}', flush=True)

y = d[f'y_{TARGET}'].values.astype(int)
sp = d.split.values
tr, va, te = sp == 'train', sp == 'val', sp == 'test'
print(f'  train {tr.sum()} val {va.sum()} test {te.sum()}, test pos {int(y[te].sum())}', flush=True)

idx = pd.read_parquet(os.path.join(CDIR, f'esm_{aa}_index.parquet'))
key = {(p, int(q)): int(r) for p, q, r in zip(idx.protein, idx.pos, idx.row)}
rows = np.array([key[(p, int(q))] for p, q in zip(d.protein, d['pos'])])
E = np.load(os.path.join(CDIR, f'esm_{aa}.f16.npy'), mmap_mode='r')
esm = np.asarray(E[rows], dtype=np.float32)
del E

OB = d[GEO + COV].values.astype(np.float32)
S = d[STR].values.astype(np.float32)
rng0 = np.random.default_rng(0)
Ssh = S.copy()
for s_ in ['train', 'val', 'test']:
    ii = np.where(sp == s_)[0]
    Ssh[ii] = S[rng0.permutation(ii)]

MATS = {'esm+obs': np.hstack([esm, OB]),
        'struct': S,
        'obs+struct': np.hstack([OB, S]),
        'esm+obs+struct': np.hstack([esm, OB, S]),
        'esm+obs+struct_shuf': np.hstack([esm, OB, Ssh])}

P = dict(objective='binary', metric='average_precision', learning_rate=0.05, num_leaves=63,
         min_data_in_leaf=100, feature_fraction=0.5, bagging_fraction=0.8, bagging_freq=1,
         verbose=-1, num_threads=8, seed=0, force_row_wise=True)
scores, rec = {}, {'n_rows': int(len(d)), 'n_dropped_no_structure': int(n0 - len(d)),
                   'n_test': int(te.sum()), 'n_test_pos': int(y[te].sum())}
for nm, X in MATS.items():
    m = lgb.train(P, lgb.Dataset(X[tr], label=y[tr]), num_boost_round=2000,
                  valid_sets=[lgb.Dataset(X[va], label=y[va])],
                  callbacks=[lgb.early_stopping(100, verbose=False)])
    pv, pt = m.predict(X[va]), m.predict(X[te])
    scores[nm] = pt
    cand = np.quantile(pv, np.linspace(0.80, 0.9995, 120))
    thr = float(cand[int(np.argmax([f1_score(y[va], (pv >= c).astype(int), zero_division=0)
                                    for c in cand]))])
    hard = (pt >= thr).astype(int)
    wp = [roc_auc_score(g.y, g.s) for _, g in
          pd.DataFrame({'y': y[te], 's': pt, 'g': d.protein.values[te]}).groupby('g')
          if g.y.nunique() == 2]
    rec[nm] = {'auroc': round(float(roc_auc_score(y[te], pt)), 4),
               'auprc': round(float(average_precision_score(y[te], pt)), 4),
               'f1': round(float(f1_score(y[te], hard, zero_division=0)), 4),
               'mcc': round(float(matthews_corrcoef(y[te], hard)), 4),
               'brier': round(float(brier_score_loss(y[te], np.clip(pt, 0, 1))), 4),
               'within_protein_auroc': round(float(np.mean(wp)), 4),
               'best_iteration': int(m.best_iteration)}
    print(f'  {nm}: {rec[nm]}', flush=True)
    if nm == 'esm+obs+struct':
        imp = sorted(zip(MATS[nm].shape[1] * [0] or [], []), key=lambda x: 0)  # placeholder
        g = m.feature_importance('gain')
        tail = {STR[i]: int(g[-len(STR) + i]) for i in range(len(STR))}
        rec['struct_feature_gain'] = tail
        rec['struct_gain_share'] = round(float(sum(tail.values()) / max(g.sum(), 1)), 4)
        print(f'  structural feature gain: {tail} (share {rec["struct_gain_share"]})', flush=True)

cl = d.cluster.astype(str).values[te]
uc = np.unique(cl); bycl = {c: np.where(cl == c)[0] for c in uc}
rng = np.random.default_rng(0)
dr = {k: [] for k in MATS}
yt = y[te]
for _ in range(BOOT):
    pick = rng.choice(uc, len(uc), replace=True)
    ii = np.concatenate([bycl[c] for c in pick])
    if yt[ii].min() == yt[ii].max():
        continue
    for k in MATS:
        dr[k].append(roc_auc_score(yt[ii], scores[k][ii]))
for k in MATS:
    rec[k]['auroc_ci95'] = [round(float(np.percentile(dr[k], 2.5)), 4),
                            round(float(np.percentile(dr[k], 97.5)), 4)]
rec['paired_deltas'] = {}
for a, b in [('esm+obs+struct', 'esm+obs+struct_shuf'), ('esm+obs+struct', 'esm+obs'),
             ('esm+obs+struct_shuf', 'esm+obs'), ('obs+struct', 'esm+obs')]:
    v = np.array(dr[a]) - np.array(dr[b])
    rec['paired_deltas'][f'{a} - {b}'] = {
        'mean': round(float(v.mean()), 4),
        'ci95': [round(float(np.percentile(v, 2.5)), 4), round(float(np.percentile(v, 97.5)), 4)]}
    print(f'  delta {a} - {b}: {rec["paired_deltas"][f"{a} - {b}"]}', flush=True)

res = json.load(open(OUT)) if os.path.exists(OUT) else {}
res[TARGET] = rec
json.dump(res, open(OUT, 'w'), indent=1)
print('wrote', OUT, flush=True)
