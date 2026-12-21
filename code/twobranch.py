"""Two-branch model: neural head on ESM embeddings, boosted trees on observability, score fusion.

Motivated by a measurement, not a preference. Across all four targets the two heads fail in
opposite directions: LightGBM beats the MLP on the 8-dimensional observability block, and loses
badly to it on the 1280-dimensional dense ESM block. A single concatenated head must therefore be
suboptimal for one branch or the other. This fits each branch with the head that suits it and
combines them at the score level.

Four arms, all evaluated on identical rows of the frozen split:
    neural_esm   MLP on ESM embeddings only            (3 seeds, averaged)
    tree_obs     LightGBM on the 8 observability feats  (3 seeds, averaged)
    blend        w*neural + (1-w)*tree, w fitted on VALIDATION by AUPRC
    concat_mlp   MLP on the concatenation               (3 seeds, averaged)

concat_mlp is the incumbent from the frozen comparison, refitted HERE so that the comparison is
seed-matched: the earlier LightGBM runs were single-seed against a 3-seed MLP, which the roadmap
flagged as a blocker for any head-to-head claim. Every arm here gets the same 3 seeds.

The blend weight is the only fitted fusion parameter and it is fitted on validation, never on
test. Thresholds for F1/MCC and the isotonic calibration are likewise validation-only.

Usage: twobranch.py <candidates_dir> <out_json> <target>
"""
import sys, os, json, time
import numpy as np, pandas as pd
from sklearn.metrics import (roc_auc_score, average_precision_score, f1_score,
                             matthews_corrcoef, brier_score_loss)
from sklearn.isotonic import IsotonicRegression

CDIR, OUT, TARGET, STAGE = sys.argv[1:5]   # STAGE: 'mlp' (GPU, rlvr) or 'tree' (CPU, env_tf)
SEEDS = [0, 1, 2]
BOOT = 500
EPOCHS, PATIENCE, BS = 40, 6, 1024
GEO = ['len_cleaved', 'len_missed', 'obs_cleaved', 'obs_missed', 'before_in_pep', 'loglen', 'relpos']
COV = ['n_cover', 'n_ends_at', 'n_spans']
aa = 'R' if TARGET.endswith('_R') else 'K'
MID = OUT.replace('.json', f'_{TARGET}_mlp.npz')   # handoff between the two stages

# No single environment here has both torch+CUDA and lightgbm: the shared rlvr env has torch,
# env_tf has lightgbm, and adding a package to the shared env would affect the other projects that
# use it. So the branches are fitted in separate stages and meet through MID.
if STAGE == 'mlp':
    import torch, torch.nn as nn
    dev = 'cuda' if torch.cuda.is_available() else 'cpu'
    print('device', dev, flush=True)
else:
    import lightgbm as lgb

d = pd.read_parquet(os.path.join(CDIR, f'candidates_{aa}.parquet'))
d = d[d[f'inscope_{TARGET}'] == 1].reset_index(drop=True)
y = d[f'y_{TARGET}'].values.astype(np.float32)
sp = d.split.values
tr, va, te = sp == 'train', sp == 'val', sp == 'test'
print(f'{TARGET}: train {tr.sum()} val {va.sum()} test {te.sum()}, pos {int(y.sum())}', flush=True)

idx = pd.read_parquet(os.path.join(CDIR, f'esm_{aa}_index.parquet'))
key = {(p, int(q)): int(r) for p, q, r in zip(idx.protein, idx.pos, idx.row)}
rows = np.array([key[(p, int(q))] for p, q in zip(d.protein, d['pos'])])
if STAGE == 'mlp':
    E = np.load(os.path.join(CDIR, f'esm_{aa}.f16.npy'), mmap_mode='r')
    esm = np.asarray(E[rows], dtype=np.float32)
    del E
obs = np.hstack([d[GEO].values, d[COV].values]).astype(np.float32)
mu, sd = obs[tr].mean(0), obs[tr].std(0) + 1e-6
obs_n = (obs - mu) / sd                      # standardised for the MLP; trees are scale-free


def fit_mlp(X, seed):
    # Defined inside the function because the 'tree' stage runs in an environment without torch,
    # and a module-level subclass of nn.Module would be evaluated there too and raise NameError.
    class Head(nn.Module):
        def __init__(s, dim, hidden=512, p=0.3):
            super().__init__()
            s.net = nn.Sequential(nn.Linear(dim, hidden), nn.ReLU(), nn.Dropout(p),
                                  nn.Linear(hidden, hidden // 2), nn.ReLU(), nn.Dropout(p),
                                  nn.Linear(hidden // 2, 1))

        def forward(s, x):
            return s.net(x).squeeze(-1)

    torch.manual_seed(seed); np.random.seed(seed)
    Xtr = torch.tensor(X[tr]); ytr = torch.tensor(y[tr])
    Xva = torch.tensor(X[va]).to(dev); Xte = torch.tensor(X[te]).to(dev)
    m = Head(X.shape[1]).to(dev)
    opt = torch.optim.AdamW(m.parameters(), lr=1e-3, weight_decay=1e-4)
    pw = torch.tensor([(1 - y[tr].mean()) / max(y[tr].mean(), 1e-6)]).to(dev)
    lossf = nn.BCEWithLogitsLoss(pos_weight=pw)
    best, bad, bstate = -1, 0, None
    n = len(Xtr)
    for ep in range(EPOCHS):
        m.train()
        perm = torch.randperm(n)
        for i in range(0, n, BS):
            b = perm[i:i + BS]
            opt.zero_grad()
            loss = lossf(m(Xtr[b].to(dev)), ytr[b].to(dev))
            loss.backward(); opt.step()
        m.eval()
        with torch.no_grad():
            pv = torch.sigmoid(m(Xva)).cpu().numpy()
        ap = average_precision_score(y[va], pv)
        if ap > best:
            best, bad = ap, 0
            bstate = {k: v.detach().clone() for k, v in m.state_dict().items()}
        else:
            bad += 1
            if bad >= PATIENCE:
                break
    m.load_state_dict(bstate); m.eval()
    with torch.no_grad():
        return (torch.sigmoid(m(Xva)).cpu().numpy(),
                torch.sigmoid(m(Xte)).cpu().numpy(), best)


def fit_lgbm(X, seed):
    p = dict(objective='binary', metric='average_precision', learning_rate=0.05,
             num_leaves=63, min_data_in_leaf=100, feature_fraction=0.8,
             bagging_fraction=0.8, bagging_freq=1, verbose=-1, num_threads=8,
             seed=seed, force_row_wise=True)
    m = lgb.train(p, lgb.Dataset(X[tr], label=y[tr]), num_boost_round=3000,
                  valid_sets=[lgb.Dataset(X[va], label=y[va])],
                  callbacks=[lgb.early_stopping(100, verbose=False)])
    return m.predict(X[va]), m.predict(X[te]), m.best_iteration


V, T = {}, {}
t0 = time.time()

if STAGE == 'mlp':
    for nm, X in [('neural_esm', esm), ('concat_mlp', np.hstack([esm, obs_n]))]:
        pv = np.zeros(int(va.sum())); pt = np.zeros(int(te.sum()))
        for sd_ in SEEDS:
            a_, b_, bv = fit_mlp(X, sd_)
            pv += a_ / len(SEEDS); pt += b_ / len(SEEDS)
            print(f'  {nm} seed {sd_}: val AUPRC {bv:.4f} ({time.time()-t0:.0f}s)', flush=True)
        V[nm], T[nm] = pv, pt
    np.savez_compressed(MID, **{f'val_{k}': V[k] for k in V},
                             **{f'test_{k}': T[k] for k in T})
    print('stage mlp done, wrote', MID, flush=True)
    sys.exit(0)

z = np.load(MID)
for k in ('neural_esm', 'concat_mlp'):
    V[k], T[k] = z[f'val_{k}'], z[f'test_{k}']
pv = np.zeros(int(va.sum())); pt = np.zeros(int(te.sum()))
for sd_ in SEEDS:
    a_, b_, bi = fit_lgbm(obs, sd_)
    pv += a_ / len(SEEDS); pt += b_ / len(SEEDS)
    print(f'  tree_obs seed {sd_}: best_iter {bi}', flush=True)
V['tree_obs'], T['tree_obs'] = pv, pt

ws = np.linspace(0, 1, 21)
aps = [average_precision_score(y[va], w * V['neural_esm'] + (1 - w) * V['tree_obs']) for w in ws]
w = float(ws[int(np.argmax(aps))])
V['blend'] = w * V['neural_esm'] + (1 - w) * V['tree_obs']
T['blend'] = w * T['neural_esm'] + (1 - w) * T['tree_obs']
print(f'  blend weight w={w:.2f} (val AUPRC {max(aps):.4f})', flush=True)

yte, cl = y[te].astype(int), d.cluster.astype(str).values[te]
prot = d.protein.values[te]
np.savez_compressed(OUT.replace('.json', '_preds.npz'), y=yte, cluster=cl.astype(str),
                    protein=prot.astype(str), **{f'test_{k}': v for k, v in T.items()})

res = json.load(open(OUT)) if os.path.exists(OUT) else {}
rec = {'blend_weight': w, 'n_test': int(te.sum()), 'n_pos': int(yte.sum()), 'seeds': SEEDS}


def ece(yt, p, bins=10):
    e = 0.0
    ed = np.linspace(0, 1, bins + 1)
    for i in range(bins):
        m = (p >= ed[i]) & (p <= ed[i + 1] if i == bins - 1 else p < ed[i + 1])
        if m.sum():
            e += m.sum() / len(yt) * abs(yt[m].mean() - p[m].mean())
    return round(float(e), 4)


for k in T:
    cand = np.quantile(V[k], np.linspace(0.80, 0.9995, 120))
    thr = float(cand[int(np.argmax([f1_score(y[va].astype(int), (V[k] >= c).astype(int),
                                             zero_division=0) for c in cand]))])
    hard = (T[k] >= thr).astype(int)
    iso = IsotonicRegression(out_of_bounds='clip').fit(V[k], y[va])
    wp = [roc_auc_score(g.y, g.s) for _, g in
          pd.DataFrame({'y': yte, 's': T[k], 'g': prot}).groupby('g') if g.y.nunique() == 2]
    rec[k] = {'auroc': round(float(roc_auc_score(yte, T[k])), 4),
              'auprc': round(float(average_precision_score(yte, T[k])), 4),
              'f1': round(float(f1_score(yte, hard, zero_division=0)), 4),
              'mcc': round(float(matthews_corrcoef(yte, hard)), 4),
              'brier': round(float(brier_score_loss(yte, np.clip(T[k], 0, 1))), 4),
              'ece_raw': ece(yte, T[k]), 'ece_isotonic': ece(yte, iso.predict(T[k])),
              'within_protein_auroc': round(float(np.mean(wp)), 4), 'n_proteins': len(wp)}
    print(f'  {k}: {rec[k]}', flush=True)

uc = np.unique(cl); bycl = {c: np.where(cl == c)[0] for c in uc}
rng = np.random.default_rng(0)
dr = {k: [] for k in T}
for _ in range(BOOT):
    pick = rng.choice(uc, len(uc), replace=True)
    ii = np.concatenate([bycl[c] for c in pick])
    if yte[ii].min() == yte[ii].max():
        continue
    for k in T:
        dr[k].append(roc_auc_score(yte[ii], T[k][ii]))
for k in T:
    rec[k]['auroc_ci95'] = [round(float(np.percentile(dr[k], 2.5)), 4),
                            round(float(np.percentile(dr[k], 97.5)), 4)]
rec['paired_deltas'] = {}
for a, b in [('blend', 'concat_mlp'), ('blend', 'neural_esm'), ('blend', 'tree_obs'),
             ('concat_mlp', 'neural_esm')]:
    v = np.array(dr[a]) - np.array(dr[b])
    rec['paired_deltas'][f'{a} - {b}'] = {
        'mean': round(float(v.mean()), 4),
        'ci95': [round(float(np.percentile(v, 2.5)), 4), round(float(np.percentile(v, 97.5)), 4)]}
    print(f'  delta {a} - {b}: {rec["paired_deltas"][f"{a} - {b}"]}', flush=True)
res[TARGET] = rec
json.dump(res, open(OUT, 'w'), indent=1)
print('wrote', OUT, flush=True)
