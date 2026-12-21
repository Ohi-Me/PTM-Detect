"""Every published model we could actually run, against ours, on identical rows, all four targets.

Models compared (all are the authors' own released weights, run through their own code):
  ours      lgbm_esm+obs / lgbm_obs / lgbm_esm   -- frozen saved test predictions, nothing refitted
  omnik     OmniK_dense0n released checkpoint    -- acetyl_K, ubiquitin_K, methyl_K (lysine-only)
  compass   COMPASS-PTM best_stage1              -- all four
  claspp    Claspp_forward finalCheckpoint       -- all four
PTMGPT2 is absent on purpose: its repository ships no weights (authors distribute them by email),
and it emits a generated token rather than a score, so it has no probability to rank with.

STRATA, and this is the part that decides what may be claimed:
  all            every aligned row.
  unseen_omnik   exact (protein,pos) absent from OmniK's train+val. Admissible for OmniK only.
  unseen_both    also absent from DeepMVP's training split. The most conservative stratum we can
                 build -- but COMPASS's and CLASPP's own training sites are NOT in hand (their data
                 sits on Zenodo and CLASPP's reviewers noted it was not accessible), so for those
                 two models even this stratum is UNVERIFIED, not proven-unseen. Reported as such.

CLASPP's writer emits 21 fields under a 19-field header, so its columns are read POSITIONALLY from
getlab's order, verified by its own residue gating (R-methylation is exactly 0 at a K site).

Usage: allcmp.py <candidates_dir> <audit_dir> <omnik_ours_run> <omnik_mk_run> <omnik_data> \
                 <deepmvp_train_test> <compass_parquet> <claspp_csv> <claspp_keys> <out_json>
"""
import sys, os, json, glob, re
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score, average_precision_score, f1_score, matthews_corrcoef

(CDIR, AUD, ORUN, OMK, ODATA, DMVP, CPQ, CLCSV, CLKEYS, OUT) = sys.argv[1:11]
BOOT = 1000
TARGETS = {'acetyl_K': 'K', 'ubiquitin_K': 'K', 'methyl_K': 'K', 'methyl_R': 'R'}
OURS = ['lgbm_esm+obs', 'lgbm_obs', 'lgbm_esm']
OMNIK_TASK = {'ubiquitin_K': 0, 'methyl_K': 3, 'acetyl_K': 5}     # predictions_metadata.json order
COMPASS_COL = {'acetyl_K': 'p_Acetylation', 'ubiquitin_K': 'p_Ubiquitination',
               'methyl_K': 'p_Methylation', 'methyl_R': 'p_Methylation'}
CLASPP_IDX = {'ubiquitin_K': 2, 'acetyl_K': 4, 'methyl_R': 8, 'methyl_K': 9}   # getlab() order
DMVP_FILE = {'acetyl_K': 'acetylation_k_train*', 'ubiquitin_K': 'ubiquitination_k_train*',
             'methyl_K': 'methylation_kr_methylation_k_train*',
             'methyl_R': 'methylation_kr_methylation_r_train*'}


def load_omnik(run):
    kf = os.path.join(run, 'feature_store/test/global/site_keys.txt')
    if not os.path.exists(kf):
        return {}
    keys = [l.strip() for l in open(kf)]
    P = np.load(os.path.join(run, 'predictions_probabilities.npy'))
    P = P[np.argsort(np.load(os.path.join(run, 'predictions_indices.npy')))]
    out = {}
    for k, row in zip(keys, P):
        acc, pos = k.rsplit('_', 1)
        out[(acc, int(pos))] = row
    return out


om_big, om_mk = load_omnik(ORUN), load_omnik(OMK)
print(f'OmniK sites: main {len(om_big)}, methyl_K {len(om_mk)}', flush=True)

seen_omnik = set()
for f in ('train.csv', 'val.csv'):
    t = pd.read_csv(os.path.join(ODATA, f), usecols=['uniprot_id', 'position'])
    seen_omnik |= set(zip(t.uniprot_id.astype(str), t.position.astype(int)))

cp = pd.read_parquet(CPQ)
compass = {(p, q): r for p, q, r in zip(cp.protein.astype(str), cp['pos'].astype(int),
                                        cp[list(COMPASS_COL.values())[:1] * 0 + [c for c in cp.columns if c.startswith('p_')]].values)}
CP_ORDER = [c for c in cp.columns if c.startswith('p_')]

kk = pd.read_csv(CLKEYS)
cl_vals = []
with open(CLCSV) as fh:
    next(fh)
    for line in fh:
        parts = line.rstrip('\n').split(',')
        cl_vals.append([float(x) for x in parts[1:]])      # 20 values, positional (header is short)
cl_vals = np.asarray(cl_vals)
assert len(cl_vals) == len(kk), f'CLASPP rows {len(cl_vals)} vs keys {len(kk)}'
assert cl_vals.shape[1] == 20, f'expected 20 CLASPP values, got {cl_vals.shape[1]}'
# gating self-check: R-methylation must be 0 at K sites and K-methylation 0 at R sites
isK = (kk.residue.values == 'K'); isR = (kk.residue.values == 'R')
assert cl_vals[isK, 8].max() == 0 and cl_vals[isR, 9].max() == 0, 'CLASPP column order wrong'
print(f'CLASPP {cl_vals.shape} rows, residue gating verified', flush=True)
claspp = {(p, q): i for i, (p, q) in enumerate(zip(kk.protein.astype(str), kk['pos'].astype(int)))}


def metrics(y, s, prot):
    g = pd.DataFrame({'y': y, 's': s, 'g': prot})
    wp = [roc_auc_score(x.y, x.s) for _, x in g.groupby('g') if x.y.nunique() == 2]
    hard = (s >= np.quantile(s, 1 - y.mean())).astype(int)
    return {'auroc': round(float(roc_auc_score(y, s)), 4),
            'auprc': round(float(average_precision_score(y, s)), 4),
            'f1': round(float(f1_score(y, hard, zero_division=0)), 4),
            'mcc': round(float(matthews_corrcoef(y, hard)), 4),
            'wp_auroc': round(float(np.mean(wp)), 4) if wp else None}


res = {}
for target, aa in TARGETS.items():
    d = pd.read_parquet(os.path.join(CDIR, f'candidates_{aa}.parquet'))
    d = d[(d[f'inscope_{target}'] == 1) & (d.split == 'test')].reset_index(drop=True)
    z = np.load(os.path.join(AUD, f'improve_{target}_{target}_preds.npz'), allow_pickle=True)
    y_all = d[f'y_{target}'].values.astype(int)
    if not (len(d) == len(z['y']) and (y_all == z['y'].astype(int)).all()
            and (d.protein.astype(str).values == z['protein'].astype(str)).all()):
        res[target] = {'error': 'alignment gate failed'}
        print(f'{target}: ALIGNMENT GATE FAILED', flush=True); continue

    pk = list(zip(d.protein.astype(str), d['pos'].astype(int)))
    sc = {m: z[m] for m in OURS if m in z}
    om = om_mk if target == 'methyl_K' else om_big
    if target in OMNIK_TASK and om:
        j = OMNIK_TASK[target]
        sc['omnik'] = np.array([om[k][j] if k in om else np.nan for k in pk])
    ci = CP_ORDER.index(COMPASS_COL[target])
    sc['compass'] = np.array([compass[k][ci] if k in compass else np.nan for k in pk])
    cj = CLASPP_IDX[target]
    sc['claspp'] = np.array([cl_vals[claspp[k], cj] if k in claspp else np.nan for k in pk])

    dm = set()
    for f in glob.glob(os.path.join(DMVP, DMVP_FILE[target])):
        t = pd.read_csv(f, sep='\t')
        dm |= set(zip(t.protein.astype(str), t['pos'].astype(int)))
    uno = np.array([k not in seen_omnik for k in pk])
    ubo = np.array([(k not in seen_omnik) and (k not in dm) for k in pk])
    cov = {m: ~np.isnan(s) for m, s in sc.items()}
    rec = {'n_test_rows': int(len(d)), 'n_pos': int(y_all.sum()),
           'coverage': {m: round(float(c.mean()), 4) for m, c in cov.items()},
           'deepmvp_train_sites': len(dm), 'strata': {}}
    print(f'\n=== {target}: {len(d)} rows, {y_all.sum()} pos | coverage ' +
          ', '.join(f'{m} {c.mean()*100:.1f}%' for m, c in cov.items()), flush=True)

    for sname, smask in [('all', np.ones(len(d), bool)), ('unseen_omnik', uno), ('unseen_both', ubo)]:
        # compare every model on rows ALL of them scored, so the table is strictly like-for-like
        mask = smask.copy()
        for c in cov.values():
            mask &= c
        y = y_all[mask]
        if y.sum() < 20 or y.min() == y.max():
            rec['strata'][sname] = {'skipped': f'{int(y.sum())} positives on {int(mask.sum())} rows'}
            print(f'  [{sname}] skipped: {int(y.sum())} positives', flush=True); continue
        prot = d.protein.astype(str).values[mask]; cl = d.cluster.astype(str).values[mask]
        cell = {'n': int(mask.sum()), 'n_pos': int(y.sum()),
                'prevalence': round(float(y.mean()), 4), 'point': {}}
        for m, s in sc.items():
            cell['point'][m] = metrics(y, s[mask], prot)
        uc = np.unique(cl); bycl = {c: np.where(cl == c)[0] for c in uc}
        rng = np.random.default_rng(0); dr = {m: [] for m in sc}
        for _ in range(BOOT):
            ii = np.concatenate([bycl[c] for c in rng.choice(uc, len(uc), replace=True)])
            if y[ii].min() == y[ii].max():
                continue
            for m, s in sc.items():
                dr[m].append(roc_auc_score(y[ii], s[mask][ii]))
        for m in sc:
            cell['point'][m]['auroc_ci95'] = [round(float(np.percentile(dr[m], 2.5)), 4),
                                              round(float(np.percentile(dr[m], 97.5)), 4)]
        base = np.array(dr['lgbm_esm+obs'])
        cell['paired_ours_minus'] = {}
        for m in sc:
            if m == 'lgbm_esm+obs':
                continue
            v = base - np.array(dr[m])
            cell['paired_ours_minus'][m] = {'mean': round(float(v.mean()), 4),
                                            'ci95': [round(float(np.percentile(v, 2.5)), 4),
                                                     round(float(np.percentile(v, 97.5)), 4)]}
        rec['strata'][sname] = cell
        print(f'  [{sname}] n={cell["n"]} pos={cell["n_pos"]} prev={cell["prevalence"]}', flush=True)
        for m, mm in cell['point'].items():
            print(f'     {m:<14} AUROC {mm["auroc"]:.4f} {mm["auroc_ci95"]} AUPRC {mm["auprc"]:.4f} '
                  f'F1 {mm["f1"]:.4f} MCC {mm["mcc"]:.4f} wp {mm["wp_auroc"]}', flush=True)
        for m, x in cell['paired_ours_minus'].items():
            star = '*' if (x['ci95'][0] > 0 or x['ci95'][1] < 0) else ' '
            print(f'     PAIRED ours - {m:<13} {x["mean"]:+.4f} {x["ci95"]} {star}', flush=True)
    res[target] = rec
    json.dump(res, open(OUT, 'w'), indent=1)
print('\nwrote', OUT, flush=True)
