"""Head-to-head: OmniK's released checkpoint against our models, on identical rows.

OmniK was reproduced to per-task Spearman >= 0.9995 against its own reference (RESULTS_LOG section
Y), so its scores here are trustworthy for rank-based metrics.

The comparison is stratified, because section V2 showed 88.0% of our acetyl_K and 84.5% of our
ubiquitin_K test positives are exact sites in OmniK's training data:
    all     every aligned row. For OmniK this cell is memorisation-inflated and is reported only
            for completeness; it is NOT evidence about generalisation.
    unseen  rows whose exact (protein, pos) is absent from OmniK's train.csv and val.csv. This is
            the only admissible cell.

Our scores are the frozen, already-saved test predictions, so nothing is refitted and nothing can
leak. A hard alignment gate runs before any statistic: identical row count, identical labels,
identical protein and cluster strings. If it fails the target is skipped rather than reported.

Usage: omnik_cmp.py <candidates_dir> <audit_dir> <omnik_run_dir> <omnik_data_dir> <out_json>
"""
import sys, os, json
import numpy as np, pandas as pd
from sklearn.metrics import (roc_auc_score, average_precision_score, f1_score,
                             matthews_corrcoef)

CDIR, AUD, ORUN, ODATA, OUT = sys.argv[1:6]
BOOT = 1000
TASKIDX = {'ubiquitin_K': 0, 'acetyl_K': 5}          # from predictions_metadata.json task order
OURS = {'acetyl_K': ('improve_acetyl_K_acetyl_K_preds.npz', ['lgbm_esm+obs', 'lgbm_obs', 'lgbm_esm']),
        'ubiquitin_K': ('improve_ubiquitin_K_ubiquitin_K_preds.npz', ['lgbm_esm+obs', 'lgbm_obs', 'lgbm_esm'])}

keys = [l.strip() for l in open(os.path.join(ORUN, 'feature_store/test/global/site_keys.txt'))]
P = np.load(os.path.join(ORUN, 'predictions_probabilities.npy'))
idx = np.load(os.path.join(ORUN, 'predictions_indices.npy'))
order = np.argsort(idx)                               # restore site_keys order
P = P[order]
assert len(keys) == len(P), 'site_keys and probabilities disagree'
omnik = {}
for k, row in zip(keys, P):
    acc, pos = k.rsplit('_', 1)
    omnik[(acc, int(pos))] = row
print(f'OmniK scores for {len(omnik)} sites', flush=True)

seen = set()
for f in ('train.csv', 'val.csv'):
    t = pd.read_csv(os.path.join(ODATA, f), usecols=['uniprot_id', 'position'])
    seen |= set(zip(t.uniprot_id.astype(str), t.position.astype(int)))
print(f'OmniK train+val sites: {len(seen)}', flush=True)


def metrics(y, s, prot):
    wp = [roc_auc_score(g.y, g.s) for _, g in
          pd.DataFrame({'y': y, 's': s, 'g': prot}).groupby('g') if g.y.nunique() == 2]
    thr = np.quantile(s, 1 - y.mean())                # threshold at the known positive rate
    hard = (s >= thr).astype(int)
    return {'auroc': round(float(roc_auc_score(y, s)), 4),
            'auprc': round(float(average_precision_score(y, s)), 4),
            'f1': round(float(f1_score(y, hard, zero_division=0)), 4),
            'mcc': round(float(matthews_corrcoef(y, hard)), 4),
            'within_protein_auroc': round(float(np.mean(wp)), 4), 'n_proteins': len(wp)}


res = json.load(open(OUT)) if os.path.exists(OUT) else {}
for target, (npz, models) in OURS.items():
    aa = 'K'
    d = pd.read_parquet(os.path.join(CDIR, f'candidates_{aa}.parquet'))
    d = d[(d[f'inscope_{target}'] == 1) & (d.split == 'test')].reset_index(drop=True)
    z = np.load(os.path.join(AUD, npz), allow_pickle=True)
    yz = z['y'].astype(int)

    # hard alignment gate: our saved predictions must describe exactly these rows
    ok = (len(d) == len(yz)
          and bool((d[f'y_{target}'].values.astype(int) == yz).all())
          and bool((d.protein.astype(str).values == z['protein'].astype(str)).all())
          and bool((d.cluster.astype(str).values == z['cluster'].astype(str)).all()))
    if not ok:
        res[target] = {'error': 'alignment gate failed'}
        print(f'{target}: ALIGNMENT GATE FAILED, skipping', flush=True)
        continue

    pk = list(zip(d.protein.astype(str), d['pos'].astype(int)))
    have = np.array([k in omnik for k in pk])
    sc = {m: z[m] for m in models if m in z}
    sc['omnik'] = np.array([omnik[k][TASKIDX[target]] if k in omnik else np.nan for k in pk])

    rec = {'n_test_rows': int(len(d)), 'n_scored_by_omnik': int(have.sum()),
           'omnik_coverage': round(float(have.mean()), 4), 'strata': {}}
    print(f'=== {target}: {len(d)} test rows, OmniK scored {int(have.sum())} '
          f'({100*have.mean():.1f}%)', flush=True)

    unseen = np.array([k not in seen for k in pk])
    for sname, mask in [('all', have), ('unseen', have & unseen)]:
        y = d[f'y_{target}'].values.astype(int)[mask]
        if y.sum() < 20 or y.min() == y.max():
            rec['strata'][sname] = {'skipped': f'{int(y.sum())} positives'}
            continue
        prot = d.protein.astype(str).values[mask]
        cl = d.cluster.astype(str).values[mask]
        cell = {'n': int(mask.sum()), 'n_pos': int(y.sum()),
                'prevalence': round(float(y.mean()), 4), 'point': {}}
        for m, s in sc.items():
            cell['point'][m] = metrics(y, s[mask], prot)
        uc = np.unique(cl); bycl = {c: np.where(cl == c)[0] for c in uc}
        rng = np.random.default_rng(0)
        dr = {m: [] for m in sc}
        for _ in range(BOOT):
            pick = rng.choice(uc, len(uc), replace=True)
            ii = np.concatenate([bycl[c] for c in pick])
            if y[ii].min() == y[ii].max():
                continue
            for m, s in sc.items():
                dr[m].append(roc_auc_score(y[ii], s[mask][ii]))
        for m in sc:
            cell['point'][m]['auroc_ci95'] = [round(float(np.percentile(dr[m], 2.5)), 4),
                                              round(float(np.percentile(dr[m], 97.5)), 4)]
        cell['paired_vs_omnik'] = {}
        for m in sc:
            if m == 'omnik':
                continue
            v = np.array(dr[m]) - np.array(dr['omnik'])
            cell['paired_vs_omnik'][f'{m} - omnik'] = {
                'mean': round(float(v.mean()), 4),
                'ci95': [round(float(np.percentile(v, 2.5)), 4),
                         round(float(np.percentile(v, 97.5)), 4)]}
        rec['strata'][sname] = cell
        print(f'  [{sname}] n={cell["n"]} pos={cell["n_pos"]} prev={cell["prevalence"]}', flush=True)
        for m, mm in cell['point'].items():
            print(f'     {m:<14} AUROC {mm["auroc"]:.4f} {mm["auroc_ci95"]} AUPRC {mm["auprc"]:.4f} '
                  f'F1 {mm["f1"]:.4f} MCC {mm["mcc"]:.4f} wp {mm["within_protein_auroc"]:.4f}',
                  flush=True)
        for a, x in cell['paired_vs_omnik'].items():
            print(f'     PAIRED {a}: {x["mean"]:+.4f} {x["ci95"]}', flush=True)
    res[target] = rec
    json.dump(res, open(OUT, 'w'), indent=1)
print('wrote', OUT, flush=True)
