"""Paired cluster-bootstrap comparison of our models against the published DeepMVP ensemble
on IDENTICAL rows of our frozen test split.

Inputs (all already on disk; nothing is refitted here):
  results/audit/cmp2_<t>_<t>_preds.npz   our per-row test scores + y, cluster, protein, covsum
  results/audit/dmvp_scores_<t>.npy      DeepMVP ensemble score for the same rows, same order
  results/audit/dmvp_rows_<t>.parquet    protein/pos/cluster/y for those rows (alignment check)
  data/deepmvp/.../<prefix>_training.tsv DeepMVP's own training rows, for the leakage stratum

Row alignment is ASSERTED on y, protein and cluster before any statistic is computed; the script
aborts rather than reporting a comparison between mismatched row sets.

TWO STRATA, because the comparison is not symmetric:
  all     every row of our frozen test split
  unseen  only rows whose exact (protein, pos) does NOT appear in DeepMVP's training file
DeepMVP was fitted on 2019 PTM databases and our test split is cluster-disjoint from OUR training
set, not from theirs. A large share of our test positives sits in their training data, so on the
'all' stratum DeepMVP is scoring sites it has memorised and its number is an optimistic bound.
The 'unseen' stratum removes site-level memorisation; protein-level familiarity remains, so even
there DeepMVP keeps an advantage our model does not have. Neither stratum favours us.

Absence from their training file does NOT mean a site is a negative: their training set is
subsampled to near-balance, so most natural negatives were simply never included. 'unseen' is
therefore a memorisation control, not a clean held-out set for them.

Resampling is over CLUSTERS (MMseqs2 30% identity), not rows, because rows inside a cluster are
not independent. The same bootstrap cluster draw is used for every model in a replicate, so the
deltas are paired.

Usage: paired_dmvp.py <audit_dir> <out_json> [boot] [targets] [deepmvp_all_data_dir]
"""
import sys, os, json
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score, average_precision_score

AUD = sys.argv[1]
OUT = sys.argv[2]
BOOT = int(sys.argv[3]) if len(sys.argv) > 3 else 1000
TARGETS = sys.argv[4].split(',') if len(sys.argv) > 4 else ['acetyl_K', 'ubiquitin_K', 'methyl_K', 'methyl_R']
DDIR = sys.argv[5] if len(sys.argv) > 5 else ''

PREFIX = {'acetyl_K': 'acet_k', 'ubiquitin_K': 'ubi_k', 'methyl_K': 'met_k', 'methyl_R': 'met_r'}
OURS = ['obs', 'esm', 'esm+obs', 'esm+geo', 'geo']
res = json.load(open(OUT)) if os.path.exists(OUT) else {}


def metrics(y, p, prot):
    wp = [roc_auc_score(g.y, g.s) for _, g in
          pd.DataFrame({'y': y, 's': p, 'g': prot}).groupby('g') if g.y.nunique() == 2]
    return {'auroc': round(float(roc_auc_score(y, p)), 4),
            'auprc': round(float(average_precision_score(y, p)), 4),
            'within_protein_auroc': round(float(np.mean(wp)), 4) if wp else None,
            'n_proteins': len(wp)}


for t in TARGETS:
    npz = os.path.join(AUD, f'cmp2_{t}_{t}_preds.npz')
    sc = os.path.join(AUD, f'dmvp_scores_{t}.npy')
    rw = os.path.join(AUD, f'dmvp_rows_{t}.parquet')
    if not (os.path.exists(npz) and os.path.exists(sc) and os.path.exists(rw)):
        print(f'{t}: skip (missing input)', flush=True)
        continue

    z = np.load(npz, allow_pickle=True)
    r = pd.read_parquet(rw)
    d = np.load(sc)
    y = z['y'].astype(int)

    ok = (len(y) == len(r) == len(d)
          and bool((y == r[f'y_{t}'].values).all())
          and bool((z['protein'].astype(str) == r['protein'].astype(str).values).all())
          and bool((z['cluster'].astype(str) == r['cluster'].astype(str).values).all()))
    if not ok:
        print(f'{t}: ABORT - rows do not align between our preds and DeepMVP scores', flush=True)
        res[t] = {'error': 'row misalignment'}
        json.dump(res, open(OUT, 'w'), indent=1)
        continue

    cl = z['cluster'].astype(str)
    prot = z['protein'].astype(str)
    models = {k: z[k].astype(np.float64) for k in OURS if k in z.files}
    models['deepmvp'] = d.astype(np.float64)
    names = list(models)

    strata = {'all': np.ones(len(y), bool)}
    trp = os.path.join(DDIR, f'{PREFIX[t]}_training.tsv') if DDIR else ''
    if trp and os.path.exists(trp):
        tr = pd.read_csv(trp, sep='\t')
        seen = set(zip(tr.protein.astype(str), tr.pos.astype(int)))
        m = np.array([(p, int(q)) not in seen for p, q in zip(r.protein.astype(str), r.pos.astype(int))])
        strata['unseen'] = m
        print(f'{t}: {int((~m).sum())}/{len(m)} test rows ({100*(~m).mean():.1f}%) are in DeepMVP '
              f'training; positives in their training: '
              f'{int(((~m) & (y == 1)).sum())}/{int((y == 1).sum())} '
              f'({100*((~m) & (y == 1)).sum()/max(1,(y == 1).sum()):.1f}%)', flush=True)

    rec = res.get(t, {})
    rec['deepmvp_training_overlap'] = {
        'rows_in_their_training': int((~strata['unseen']).sum()) if 'unseen' in strata else None,
        'positives_in_their_training': int(((~strata['unseen']) & (y == 1)).sum()) if 'unseen' in strata else None,
        'n_rows': int(len(y)), 'n_pos': int((y == 1).sum())}

    for sname, mask in strata.items():
        ys, ps_prot, cs = y[mask], prot[mask], cl[mask]
        if ys.min() == ys.max():
            continue
        point = {k: metrics(ys, models[k][mask], ps_prot) for k in names}
        for k in names:
            print(f'  [{t}/{sname}] {k}: {point[k]}', flush=True)

        uc = np.unique(cs)
        bycl = {c: np.where(cs == c)[0] for c in uc}
        sub = {k: models[k][mask] for k in names}
        rng = np.random.default_rng(0)
        draws = {k: [] for k in names}
        for _ in range(BOOT):
            pick = rng.choice(uc, len(uc), replace=True)
            idx = np.concatenate([bycl[c] for c in pick])
            yy = ys[idx]
            if yy.min() == yy.max():
                continue
            for k in names:
                draws[k].append(roc_auc_score(yy, sub[k][idx]))

        deltas = {}
        for a in OURS:
            if a not in draws:
                continue
            v = np.array(draws[a]) - np.array(draws['deepmvp'])
            deltas[f'{a} - deepmvp'] = {
                'mean': round(float(v.mean()), 4),
                'ci95': [round(float(np.percentile(v, 2.5)), 4), round(float(np.percentile(v, 97.5)), 4)],
                'frac_gt0': round(float((v > 0).mean()), 3)}
            print(f'  [{t}/{sname}] delta {a} - deepmvp: {deltas[f"{a} - deepmvp"]}', flush=True)

        rec[sname] = {'n': int(mask.sum()), 'n_pos': int(ys.sum()), 'n_clusters': int(len(uc)),
                      'boot': BOOT, 'point': point, 'paired_delta_auroc': deltas}
        res[t] = rec
        json.dump(res, open(OUT, 'w'), indent=1)

json.dump(res, open(OUT, 'w'), indent=1)
print('wrote', OUT, flush=True)
