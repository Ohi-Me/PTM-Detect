"""GATE 4b: the SYMMETRIC control -- our model and COMPASS-PTM on THEIR test rows, THEIR labels.

Every comparison so far ran on our candidate rows under our label definition. Section AB showed that
at least 64% of our positives are residues COMPASS was explicitly trained to call negative, so our
margin there cannot be read as model quality. This reverses the asymmetry completely: the rows come
from THEIR test peptides, the labels come from THEIR Sites/PTMs annotation, and both models are
scored on exactly those rows. Nothing about our model is refitted -- its predictions are the frozen
saved test predictions, only the labels attached to them change.

Three gates, any of which can void the result, all enforced rather than assumed:
  1. SPLIT GATE. Only proteins in OUR test split are admitted. A protein in our training clusters
     would hand our model the same advantage section AB accuses COMPASS of enjoying, and the control
     would be worthless in the opposite direction.
  2. CANDIDATE GATE. Only positions inside one of their test peptide spans are admitted, since a
     position they never scored has no label of theirs, positive or negative.
  3. POWER GATE. Section AD sized this at 155 usable acetyl_K and 313 ubiquitin_K positives BEFORE
     the split gate, so the result will be underpowered. The interval is reported and no stratum
     with fewer than 20 positives is scored at all.

Also reported: how far the two label definitions actually disagree on these rows, which is the
quantity sections AB and AA.4 turn on.

Usage: gate4_symmetric.py <compass_stage1_dir> <candidates_dir> <audit_dir> <compass_parquet> <out_json>
"""
import sys, os, json, ast
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score, average_precision_score

STAGE1, CDIR, AUD, CPQ, OUT = sys.argv[1:6]
BOOT = 2000
TARGETS = {'acetyl_K': ('K', 'Acetylation', 'p_Acetylation'),
           'ubiquitin_K': ('K', 'Ubiquitination', 'p_Ubiquitination'),
           'methyl_K': ('K', 'Methylation', 'p_Methylation'),
           'methyl_R': ('R', 'Methylation', 'p_Methylation')}

# their test annotation: labelled triples, and the spans they actually scored
their_site = set()
their_span = {}
t = pd.read_csv(os.path.join(STAGE1, 'test_data.csv'),
                usecols=['Uniprot_ID', 'Start', 'End', 'Sites', 'PTMs'])
for acc, st, en, sites, ptms in t.itertuples(index=False):
    acc = str(acc)
    their_span.setdefault(acc, []).append((int(st), int(en)))
    try:
        ss = ast.literal_eval(sites) if isinstance(sites, str) else []
        pp = ast.literal_eval(ptms) if isinstance(ptms, str) else []
    except (ValueError, SyntaxError):
        continue
    if len(ss) != len(pp):
        continue
    for s_, p_ in zip(ss, pp):
        their_site.add((acc, int(s_), str(p_)))
span = {a: (np.array([x[0] for x in v]), np.array([x[1] for x in v])) for a, v in their_span.items()}
print(f'their test annotation: {len(t)} peptides, {len(span)} accessions, '
      f'{len(their_site)} labelled (site,PTM) triples', flush=True)


def in_their_span(acc, q):
    if acc not in span:
        return False
    st, en = span[acc]
    return bool(((st <= q) & (q <= en)).any())


cp = pd.read_parquet(CPQ)
CP_ORDER = [c for c in cp.columns if c.startswith('p_')]
compass = {(p, q): i for i, (p, q) in enumerate(zip(cp.protein.astype(str), cp['pos'].astype(int)))}
cp_vals = cp[CP_ORDER].values

res = {}
for target, (aa, ptm, pcol) in TARGETS.items():
    d = pd.read_parquet(os.path.join(CDIR, f'candidates_{aa}.parquet'))
    d = d[(d[f'inscope_{target}'] == 1) & (d.split == 'test')].reset_index(drop=True)
    z = np.load(os.path.join(AUD, f'improve_{target}_{target}_preds.npz'), allow_pickle=True)
    # the same alignment gate allcmp.py uses: our saved predictions must line up row for row
    if not (len(d) == len(z['y']) and (d.protein.astype(str).values == z['protein'].astype(str)).all()
            and (d[f'y_{target}'].values.astype(int) == z['y'].astype(int)).all()):
        res[target] = {'error': 'alignment gate failed'}
        print(f'{target}: ALIGNMENT GATE FAILED', flush=True)
        continue
    ours = z['lgbm_esm+obs']

    prot = d.protein.astype(str).values
    pos = d['pos'].astype(int).values
    y_ours = d[f'y_{target}'].values.astype(int)

    # gate 2: inside a span they scored.  (gate 1 is already satisfied -- d is our test split only)
    keep = np.array([in_their_span(p, q) for p, q in zip(prot, pos)])
    # both models must have a score on the row
    has_cp = np.array([(p, q) in compass for p, q in zip(prot, pos)])
    keep &= has_cp & ~np.isnan(ours)

    y_theirs = np.array([(p, q, ptm) in their_site for p, q in zip(prot, pos)]).astype(int)
    rec = {'our_test_rows': int(len(d)),
           'rows_inside_their_scored_spans': int(keep.sum()),
           'their_positives_on_those_rows': int(y_theirs[keep].sum()),
           'our_positives_on_those_rows': int(y_ours[keep].sum()),
           'proteins': int(len(set(prot[keep])))}
    # how far the two label definitions disagree on exactly these rows
    k = keep
    rec['label_agreement'] = {
        'both_positive': int(((y_theirs == 1) & (y_ours == 1) & k).sum()),
        'theirs_only': int(((y_theirs == 1) & (y_ours == 0) & k).sum()),
        'ours_only': int(((y_theirs == 0) & (y_ours == 1) & k).sum()),
        'both_negative': int(((y_theirs == 0) & (y_ours == 0) & k).sum())}
    print(f'\n=== {target}: {int(keep.sum())} rows in our test split inside their scored spans, '
          f'{int(y_theirs[k].sum())} positives by THEIR labels, '
          f'{int(y_ours[k].sum())} by ours, {rec["proteins"]} proteins', flush=True)
    la = rec['label_agreement']
    print(f'    label agreement: both+ {la["both_positive"]}, theirs-only {la["theirs_only"]}, '
          f'ours-only {la["ours_only"]}, both- {la["both_negative"]}', flush=True)

    if y_theirs[k].sum() < 20:
        rec['skipped'] = (f'{int(y_theirs[k].sum())} positives under their labels -- '
                          f'below the 20-positive power gate set in section AD')
        res[target] = rec
        print(f'    SKIPPED: {rec["skipped"]}', flush=True)
        json.dump(res, open(OUT, 'w'), indent=1)
        continue

    sc = {'ours_esm+obs': ours[k],
          'compass': cp_vals[[compass[(p, q)] for p, q in zip(prot[k], pos[k])],
                             CP_ORDER.index(pcol)]}
    yt = y_theirs[k]
    cl = d.cluster.astype(str).values[k]
    rec['under_their_labels'] = {}
    for m, s in sc.items():
        rec['under_their_labels'][m] = {
            'auroc': round(float(roc_auc_score(yt, s)), 4),
            'auprc': round(float(average_precision_score(yt, s)), 4)}
    # for reference, the same rows under OUR labels -- the asymmetry made explicit
    rec['under_our_labels'] = {}
    if y_ours[k].sum() >= 20:
        for m, s in sc.items():
            rec['under_our_labels'][m] = {
                'auroc': round(float(roc_auc_score(y_ours[k], s)), 4),
                'auprc': round(float(average_precision_score(y_ours[k], s)), 4)}

    uc = np.unique(cl); bycl = {c: np.where(cl == c)[0] for c in uc}
    rng = np.random.default_rng(0); dr = {m: [] for m in sc}
    for _ in range(BOOT):
        ii = np.concatenate([bycl[c] for c in rng.choice(uc, len(uc), replace=True)])
        if yt[ii].min() == yt[ii].max():
            continue
        for m, s in sc.items():
            dr[m].append(roc_auc_score(yt[ii], s[ii]))
    for m in sc:
        rec['under_their_labels'][m]['auroc_ci95'] = [
            round(float(np.percentile(dr[m], 2.5)), 4), round(float(np.percentile(dr[m], 97.5)), 4)]
    v = np.array(dr['ours_esm+obs']) - np.array(dr['compass'])
    rec['paired_ours_minus_compass'] = {
        'mean': round(float(v.mean()), 4),
        'ci95': [round(float(np.percentile(v, 2.5)), 4), round(float(np.percentile(v, 97.5)), 4)],
        'n_bootstrap_draws': len(v)}
    for m, mm in rec['under_their_labels'].items():
        print(f'    [THEIR labels] {m:<14} AUROC {mm["auroc"]:.4f} {mm["auroc_ci95"]} '
              f'AUPRC {mm["auprc"]:.4f}', flush=True)
    for m, mm in rec['under_our_labels'].items():
        print(f'    [OUR labels  ] {m:<14} AUROC {mm["auroc"]:.4f} AUPRC {mm["auprc"]:.4f}',
              flush=True)
    p = rec['paired_ours_minus_compass']
    star = 'EXCLUDES ZERO' if (p['ci95'][0] > 0 or p['ci95'][1] < 0) else 'INCLUDES ZERO'
    print(f'    PAIRED ours - compass under THEIR labels: {p["mean"]:+.4f} {p["ci95"]} -> {star}',
          flush=True)
    res[target] = rec
    json.dump(res, open(OUT, 'w'), indent=1)
print('\nwrote', OUT, flush=True)
