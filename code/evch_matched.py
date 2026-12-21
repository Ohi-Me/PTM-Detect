"""Confirmatory control for the evidence-channel test: same proteins, both channels.

The dissociation found in section K (digestion geometry predicts MS-evidenced sites but not
non-MS-evidenced ones) could in principle be a protein-composition artefact: non-MS sites sit in
a handful of intensively studied proteins, histones above all, which are short and K/R-rich, and
geometry might simply be uninformative anywhere in those proteins.

This script removes that explanation. It restricts every comparison to the proteins that carry
at least one non-MS site, and then asks, inside that same protein set, whether geometry predicts
ms_only sites and nonms sites. If geometry still predicts ms_only but not nonms there, the
dissociation is about the evidence channel and not about which proteins the sites live in.

Resampling is over PROTEINS here, not clusters: after restricting to the proteins that carry
non-MS sites there are too few clusters left for a cluster bootstrap to be meaningful, and
protein identity is the confound being controlled.

Usage: evch_matched.py <candidates_dir> <audit_dir> <modres_tsv> <proteome_fasta> <out_json> [boot]
"""
import sys, os, json
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

CDIR, AUD, MODRES, FA, OUT = sys.argv[1:6]
BOOT = int(sys.argv[6]) if len(sys.argv) > 6 else 2000

TYPES = {'acetyl_K': ('K', ['N6-acetyllysine']),
         'methyl_R': ('R', ['Omega-N-methylarginine', 'Asymmetric dimethylarginine',
                            'Symmetric dimethylarginine'])}
MODELS = ['geo', 'obs', 'esm', 'esm+geo', 'esm+obs', 'win']


def boot_ci(y, s, grp, boot):
    ug = np.unique(grp)
    byg = {g: np.where(grp == g)[0] for g in ug}
    rng = np.random.default_rng(0)
    v = []
    for _ in range(boot):
        pick = rng.choice(ug, len(ug), replace=True)
        idx = np.concatenate([byg[g] for g in pick])
        yy = y[idx]
        if yy.min() == yy.max():
            continue
        v.append(roc_auc_score(yy, s[idx]))
    if len(v) < 50:
        return None
    return [round(float(np.percentile(v, 2.5)), 4), round(float(np.percentile(v, 97.5)), 4)]


md = pd.read_csv(MODRES, sep='\t')
md['eco'] = md.eco.fillna('')
md['is_ms'] = md.eco.str.contains('ECO:0007744|ECO:0000244')
md['is_exp'] = md.eco.str.contains('ECO:0000269')

res = {}
for target, (aa, mods) in TYPES.items():
    npz = os.path.join(AUD, f'cmp2_{target}_{target}_preds.npz')
    if not os.path.exists(npz):
        continue
    d = pd.read_parquet(os.path.join(CDIR, f'candidates_{aa}.parquet'))
    d = d[(d[f'inscope_{target}'] == 1) & (d.split == 'test')].reset_index(drop=True)
    z = np.load(npz, allow_pickle=True)
    assert len(z['y']) == len(d) and bool((z['y'].astype(int) == d[f'y_{target}'].values.astype(int)).all()), \
        f'{target}: row misalignment'

    m = md[md['mod'].isin(mods) & (md.aa == aa)]
    ms_only = set(zip(m[m.is_ms & ~m.is_exp].acc, m[m.is_ms & ~m.is_exp].pos.astype(int)))
    nonms = set(zip(m[m.is_exp & ~m.is_ms].acc, m[m.is_exp & ~m.is_ms].pos.astype(int)))
    anyann = set(zip(m.acc, m.pos.astype(int)))

    key = list(zip(d.protein.astype(str), d.pos.astype(int)))
    in_ms = np.array([k in ms_only for k in key])
    in_nm = np.array([k in nonms for k in key])
    neg = np.array([k not in anyann for k in key])
    prot = d.protein.astype(str).values

    keep_prot = set(prot[in_nm])                      # proteins carrying a non-MS site
    inP = np.array([p in keep_prot for p in prot])

    rec = {'n_proteins_restricted_to': len(keep_prot),
           'n_rows_in_those_proteins': int(inP.sum()),
           'n_ms_only_in_those_proteins': int((in_ms & inP).sum()),
           'n_nonms_in_those_proteins': int((in_nm & inP).sum()),
           'n_negatives_in_those_proteins': int((neg & inP).sum())}
    print(f'=== {target}: restricted to {len(keep_prot)} proteins carrying a non-MS site; '
          f'ms_only {rec["n_ms_only_in_those_proteins"]}, nonms {rec["n_nonms_in_those_proteins"]}, '
          f'neg {rec["n_negatives_in_those_proteins"]}', flush=True)

    for chan, pmask in [('ms_only', in_ms & inP), ('nonms', in_nm & inP)]:
        if pmask.sum() < 20:
            rec[chan] = {'n_pos': int(pmask.sum()), 'note': 'underpowered, not evaluated'}
            print(f'  [{chan}] only {int(pmask.sum())} positives, not evaluated', flush=True)
            continue
        sel = pmask | (neg & inP)
        y = pmask[sel].astype(int)
        g = prot[sel]
        out = {'n_pos': int(y.sum()), 'n': int(sel.sum()), 'n_proteins': int(pd.Series(g).nunique())}
        for k in MODELS:
            if k not in z.files:
                continue
            s = z[k].astype(np.float64)[sel]
            wp = [roc_auc_score(gg.y, gg.s) for _, gg in
                  pd.DataFrame({'y': y, 's': s, 'g': g}).groupby('g') if gg.y.nunique() == 2]
            out[k] = {'auroc': round(float(roc_auc_score(y, s)), 4),
                      'auroc_ci95_protein_boot': boot_ci(y, s, g, BOOT),
                      'within_protein_auroc': round(float(np.mean(wp)), 4) if wp else None,
                      'n_proteins_wp': len(wp)}
            print(f'  [{chan}] {k}: {out[k]}', flush=True)
        rec[chan] = out

    if isinstance(rec.get('ms_only'), dict) and isinstance(rec.get('nonms'), dict) \
            and 'note' not in rec['ms_only'] and 'note' not in rec['nonms']:
        rec['auroc_ms_minus_nonms'] = {
            k: round(rec['ms_only'][k]['auroc'] - rec['nonms'][k]['auroc'], 4)
            for k in MODELS if k in rec['ms_only'] and k in rec['nonms']}
        print(f'  SAME-PROTEIN AUROC(ms_only) - AUROC(nonms): {rec["auroc_ms_minus_nonms"]}', flush=True)

    res[target] = rec
    json.dump(res, open(OUT, 'w'), indent=1)

json.dump(res, open(OUT, 'w'), indent=1)
print('wrote', OUT, flush=True)
