"""Decide whether the digestion-geometry shortcut acts THROUGH measurement, or is confounded with biology.

Context: RESULTS_LOG.md records that five digestion-geometry features (LEN) reach within-protein AUROC 0.829 for acetyl-K on protein-disjoint
clusters. My hypothesis was that this is a measurement artifact. The first test of that (drop negatives with no spanning peptide) barely moved
the AUROC (-0.004 for acetyl-K), but it only removed the 10-24% most extreme cases, so it is a weak test of mediation.

This is the proper test. If measurement mediates the association, then conditioning on what was ACTUALLY OBSERVED must attenuate it:
  M1 LEN only                      - the shortcut as measured so far
  M2 measured coverage only        - how much the observation counts alone predict the label
  M3 LEN + measured coverage       - if LEN adds nothing over coverage, measurement explains it
  M4 LEN only, restricted to RICHLY OBSERVED residues (both channels in the top quartile of counts) - here detectability is near-saturated,
     so a measurement artifact should largely vanish; biology should not.
Reading: if M4 stays close to M1, the shortcut is NOT a detectability artifact and the measurement claim must be dropped. Local K/R density is
then the leading alternative explanation, and it is biologically meaningful for acetylation and ubiquitination (K-rich degrons, histone tails,
NLS), which would make the feature informative rather than spurious.

Usage: python mediation.py <train_test_dir> <fasta> <cluster_tsv> <coverage_parquet> <out_json>
"""
import sys, os, re, json, glob
import numpy as np, pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import roc_auc_score
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vis_pilot import read_fasta, build

LEN = ['len_cleaved', 'len_missed', 'obs_cleaved', 'obs_missed', 'before_in_pep']
COV = ['n_cover', 'n_ends_at', 'n_spans']


def within_protein(y, score, prot):
    df = pd.DataFrame({'y': y, 's': score, 'g': prot}); a = []
    for _, s in df.groupby('g'):
        if s.y.nunique() == 2:
            a.append(roc_auc_score(s.y, s.s))
    return (float(np.mean(a)) if a else None), len(a)


def fit_eval(trn, tst, cols):
    if trn.y.nunique() < 2 or tst.y.nunique() < 2 or len(tst) < 30:
        return None, 0, None
    m = HistGradientBoostingClassifier(max_depth=3, learning_rate=0.1, max_iter=200, random_state=0)
    m.fit(trn[cols], trn.y)
    p = m.predict_proba(tst[cols])[:, 1]
    wp, npro = within_protein(tst.y.values, p, tst.protein.values)
    return wp, npro, float(roc_auc_score(tst.y, p))


def main():
    d, fa, cl, covp, out = sys.argv[1:6]
    rng = np.random.default_rng(0)
    seqs = read_fasta(fa)
    cov = pd.read_parquet(covp)[['protein', 'pos'] + COV].set_index(['protein', 'pos'])
    cm = pd.read_csv(cl, sep='\t', header=None, names=['rep', 'mem'])
    acc = lambda s: s.split('|')[1] if '|' in s else s
    clus = dict(zip(cm.mem.map(acc), cm.rep.map(acc)))

    pairs = {}
    for f in sorted(glob.glob(os.path.join(d, '*.tsv'))):
        m = re.match(r'(.+?)_(train|test)(?:_data)?\.tsv$', os.path.basename(f))
        if m: pairs.setdefault(m.group(1), {})[m.group(2)] = f

    res = []
    for name, v in sorted(pairs.items()):
        tr, te = pd.read_csv(v['train'], sep='\t'), pd.read_csv(v['test'], sep='\t')
        al = pd.concat([tr, te], ignore_index=True).drop_duplicates(['protein', 'pos']).reset_index(drop=True)
        al['cl'] = al.protein.map(clus).fillna(al.protein)
        cuts = {}
        F, keep, bad = build(al, seqs, cuts)
        al = al[keep].reset_index(drop=True)
        for c in LEN:
            al[c] = F[c].values
        al = al.join(cov, on=['protein', 'pos'])
        al = al[al.n_cover.notna()].copy()
        for c in COV:
            al[c] = al[c].astype(float)

        cids = al.cl.unique()
        tc = set(rng.choice(cids, max(1, int(0.2 * len(cids))), replace=False))
        trn, tst = al[~al.cl.isin(tc)], al[al.cl.isin(tc)]

        R = dict(ptm=name, n=int(len(al)), n_test=int(len(tst)), pos_rate=float(al.y.mean()))
        for lbl, cols in (('M1_len_only', LEN), ('M2_coverage_only', COV), ('M3_len_plus_coverage', LEN + COV)):
            wp, npro, pooled = fit_eval(trn, tst, cols)
            R[lbl] = dict(within_protein_auroc=wp, n_proteins=npro, pooled_auroc=pooled)

        # M4: richly observed residues only (both channels at or above the training-set upper quartile)
        q_s = trn.n_spans.quantile(0.75); q_e = trn.n_ends_at.quantile(0.75)
        rich_tr = trn[(trn.n_spans >= q_s) & (trn.n_ends_at >= q_e)]
        rich_te = tst[(tst.n_spans >= q_s) & (tst.n_ends_at >= q_e)]
        wp, npro, pooled = fit_eval(rich_tr, rich_te, LEN)
        R['M4_len_only_richly_observed'] = dict(
            within_protein_auroc=wp, n_proteins=npro, pooled_auroc=pooled,
            q75_spans=float(q_s), q75_ends_at=float(q_e),
            n_train=int(len(rich_tr)), n_test=int(len(rich_te)),
            frac_of_test_retained=float(len(rich_te) / max(1, len(tst))))
        a1 = R['M1_len_only']['within_protein_auroc']; a4 = wp
        R['attenuation_M1_minus_M4'] = None if (a1 is None or a4 is None) else float(a1 - a4)

        # how much of LEN is just local K/R crowding
        R['corr_len_cleaved_vs_spans'] = float(np.corrcoef(al.len_cleaved, al.n_spans)[0, 1])
        R['median_len_cleaved_pos_neg'] = [float(al[al.y == 1].len_cleaved.median()), float(al[al.y == 0].len_cleaved.median())]
        res.append(R)
        json.dump(res, open(out, 'w'), indent=1)
        print('done', name, 'M1', R['M1_len_only']['within_protein_auroc'], 'M4', a4, flush=True)


if __name__ == '__main__':
    main()
