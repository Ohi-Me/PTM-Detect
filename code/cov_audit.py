"""Audit DeepMVP benchmark labels against MEASURED PeptideAtlas residue observability.

Replaces the modelled detectability window g(L) of PREREG2.md with directly observed evidence:
  n_ends_at > 0  -> a peptide ENDING at the residue was identified  (cleaved / unmodified-compatible channel observed)
  n_spans   > 0  -> a peptide SPANNING the residue was identified   (missed-cleavage channel observed; the channel a modified K/R needs)

Q1 (assumption-free): of residues the benchmark labels NEGATIVE, what fraction were never observed in the channel where a modification would
    have had to appear? Those negatives are uninformative - absence of evidence where evidence could not have appeared.
Q2 (contaminated, reported with the caveat): does measured asymmetry separate positives from negatives? If the global PeptideAtlas build
    contains PTM-enriched datasets, a modified peptide's stripped sequence itself creates the spanning evidence, inflating positives. The
    companion overlap check quantifies that; Q2 is reported so the two can be compared, not as a clean result.
Q3 (the point): does restricting negatives to OBSERVABLE ones shrink the digestion-geometry shortcut measured in RESULTS_LOG.md? A measurement
    artifact must shrink; biology need not.

Usage: python cov_audit.py <train_test_dir> <fasta> <cluster_tsv> <coverage_parquet> <out_json>
"""
import sys, os, re, json, glob
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
from sklearn.ensemble import HistGradientBoostingClassifier
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vis_pilot import read_fasta, build

LEN = ['len_cleaved', 'len_missed', 'obs_cleaved', 'obs_missed', 'before_in_pep']


def within_protein(y, score, prot):
    df = pd.DataFrame({'y': y, 's': score, 'g': prot}); a = []
    for _, s in df.groupby('g'):
        if s.y.nunique() == 2:
            a.append(roc_auc_score(s.y, s.s))
    return (float(np.mean(a)) if a else None), len(a)


def main():
    d, fa, cl, covp, out = sys.argv[1:6]
    rng = np.random.default_rng(0)
    seqs = read_fasta(fa)
    cov = pd.read_parquet(covp)
    # keep only the count columns: 'aa' also exists in the benchmark frame and would collide on join
    cov = cov[['protein', 'pos', 'n_cover', 'n_ends_at', 'n_spans']].set_index(['protein', 'pos'])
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

        # digestion features, aligned by the keep mask so no silent misalignment can occur
        cuts = {}
        F, keep, bad = build(al, seqs, cuts)
        al = al[keep].reset_index(drop=True)
        for c in LEN:
            al[c] = F[c].values

        j = al.join(cov, on=['protein', 'pos'])
        matched = j.n_cover.notna()
        R = dict(ptm=name, n_sites=int(len(al)), n_dropped_by_feature_build=int(bad),
                 n_matched_to_coverage=int(matched.sum()), frac_matched=float(matched.mean()),
                 pos_rate=float(al.y.mean()))
        j = j[matched].copy()
        for k in ['n_cover', 'n_ends_at', 'n_spans']:
            j[k] = j[k].astype(int)

        pos, neg = j.y == 1, j.y == 0
        for lbl, m in (('Q1_negatives', neg), ('Q1_positives', pos)):
            R[lbl] = dict(n=int(m.sum()),
                          frac_never_covered=float((j.loc[m, 'n_cover'] == 0).mean()),
                          frac_no_spanning_peptide=float((j.loc[m, 'n_spans'] == 0).mean()),
                          frac_no_ending_peptide=float((j.loc[m, 'n_ends_at'] == 0).mean()))

        A_meas = (j.n_spans > 0).astype(float) - (j.n_ends_at > 0).astype(float)
        wp, npro = within_protein(j.y.values, A_meas.values, j.protein.values)
        R['Q2_measured_asymmetry'] = dict(
            within_protein_auroc=wp, n_proteins=npro,
            pooled_auroc=float(roc_auc_score(j.y, A_meas)) if j.y.nunique() == 2 else None,
            caveat='inflated if the global build contains PTM-enriched datasets; see pa_overlap check')

        cids = j.cl.unique()
        test_c = set(rng.choice(cids, max(1, int(0.2 * len(cids))), replace=False))
        trn, tst = j[~j.cl.isin(test_c)], j[j.cl.isin(test_c)]
        q3 = dict(n_train=int(len(trn)), n_test=int(len(tst)))
        if trn.y.nunique() == 2 and len(tst) and tst.y.nunique() == 2:
            mdl = HistGradientBoostingClassifier(max_depth=3, learning_rate=0.1, max_iter=200, random_state=0)
            mdl.fit(trn[LEN], trn.y)
            p = mdl.predict_proba(tst[LEN])[:, 1]
            w_all, n_all = within_protein(tst.y.values, p, tst.protein.values)
            obs = (tst.n_spans > 0).values
            yv = tst.y.values
            keep2 = obs | (yv == 1)                     # keep all positives, drop unobservable negatives
            w_m, n_m = within_protein(yv[keep2], p[keep2], tst.protein.values[keep2])
            q3.update(len_wp_auroc_all_negatives=w_all, n_proteins_all=n_all,
                      len_wp_auroc_observable_negatives=w_m, n_proteins_matched=n_m,
                      delta=None if (w_all is None or w_m is None) else float(w_m - w_all),
                      frac_negatives_dropped=float(((~obs) & (yv == 0)).sum() / max(1, int((yv == 0).sum()))))
        R['Q3_shortcut_on_matched_negatives'] = q3
        res.append(R)
        json.dump(res, open(out, 'w'), indent=1)
        print('done', name, flush=True)


if __name__ == '__main__':
    main()
