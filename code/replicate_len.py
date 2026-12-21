"""Does the digestion-geometry association replicate when WE construct the negatives?

Every measurement of the LEN association so far used the DeepMVP benchmark, whose negatives are "same-type residues on the same protein without
MS evidence". If that sampling is itself correlated with peptide geometry, the association is a property of that benchmark, not of biology. Our
PeptideAtlas site tables let us build positives and negatives ourselves and settle it.

Positives: sites from the PeptideAtlas build for the target residue, requiring n_psm >= MIN_PSM (default 2, since 23-42% of sites rest on a
single spectrum and Kalyuzhnyy 2022 ties single-evidence sites to 82-98% site-level FDR).
Negative definitions, run side by side because the choice is exactly what is under test:
  N1 all other target residues in proteins that contain at least one positive
  N2 as N1, restricted to residues observed in the spanning channel (n_spans > 0)
  N3 as N2, additionally restricted to richly observed residues (both channels >= training upper quartile)
If LEN predicts under all three, the association is real and detectability-independent, and local K/R spacing as biology is the leading
explanation. If it collapses under our negatives but holds on DeepMVP's, the finding is about that benchmark's negative construction.

Usage: python replicate_len.py <pa_sites_dir> <proteome_fasta> <cluster_tsv> <coverage_parquet> <out_json> [--min-psm 2]
"""
import sys, os, json, glob
import numpy as np, pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import roc_auc_score
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vis_pilot import read_fasta, cut_array, features

LEN = ['len_cleaved', 'len_missed', 'obs_cleaved', 'obs_missed', 'before_in_pep']
TARGETS = {'acetyl': ('K', ['Acetyl']),
           'ubiquitin': ('K', ['GG', 'LRGG']),
           'methyl_K': ('K', ['Methyl', 'Dimethyl', 'Trimethyl']),
           'methyl_R': ('R', ['Methyl', 'Dimethyl', 'Trimethyl'])}


def within_protein(y, score, prot):
    df = pd.DataFrame({'y': y, 's': score, 'g': prot}); a = []
    for _, s in df.groupby('g'):
        if s.y.nunique() == 2:
            a.append(roc_auc_score(s.y, s.s))
    return (float(np.mean(a)) if a else None), len(a)


def fit_eval(data, rng):
    if data.y.nunique() < 2: return dict(error='single class')
    cids = data.cl.unique()
    tc = set(rng.choice(cids, max(1, int(0.2 * len(cids))), replace=False))
    trn, tst = data[~data.cl.isin(tc)], data[data.cl.isin(tc)]
    if trn.y.nunique() < 2 or tst.y.nunique() < 2 or len(tst) < 50:
        return dict(error='split too small', n_test=int(len(tst)))
    m = HistGradientBoostingClassifier(max_depth=3, learning_rate=0.1, max_iter=200, random_state=0)
    m.fit(trn[LEN], trn.y)
    p = m.predict_proba(tst[LEN])[:, 1]
    wp, npro = within_protein(tst.y.values, p, tst.protein.values)
    return dict(n_train=int(len(trn)), n_test=int(len(tst)), pos_rate=float(data.y.mean()),
                pooled_auroc=float(roc_auc_score(tst.y, p)), within_protein_auroc=wp, n_proteins=npro)


def main():
    sdir, fa, cl, covp, out = sys.argv[1:6]
    min_psm = int(sys.argv[sys.argv.index('--min-psm') + 1]) if '--min-psm' in sys.argv else 2
    rng = np.random.default_rng(0)
    seqs = read_fasta(fa)
    cov = pd.read_parquet(covp)[['protein', 'pos', 'n_cover', 'n_ends_at', 'n_spans']]
    cm = pd.read_csv(cl, sep='\t', header=None, names=['rep', 'mem'])
    acc = lambda s: s.split('|')[1] if '|' in s else s
    clus = dict(zip(cm.mem.map(acc), cm.rep.map(acc)))

    res = []
    for tag, (aa_t, mods) in TARGETS.items():
        src = 'methyl' if tag.startswith('methyl') else tag
        f = os.path.join(sdir, f'{src}_f.parquet')
        if not os.path.exists(f):
            print('missing', f, flush=True); continue
        sites = pd.read_parquet(f)
        sites = sites[(sites.aa == aa_t) & (sites['mod'].isin(mods)) & (sites.n_psm >= min_psm)]
        if not len(sites):
            print('no positives for', tag, flush=True); continue
        pos_keys = set(zip(sites.protein, sites.pos))
        prots = set(sites.protein)

        # every target residue in proteins that contain at least one positive
        rows = []
        for p in prots:
            s = seqs.get(p)
            if not s: continue
            c = cut_array(s)
            for i, ch in enumerate(s):
                if ch != aa_t: continue
                fe = features(s, c, i)
                rows.append((p, i + 1, int((p, i + 1) in pos_keys)) + tuple(fe[k] for k in LEN))
        df = pd.DataFrame(rows, columns=['protein', 'pos', 'y'] + LEN)
        df['cl'] = df.protein.map(clus).fillna(df.protein)
        df = df.merge(cov, on=['protein', 'pos'], how='left')
        df = df[df.n_cover.notna()].copy()

        R = dict(target=tag, residue=aa_t, mods=mods, min_psm=min_psm,
                 n_positives_in_table=int(len(sites)), n_proteins=len(prots),
                 n_candidate_residues=int(len(df)), pos_rate=float(df.y.mean()))
        R['N1_all_residues'] = fit_eval(df, np.random.default_rng(0))
        n2 = df[(df.n_spans > 0) | (df.y == 1)]
        R['N2_observable_negatives'] = fit_eval(n2, np.random.default_rng(0))
        qs, qe = df.n_spans.quantile(0.75), df.n_ends_at.quantile(0.75)
        n3 = df[((df.n_spans >= qs) & (df.n_ends_at >= qe)) | (df.y == 1)]
        R['N3_richly_observed_negatives'] = fit_eval(n3, np.random.default_rng(0))
        R['median_len_cleaved_pos_neg'] = [float(df[df.y == 1].len_cleaved.median()),
                                           float(df[df.y == 0].len_cleaved.median())]
        res.append(R)
        json.dump(res, open(out, 'w'), indent=1)
        print(tag, 'n_pos', len(sites), 'N1', R['N1_all_residues'].get('within_protein_auroc'),
              'N2', R['N2_observable_negatives'].get('within_protein_auroc'),
              'N3', R['N3_richly_observed_negatives'].get('within_protein_auroc'), flush=True)


if __name__ == '__main__':
    main()
