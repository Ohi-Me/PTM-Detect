"""Biology or database ascertainment? Two decisive tests of the K/R-spacing association.

RESULTS_LOG.md establishes that local K/R spacing predicts PTM annotation at 0.72-0.82 within protein, that this is not a DeepMVP sampling
artifact, and that it is not detectability. Both remaining explanations fit that evidence:
  BIOLOGY     - K-rich regions are genuine modification hotspots (histone tails, degrons, NLS)
  ASCERTAINMENT - heavily studied regions accumulate more annotations, and geometry correlates with how easily a site is found
Within-protein evaluation removes protein-level study bias but not region-level ascertainment, so these tests separate them directly.

T1 PROSPECTIVE TIME-SPLIT. Train the geometry model on UniProt 2019_01 annotations only. Then, among residues that were UNANNOTATED in 2019_01,
   ask whether it ranks those first annotated by 2026_03 above those still unannotated. Predicting genuinely new discoveries is evidence for
   biology; a null here, with the strong in-sample association, points to ascertainment. Low power (208 new acetyl-K) but the logic is clean and
   the direction of time makes it causal rather than correlational.

T2 EVIDENCE GRADIENT. Among POSITIVES only, does geometry predict how much spectral evidence a site accumulated (n_psm, n_samples)? If geometry
   governs how easily a site is detected rather than whether it is modified, this must be strong. Well powered (98,900 Ub-K sites). A null here
   argues against ascertainment; a strong positive argues for it.

Usage: python ascertain.py <modres_dir> <pa_sites_dir> <proteome_fasta> <cluster_tsv> <out_json>
"""
import sys, os, csv, json
import numpy as np, pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import roc_auc_score
from scipy.stats import spearmanr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vis_pilot import read_fasta, cut_array, features

LEN = ['len_cleaved', 'len_missed', 'obs_cleaved', 'obs_missed', 'before_in_pep']
# UniProt MOD_RES types usable for a time-split. Ubiquitination is recorded as CROSSLNK, not MOD_RES, so it cannot be tested this way.
UP_TYPES = {'acetyl_K': ('K', {'N6-acetyllysine'}),
            'methyl_K': ('K', {'N6-methyllysine', 'N6,N6-dimethyllysine', 'N6,N6,N6-trimethyllysine'}),
            'methyl_R': ('R', {'Omega-N-methylarginine', 'Asymmetric dimethylarginine', 'Symmetric dimethylarginine'})}


def load_modres(path):
    out = {}
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            if r.get('mod'):
                out[(r['acc'], int(r['pos']))] = r['mod']
    return out


def within_protein(y, score, prot):
    df = pd.DataFrame({'y': y, 's': score, 'g': prot}); a = []
    for _, s in df.groupby('g'):
        if s.y.nunique() == 2:
            a.append(roc_auc_score(s.y, s.s))
    return (float(np.mean(a)) if a else None), len(a)


def candidates(seqs, aa_t, prots):
    rows = []
    for p in prots:
        s = seqs.get(p)
        if not s: continue
        c = cut_array(s)
        for i, ch in enumerate(s):
            if ch == aa_t:
                fe = features(s, c, i)
                rows.append((p, i + 1) + tuple(fe[k] for k in LEN))
    return pd.DataFrame(rows, columns=['protein', 'pos'] + LEN)


def main():
    mdir, sdir, fa, cl, out = sys.argv[1:6]
    seqs = read_fasta(fa)
    cm = pd.read_csv(cl, sep='\t', header=None, names=['rep', 'mem'])
    acc = lambda s: s.split('|')[1] if '|' in s else s
    clus = dict(zip(cm.mem.map(acc), cm.rep.map(acc)))
    old = load_modres(os.path.join(mdir, 'human_modres_2019_01.tsv'))
    new = load_modres(os.path.join(mdir, 'human_modres_2026_03.tsv'))
    res = {'T1_time_split': [], 'T2_evidence_gradient': []}

    # ---------- T1 ----------
    for tag, (aa_t, types) in UP_TYPES.items():
        o = {k for k, v in old.items() if v in types}
        n = {k for k, v in new.items() if v in types}
        newly = n - o
        prots = {p for p, _ in (o | n)}
        if len(newly) < 20 or not prots:
            res['T1_time_split'].append(dict(target=tag, n_2019=len(o), n_2026=len(n), n_new=len(newly),
                                             skipped='too few newly annotated sites'))
            continue
        df = candidates(seqs, aa_t, prots)
        key = list(zip(df.protein, df.pos))
        df['y2019'] = [int(k in o) for k in key]
        df['ynew'] = [int(k in newly) for k in key]
        df['cl'] = df.protein.map(clus).fillna(df.protein)
        rng = np.random.default_rng(0)
        cids = df.cl.unique()
        tc = set(rng.choice(cids, max(1, int(0.3 * len(cids))), replace=False))
        trn = df[~df.cl.isin(tc)]
        # test ONLY among residues unannotated in 2019: newly annotated vs still unannotated
        tst = df[df.cl.isin(tc) & (df.y2019 == 0)]
        rec = dict(target=tag, n_2019=len(o), n_2026=len(n), n_new=len(newly),
                   n_train=int(len(trn)), n_test=int(len(tst)), n_new_in_test=int(tst.ynew.sum()))
        if trn.y2019.nunique() == 2 and tst.ynew.nunique() == 2 and tst.ynew.sum() >= 10:
            m = HistGradientBoostingClassifier(max_depth=3, learning_rate=0.1, max_iter=200, random_state=0)
            m.fit(trn[LEN], trn.y2019)                    # trained on 2019 labels only
            p = m.predict_proba(tst[LEN])[:, 1]
            wp, npro = within_protein(tst.ynew.values, p, tst.protein.values)
            rec.update(pooled_auroc_new_vs_unannotated=float(roc_auc_score(tst.ynew, p)),
                       within_protein_auroc=wp, n_proteins=npro)
            # reference: the same model's in-sample strength on 2019 labels in the same held-out clusters
            tst_ref = df[df.cl.isin(tc)]
            pr = m.predict_proba(tst_ref[LEN])[:, 1]
            wr, nr = within_protein(tst_ref.y2019.values, pr, tst_ref.protein.values)
            rec.update(reference_auroc_on_2019_labels=float(roc_auc_score(tst_ref.y2019, pr)),
                       reference_within_protein=wr)
        else:
            rec['skipped'] = 'insufficient positives in held-out clusters'
        res['T1_time_split'].append(rec)
        print('T1', tag, rec.get('pooled_auroc_new_vs_unannotated'), 'ref', rec.get('reference_auroc_on_2019_labels'), flush=True)

    # ---------- T2 ----------
    for src, aa_t, mods in (('acetyl', 'K', ['Acetyl']), ('ubiquitin', 'K', ['GG', 'LRGG']),
                            ('methyl', 'R', ['Methyl', 'Dimethyl', 'Trimethyl']),
                            ('methyl', 'K', ['Methyl', 'Dimethyl', 'Trimethyl'])):
        f = os.path.join(sdir, f'{src}_f.parquet')
        if not os.path.exists(f): continue
        s = pd.read_parquet(f)
        s = s[(s.aa == aa_t) & (s['mod'].isin(mods))]
        if len(s) < 200: continue
        df = candidates(seqs, aa_t, set(s.protein))
        j = s.merge(df, on=['protein', 'pos'], how='inner')
        if len(j) < 200: continue
        rec = dict(target=f'{src}_{aa_t}', n=int(len(j)),
                   median_psm=float(j.n_psm.median()))
        for feat in LEN:
            rho, pv = spearmanr(j[feat], j.n_psm)
            rec[f'spearman_{feat}_vs_npsm'] = [float(rho), float(pv)]
        hi = j.n_psm >= j.n_psm.quantile(0.75)
        lo = j.n_psm <= j.n_psm.quantile(0.25)
        sub = j[hi | lo].copy()
        sub['hi'] = hi[hi | lo].astype(int).values
        sub['cl'] = sub.protein.map(clus).fillna(sub.protein)
        rng = np.random.default_rng(0)
        cids = sub.cl.unique()
        tc = set(rng.choice(cids, max(1, int(0.2 * len(cids))), replace=False))
        trn, tst = sub[~sub.cl.isin(tc)], sub[sub.cl.isin(tc)]
        if trn.hi.nunique() == 2 and tst.hi.nunique() == 2 and len(tst) > 50:
            m = HistGradientBoostingClassifier(max_depth=3, learning_rate=0.1, max_iter=200, random_state=0)
            m.fit(trn[LEN], trn.hi)
            p = m.predict_proba(tst[LEN])[:, 1]
            rec['auroc_high_vs_low_psm'] = float(roc_auc_score(tst.hi, p))
            wp, npro = within_protein(tst.hi.values, p, tst.protein.values)
            rec['within_protein_auroc_high_vs_low_psm'] = wp
            rec['n_proteins'] = npro
        res['T2_evidence_gradient'].append(rec)
        print('T2', rec['target'], rec.get('auroc_high_vs_low_psm'), flush=True)

    json.dump(res, open(out, 'w'), indent=1)
    print('wrote', out, flush=True)


if __name__ == '__main__':
    main()
