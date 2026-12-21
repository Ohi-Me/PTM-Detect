"""Audit 2: within-protein evaluation, feature-group split, repeated permutation control (protein-cluster re-split with its own seed-0 draw; the held-out clusters therefore differ from bench_audit.py, which doubles as a robustness check).

Usage: python bench_audit2.py <train_test_dir> <fasta> <mmseqs_cluster_tsv> <out_json> [n_perm=20]
Reports per PTM on the held-out CLUSTER test split:
  class_composition: fraction of TRAIN/TEST proteins that are single-class; mean |pos_frac - 0.5| per protein
  pooled AUROC and macro WITHIN-PROTEIN AUROC (equal weight per protein having both classes; this removes every protein-level confound)
  feature groups: LEN (peptide-length visibility only), MOTIF (K/R flank/adjacency/proline only), V1 (all digestion), V2 (V1 + log length + relpos)
  window one-hot LR; position-only (relpos) HGB
  permutation control: mean and SD of pooled AUROC over n_perm label permutations (V1 HGB)
Fixed hyper-parameters, fit on the training clusters only (PREREG.md rules).
"""
import sys, os, re, json, glob
import numpy as np, pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vis_pilot import read_fasta, V1, V2, build
from bench_audit import onehot

LEN = ['len_cleaved', 'len_missed', 'obs_cleaved', 'obs_missed', 'before_in_pep']
MOTIF = ['is_kr', 'next_is_p', 'kr_flank5', 'adj_kr']
POS = ['relpos']


def hgb():
    return HistGradientBoostingClassifier(max_depth=3, learning_rate=0.1, max_iter=200, random_state=0)


def within_protein_auc(y, p, prot):
    d = pd.DataFrame({'y': y, 'p': p, 'g': prot}); aucs = []; w = []
    for g, s in d.groupby('g'):
        if s.y.nunique() == 2:
            aucs.append(roc_auc_score(s.y, s.p)); w.append(len(s))
    return dict(macro_auroc=float(np.mean(aucs)) if aucs else None, n_proteins_both_classes=len(aucs),
                sd=float(np.std(aucs)) if aucs else None)


def main():
    d, fa, cl, out = sys.argv[1:5]; NP = int(sys.argv[5]) if len(sys.argv) > 5 else 20
    rng = np.random.default_rng(0); seqs = read_fasta(fa)
    cm = pd.read_csv(cl, sep='\t', header=None, names=['rep', 'mem'])
    acc = lambda s: s.split('|')[1] if '|' in s else s
    clus = dict(zip(cm.mem.map(acc), cm.rep.map(acc)))
    pairs = {}
    for f in sorted(glob.glob(os.path.join(d, '*.tsv'))):
        m = re.match(r'(.+?)_(train|test)(?:_data)?\.tsv$', os.path.basename(f))
        if m: pairs.setdefault(m.group(1), {})[m.group(2)] = f
    results = []
    for name, v in sorted(pairs.items()):
        tr, te = pd.read_csv(v['train'], sep='\t'), pd.read_csv(v['test'], sep='\t'); R = dict(ptm=name)
        al = pd.concat([tr, te], ignore_index=True).drop_duplicates(['protein', 'pos']).reset_index(drop=True)
        al['cl'] = al.protein.map(clus).fillna(al.protein)
        cids = al.cl.unique(); test_c = set(rng.choice(cids, int(0.2 * len(cids)), replace=False))
        is_te = al.cl.isin(test_c).values; a, b = al[~is_te].reset_index(drop=True), al[is_te].reset_index(drop=True)
        cuts = {}; Xa, ka, _ = build(a, seqs, cuts); Xb, kb, _ = build(b, seqs, cuts)
        a, b = a[ka].reset_index(drop=True), b[kb].reset_index(drop=True)
        ya, yb = a.y.values, b.y.values; pb = b.protein.values
        for nm, df in (('train', a), ('test', b)):
            g = df.groupby('protein').y.agg(['mean', 'size'])
            R[f'composition_{nm}'] = dict(n_proteins=int(len(g)), frac_single_class=float(((g['mean'] == 0) | (g['mean'] == 1)).mean()),
                                          mean_abs_posfrac_minus_half=float((g['mean'] - 0.5).abs().mean()), median_sites_per_protein=float(g['size'].median()))
        P = {}
        for nm, fs in (('LEN', LEN), ('MOTIF', MOTIF), ('V1', V1), ('V2', V2), ('POS_only', POS)):
            p = hgb().fit(Xa[fs].values, ya).predict_proba(Xb[fs].values)[:, 1]; P[nm] = p
        lr = LogisticRegression(C=0.1, max_iter=300).fit(onehot(a.x.tolist()), ya); P['window_LR'] = lr.predict_proba(onehot(b.x.tolist()))[:, 1]
        R['models'] = {nm: dict(pooled_auroc=float(roc_auc_score(yb, p)), within_protein=within_protein_auc(yb, p, pb)) for nm, p in P.items()}
        perm = []
        for _ in range(NP):
            perm.append(roc_auc_score(yb, hgb().fit(Xa[V1].values, rng.permutation(ya)).predict_proba(Xb[V1].values)[:, 1]))
        R['permutation_control_V1_HGB'] = dict(mean=float(np.mean(perm)), sd=float(np.std(perm)), min=float(np.min(perm)), max=float(np.max(perm)), n=NP)
        results.append(R); json.dump(results, open(out, 'w'), indent=1); print('done', name, flush=True)


if __name__ == '__main__':
    main()
