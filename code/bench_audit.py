"""Benchmark audit for the DeepMVP train/test TSVs (leakage diagnostics + protein-cluster re-split).

Usage: python bench_audit.py <train_test_dir> <fasta> <mmseqs_cluster_tsv> <out_json> [boot=500]
mmseqs_cluster_tsv: two columns (representative, member) from `mmseqs easy-cluster ... _cluster.tsv`; ids are UniProt accessions (sp|ACC|...).
Everything is fit on training portions only with FIXED hyper-parameters (see PREREG.md); no test-set selection.
Diagnostics per PTM on the ORIGINAL split:
  dup_keys: (protein,pos) rows duplicated within a file; cross_keys: test (protein,pos) also in train and label agreement rate
  dup_windows: test 31-mers identical to a train 31-mer, with label agreement
  neighbor baseline: AUROC of score = -distance(test site, nearest TRAIN POSITIVE in the same protein) (no biology used)
  protein_prior baseline: AUROC of score = fraction of train positives among train rows of the same protein
Re-split: pool train+test (drop conflicting duplicate keys), assign mmseqs clusters to test with p=0.2 (seed 0), refit V1/V2 HGB, shuffled control, window one-hot LR.
"""
import sys, os, re, json, glob
import numpy as np, pandas as pd
from scipy import sparse
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vis_pilot import read_fasta, cut_array, features, V1, V2, build

AA = 'ACDEFGHIKLMNPQRSTVWY'; IDX = {a: i for i, a in enumerate(AA)}


def onehot(win):
    rows, cols = [], []
    for r, w in enumerate(win):
        for j, ch in enumerate(w):
            k = IDX.get(ch)
            if k is not None: rows.append(r); cols.append(j * 20 + k)
    return sparse.csr_matrix((np.ones(len(rows), np.float32), (rows, cols)), shape=(len(win), 31 * 20))


def nearest_pos_distance(tr_pos, te):
    pos_by = tr_pos.groupby('protein')['pos'].apply(lambda s: np.sort(s.values)).to_dict()
    d = np.full(len(te), 1e6)
    for i, (p, q) in enumerate(zip(te.protein.values, te.pos.values)):
        a = pos_by.get(p)
        if a is None or len(a) == 0: continue
        j = np.searchsorted(a, q); c = []
        if j < len(a): c.append(abs(a[j] - q))
        if j > 0: c.append(abs(a[j - 1] - q))
        d[i] = min(c)
    return d


def cboot(y, p, groups, B, rng):
    codes, u = pd.factorize(groups); G = len(u); out = []
    for _ in range(B):
        w = np.bincount(rng.integers(0, G, G), minlength=G)[codes].astype(float)
        if len(np.unique(y[w > 0])) < 2: continue
        out.append(roc_auc_score(y, p, sample_weight=w))
    return [float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5))]


def fit_eval(Xtr, ytr, Xte, yte, gte, B, rng):
    m = HistGradientBoostingClassifier(max_depth=3, learning_rate=0.1, max_iter=200, random_state=0).fit(Xtr, ytr)
    p = m.predict_proba(Xte)[:, 1]
    return dict(auroc=float(roc_auc_score(yte, p)), ci=cboot(yte, p, gte, B, rng))


def window_lr(win_tr, ytr, win_te, yte, gte, B, rng, cap=150000):
    if len(ytr) > cap:
        k = rng.choice(len(ytr), cap, replace=False); win_tr = [win_tr[i] for i in k]; ytr = ytr[k]
    m = LogisticRegression(C=0.1, max_iter=300).fit(onehot(win_tr), ytr)
    p = m.predict_proba(onehot(win_te))[:, 1]
    return dict(auroc=float(roc_auc_score(yte, p)), ci=cboot(yte, p, gte, B, rng))


def main():
    d, fa, cl, out = sys.argv[1:5]; B = int(sys.argv[5]) if len(sys.argv) > 5 else 500
    rng = np.random.default_rng(0); seqs = read_fasta(fa)
    cm = pd.read_csv(cl, sep='\t', header=None, names=['rep', 'mem'])
    acc = lambda s: s.split('|')[1] if '|' in s else s
    clus = dict(zip(cm.mem.map(acc), cm.rep.map(acc)))
    pairs = {}
    for f in sorted(glob.glob(os.path.join(d, '*.tsv'))):
        b = os.path.basename(f); m = re.match(r'(.+?)_(train|test)(?:_data)?\.tsv$', b)
        if m: pairs.setdefault(m.group(1), {})[m.group(2)] = f
    results = []
    for name, v in sorted(pairs.items()):
        tr, te = pd.read_csv(v['train'], sep='\t'), pd.read_csv(v['test'], sep='\t'); R = dict(ptm=name)
        R['dup_keys_train'] = int(tr.duplicated(['protein', 'pos']).sum()); R['dup_keys_test'] = int(te.duplicated(['protein', 'pos']).sum())
        k = te.merge(tr[['protein', 'pos', 'y']].drop_duplicates(['protein', 'pos']), on=['protein', 'pos'], how='inner', suffixes=('', '_tr'))
        R['cross_keys'] = int(len(k)); R['cross_keys_label_agree'] = float((k.y == k.y_tr).mean()) if len(k) else None
        wk = te.merge(tr[['x', 'y']].drop_duplicates('x'), on='x', how='inner', suffixes=('', '_tr'))
        R['dup_windows'] = int(len(wk)); R['dup_windows_label_agree'] = float((wk.y == wk.y_tr).mean()) if len(wk) else None
        dpos = nearest_pos_distance(tr[tr.y == 1], te)
        R['neighbor_baseline_auroc'] = float(roc_auc_score(te.y, -dpos)); R['frac_test_within5_of_train_pos'] = float((dpos <= 5).mean())
        pr = tr.groupby('protein').y.mean(); sc = te.protein.map(pr).fillna(tr.y.mean()).values
        R['protein_prior_baseline_auroc'] = float(roc_auc_score(te.y, sc))
        R['window_LR_original_split'] = window_lr(tr.x.tolist(), tr.y.values, te.x.tolist(), te.y.values, te.protein.values, B, rng)
        # cluster re-split
        al = pd.concat([tr.assign(src='tr'), te.assign(src='te')], ignore_index=True)
        conflict = al.groupby(['protein', 'pos']).y.nunique(); bad = set(conflict[conflict > 1].index)
        R['conflicting_label_keys_pooled'] = len(bad)
        al = al[~al.set_index(['protein', 'pos']).index.isin(bad)].drop_duplicates(['protein', 'pos']).reset_index(drop=True)
        al['cl'] = al.protein.map(clus).fillna(al.protein)
        cids = al.cl.unique(); test_c = set(rng.choice(cids, int(0.2 * len(cids)), replace=False))
        is_te = al.cl.isin(test_c).values; a, b = al[~is_te].reset_index(drop=True), al[is_te].reset_index(drop=True)
        cuts = {}; Xa, ka, _ = build(a, seqs, cuts); Xb, kb, _ = build(b, seqs, cuts)
        ya, yb = a.y.values[ka], b.y.values[kb]; gb = b.cl.values[kb]
        R['resplit'] = dict(n_train=int(len(ya)), n_test=int(len(yb)), pos_rate_test=float(yb.mean()), n_clusters_test=int(len(set(gb))))
        for nm, fs in (('V1', V1), ('V2', V2)):
            R['resplit'][f'{nm}_HGB'] = fit_eval(Xa[fs].values, ya, Xb[fs].values, yb, gb, B, rng)
        R['resplit']['control_shuffled_V1_HGB'] = fit_eval(Xa[V1].values, rng.permutation(ya), Xb[V1].values, yb, gb, B, rng)
        R['resplit']['window_LR'] = window_lr(a.x.values[ka].tolist(), ya, b.x.values[kb].tolist(), yb, gb, B, rng)
        results.append(R); json.dump(results, open(out, 'w'), indent=1); print('done', name, flush=True)


if __name__ == '__main__':
    main()
