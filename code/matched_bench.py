"""Construct an observability-matched PTM benchmark, and check that the matching actually removes the digestion shortcut.

AcetylBench (doi 10.1186/s12859-026-06593-y) matches on sequence redundancy. Our audit shows a shortcut that survives redundancy control
(RESULTS_LOG.md: within-protein AUROC 0.829 for acetyl-K from five digestion features on 30%-identity protein-disjoint clusters). This script
builds the complementary artifact: negatives matched to positives on MEASURED observability, so that a model cannot separate the classes by
asking "could this residue have been seen at all?".

Matching keys, from coarse to fine:
  1. the residue must be observable in the channel a modification needs: n_spans > 0
  2. the cleaved-form peptide length L0, binned (the variable carrying most of the shortcut: medians were 5-8 for K/R positives)
  3. the same protein where possible, else the same protein cluster, else global
Validation built in: refit the five-feature digestion model on the matched benchmark. If matching worked, within-protein AUROC must fall toward
0.5. If it does not fall, the shortcut is not explained by observability and the paper must say so.

Usage: python matched_bench.py <train_test_dir> <fasta> <cluster_tsv> <coverage_parquet> <out_dir>
"""
import sys, os, re, json, glob
import numpy as np, pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import roc_auc_score
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vis_pilot import read_fasta, build

LEN = ['len_cleaved', 'len_missed', 'obs_cleaved', 'obs_missed', 'before_in_pep']
BINS = [0, 5, 7, 10, 15, 20, 25, 35, 50, 10 ** 6]


def within_protein(y, score, prot):
    df = pd.DataFrame({'y': y, 's': score, 'g': prot}); a = []
    for _, s in df.groupby('g'):
        if s.y.nunique() == 2:
            a.append(roc_auc_score(s.y, s.s))
    return (float(np.mean(a)) if a else None), len(a)


def match(df, rng):
    """One negative per positive, matched on (protein, L0 bin) then (cluster, L0 bin) then (L0 bin)."""
    pos = df[df.y == 1]
    neg = df[df.y == 0]
    used, picks = set(), []
    for level in ['protein', 'cl', None]:
        if len(picks) >= len(pos):
            break
        keys = (['protein', 'l0bin'] if level == 'protein' else ['cl', 'l0bin'] if level == 'cl' else ['l0bin'])
        pool = {k: list(g.index) for k, g in neg.groupby(keys)}
        for k in pool:
            rng.shuffle(pool[k])
        need = pos[~pos.index.isin([p for p, _ in picks])]
        for pi, prow in need.iterrows():
            k = tuple(prow[c] for c in keys) if len(keys) > 1 else prow[keys[0]]
            cand = pool.get(k)
            while cand:
                ni = cand.pop()
                if ni not in used:
                    used.add(ni); picks.append((pi, ni)); break
    pid = [p for p, _ in picks]; nid = [n for _, n in picks]
    return pd.concat([df.loc[pid], df.loc[nid]]).sort_values(['protein', 'pos'])


def main():
    d, fa, cl, covp, outdir = sys.argv[1:6]
    os.makedirs(outdir, exist_ok=True)
    rng = np.random.default_rng(0)
    seqs = read_fasta(fa)
    cov = pd.read_parquet(covp)[['protein', 'pos', 'n_cover', 'n_ends_at', 'n_spans']].set_index(['protein', 'pos'])
    cm = pd.read_csv(cl, sep='\t', header=None, names=['rep', 'mem'])
    acc = lambda s: s.split('|')[1] if '|' in s else s
    clus = dict(zip(cm.mem.map(acc), cm.rep.map(acc)))

    pairs = {}
    for f in sorted(glob.glob(os.path.join(d, '*.tsv'))):
        m = re.match(r'(.+?)_(train|test)(?:_data)?\.tsv$', os.path.basename(f))
        if m: pairs.setdefault(m.group(1), {})[m.group(2)] = f

    summary = []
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
        al['l0bin'] = pd.cut(al.len_cleaved, BINS, labels=False, include_lowest=True)

        # observability filter, then 1:1 matching on L0 bin
        obs = al[al.n_spans > 0].copy().reset_index(drop=True)
        mb = match(obs, rng) if obs.y.nunique() == 2 else obs.iloc[0:0]

        rec = dict(ptm=name, n_input=int(len(al)), n_observable=int(len(obs)),
                   n_matched=int(len(mb)), pos_rate_input=float(al.y.mean()),
                   pos_rate_matched=float(mb.y.mean()) if len(mb) else None,
                   frac_positives_unobservable=float((al[al.y == 1].n_spans == 0).mean()),
                   frac_negatives_unobservable=float((al[al.y == 0].n_spans == 0).mean()))

        # validation: does the digestion shortcut survive matching?
        for lbl, data in (('before_matching', al), ('after_matching', mb)):
            if len(data) == 0 or data.y.nunique() < 2:
                rec[lbl] = None; continue
            cids = data.cl.unique()
            tc = set(rng.choice(cids, max(1, int(0.2 * len(cids))), replace=False))
            trn, tst = data[~data.cl.isin(tc)], data[data.cl.isin(tc)]
            if trn.y.nunique() < 2 or tst.y.nunique() < 2 or len(tst) < 30:
                rec[lbl] = dict(error='split too small'); continue
            mdl = HistGradientBoostingClassifier(max_depth=3, learning_rate=0.1, max_iter=200, random_state=0)
            mdl.fit(trn[LEN], trn.y)
            p = mdl.predict_proba(tst[LEN])[:, 1]
            wp, npro = within_protein(tst.y.values, p, tst.protein.values)
            rec[lbl] = dict(n_train=int(len(trn)), n_test=int(len(tst)),
                            pooled_auroc=float(roc_auc_score(tst.y, p)),
                            within_protein_auroc=wp, n_proteins=npro)
        if rec.get('before_matching') and rec.get('after_matching'):
            a0 = rec['before_matching'].get('within_protein_auroc')
            a1 = rec['after_matching'].get('within_protein_auroc')
            rec['shortcut_removed'] = None if (a0 is None or a1 is None) else float(a0 - a1)
        if len(mb):
            cols = ['protein', 'pos', 'aa', 'y', 'len_cleaved', 'len_missed', 'n_spans', 'n_ends_at', 'l0bin', 'cl']
            mb[cols].to_csv(os.path.join(outdir, f'{name}_matched.tsv'), sep='\t', index=False)
        summary.append(rec)
        json.dump(summary, open(os.path.join(outdir, 'matched_bench_summary.json'), 'w'), indent=1)
        print('done', name, rec.get('shortcut_removed'), flush=True)


if __name__ == '__main__':
    main()
