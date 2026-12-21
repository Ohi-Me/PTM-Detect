"""Evaluate the cleavage-blocking asymmetry index A on the DeepMVP benchmark. Pre-registered in PREREG2.md (written before this ran).

This is a scientific analysis script, not a unit test. It fits nothing: A is a scalar computed from the protein sequence alone, so the
train/test division is used only to define the held-out clusters (same 20% seed-0 cluster draw as bench_audit2.py) and no model selection
is possible.

Usage: python asym_index.py <train_test_dir> <fasta> <mmseqs_cluster_tsv> <out_json> [boot=1000]

For a K/R site at 0-based index i:
  L0 = peptide length carrying the residue UNMODIFIED (that peptide ENDS at i, because an unmodified K/R is cleaved)
  L1 = peptide length carrying it MODIFIED (cleavage at i is blocked, so the peptide runs to the next cleavage site)
  A_bin  = g(L1) - g(L0),  g(L) = 1 if 7<=L<=35 else 0
  A_cont = log(gc(L1)/gc(L0)), gc = log-normal bump centred at 16
Placebo: recompute as if the block happened at the nearest (or a random) OTHER downstream cleavage site, scoring the same candidate.
"""
import sys, os, re, json, glob
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vis_pilot import read_fasta, cut_array

LO, HI = 7, 35


def g(L):
    return ((L >= LO) & (L <= HI)).astype(float)


def gc(L):
    L = np.maximum(L, 1.0)
    return np.exp(-((np.log(L) - np.log(16.0)) ** 2) / (2 * 0.55 ** 2))


def site_lengths(cut_pos, i, block_at):
    """cut_pos: sorted cleavage indices. Returns (L0, L1) for candidate i with cleavage blocked at block_at."""
    j = np.searchsorted(cut_pos, i)
    prev = cut_pos[j - 1] if j > 0 and cut_pos[j - 1] < i else -1
    k = np.searchsorted(cut_pos, i)
    end0 = cut_pos[k] if k < len(cut_pos) else None
    L0 = (end0 - prev) if end0 is not None else None
    if block_at < i:
        return L0, L0
    m = np.searchsorted(cut_pos, block_at, side='right')
    end1 = cut_pos[m] if m < len(cut_pos) else None
    L1 = (end1 - prev) if end1 is not None else None
    return L0, L1


def build_A(df, seqs, rng):
    cpos, rows = {}, []
    for r in df.itertuples(index=False):
        s = seqs.get(r.protein)
        if s is None or r.pos < 1 or r.pos > len(s) or s[r.pos - 1] != r.aa:
            rows.append(None); continue
        if r.protein not in cpos:
            cpos[r.protein] = np.flatnonzero(cut_array(s))
        cp = cpos[r.protein]; i = r.pos - 1
        if len(cp) == 0:
            rows.append(None); continue
        L0, L1 = site_lengths(cp, i, i)
        later = cp[cp > i]
        out = dict(ok=(L0 is not None and L1 is not None), L0=L0, L1=L1)
        for nm, blk in (('near', later[0] if len(later) else None),
                        ('rand', int(rng.choice(later)) if len(later) else None)):
            out[f'pL1_{nm}'] = None if blk is None else site_lengths(cp, i, int(blk))[1]
        rows.append(out)
    keep = np.array([r is not None and r['ok'] for r in rows])
    d = {k: np.array([(r[k] if (r is not None and r.get(k) is not None) else np.nan) for r in rows], float)
         for k in ('L0', 'L1', 'pL1_near', 'pL1_rand')}
    return d, keep


def within_protein(y, score, prot):
    df = pd.DataFrame({'y': y, 's': score, 'g': prot}); a = []
    for _, s in df.groupby('g'):
        if s.y.nunique() == 2:
            a.append(roc_auc_score(s.y, s.s))
    return (float(np.mean(a)) if a else None), len(a)


def boot_ci(y, score, clusters, prot, B, rng):
    df = pd.DataFrame({'y': y, 's': score, 'g': prot, 'c': clusters})
    per_c = {}
    for c, v in df.groupby('c'):
        a = [roc_auc_score(s.y, s.s) for _, s in v.groupby('g') if s.y.nunique() == 2]
        if a: per_c[c] = a
    names = list(per_c)
    if not names: return [None, None]
    out = []
    for _ in range(B):
        vals = []
        for k in rng.integers(0, len(names), len(names)):
            vals.extend(per_c[names[k]])
        out.append(np.mean(vals))
    return [float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5))]


def main():
    d, fa, cl, out = sys.argv[1:5]; B = int(sys.argv[5]) if len(sys.argv) > 5 else 1000
    rng = np.random.default_rng(0); seqs = read_fasta(fa)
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
        cids = al.cl.unique(); test_c = set(rng.choice(cids, int(0.2 * len(cids)), replace=False))
        b = al[al.cl.isin(test_c)].reset_index(drop=True)
        D, keep = build_A(b, seqs, rng); b = b[keep].reset_index(drop=True)
        D = {k: x[keep] for k, x in D.items()}
        A_bin = g(D['L1']) - g(D['L0']); A_cont = np.log(gc(D['L1']) / gc(D['L0']))
        R = dict(ptm=name, n_test=int(len(b)), pos_rate=float(b.y.mean()),
                 frac_A_pos=float((A_bin > 0).mean()), frac_A_neg=float((A_bin < 0).mean()), frac_A_zero=float((A_bin == 0).mean()))
        scores = [('A_bin', A_bin), ('A_cont', A_cont),
                  ('A_placebo_near', g(D['pL1_near']) - g(D['L0'])), ('A_placebo_rand', g(D['pL1_rand']) - g(D['L0']))]
        for nm, sc in scores:
            ok = ~np.isnan(sc)
            if ok.sum() < 50 or len(set(b.y.values[ok])) < 2:
                R[nm] = dict(within_protein_auroc=None, n_proteins=0, pooled_auroc=None); continue
            wp, npro = within_protein(b.y.values[ok], sc[ok], b.protein.values[ok])
            e = dict(within_protein_auroc=wp, n_proteins=npro, pooled_auroc=float(roc_auc_score(b.y.values[ok], sc[ok])))
            if nm == 'A_bin' and npro > 0:
                e['within_protein_ci'] = boot_ci(b.y.values[ok], sc[ok], b.cl.values[ok], b.protein.values[ok], B, rng)
            R[nm] = e
        pos, neg = b.y.values == 1, b.y.values == 0
        a1 = ((A_bin > 0) & pos).sum() + 0.5; a0 = ((A_bin <= 0) & pos).sum() + 0.5
        b1 = ((A_bin > 0) & neg).sum() + 0.5; b0 = ((A_bin <= 0) & neg).sum() + 0.5
        orr = (a1 / a0) / (b1 / b0); se = np.sqrt(1 / a1 + 1 / a0 + 1 / b1 + 1 / b0)
        R['H2c_odds_ratio_Apos'] = dict(OR=float(orr), ci=[float(np.exp(np.log(orr) - 1.96 * se)), float(np.exp(np.log(orr) + 1.96 * se))])
        R['median_L0_pos_neg'] = [float(np.nanmedian(D['L0'][pos])), float(np.nanmedian(D['L0'][neg]))]
        R['median_L1_pos_neg'] = [float(np.nanmedian(D['L1'][pos])), float(np.nanmedian(D['L1'][neg]))]
        res.append(R); json.dump(res, open(out, 'w'), indent=1); print('done', name, flush=True)


if __name__ == '__main__':
    main()
