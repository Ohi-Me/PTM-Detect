"""Gate B (experiment E1 of MODEL_DESIGN.md): can residue detectability be predicted from sequence at all?

The factorised model needs d(x), the probability that a peptide carrying residue x is identifiable. MODEL_DESIGN.md treats d as an ESTIMATED
quantity rather than an assumption, which is only honest if it can be fitted and validated against held-out measured data. This script does
exactly that, supervising on the PeptideAtlas observability map:
   target c0 = a peptide ENDING at the residue was observed   (cleaved channel)
   target c1 = a peptide SPANNING the residue was observed     (missed-cleavage channel)
Both targets are measured, not modelled. Evaluation is on protein clusters held out at 30% identity, and the headline metric is WITHIN-protein
AUROC, which removes protein abundance as an explanation: a model that only knew which proteins are abundant would score 0.5 within protein.

Gate B passes if within-protein AUROC >= 0.65 for both channels. Failing it means the factorisation is unusable and the fallback in
MODEL_DESIGN.md section 7 (condition on measured coverage directly, model nothing) applies.

Usage: python detect_head.py <coverage_parquet> <proteome_fasta> <cluster_tsv> <out_json> [--residues KR]
"""
import sys, json
import numpy as np, pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import roc_auc_score

KD = dict(A=1.8, R=-4.5, N=-3.5, D=-3.5, C=2.5, Q=-3.5, E=-3.5, G=-0.4, H=-3.2, I=4.5,
          L=3.8, K=-3.9, M=1.9, F=2.8, P=-1.6, S=-0.8, T=-0.7, W=-0.9, Y=-1.3, V=4.2)


def read_fasta(p):
    seqs, k, buf = {}, None, []
    for line in open(p):
        if line.startswith('>'):
            if k: seqs[k] = ''.join(buf)
            k = line.split('|')[1] if '|' in line else line[1:].split()[0]; buf = []
        else:
            buf.append(line.strip())
    if k: seqs[k] = ''.join(buf)
    return seqs


def cut_positions(s):
    return np.array([j for j in range(len(s)) if s[j] in 'KR' and not (j + 1 < len(s) and s[j + 1] == 'P')], dtype=np.int64)


def pep_stats(s, a, b):
    """Peptide s[a:b] (0-based, exclusive end): length, mean hydropathy, net charge proxy."""
    if b <= a: return 0, 0.0, 0.0
    sub = s[a:b]
    h = np.mean([KD.get(c, 0.0) for c in sub])
    q = sum(c in 'KRH' for c in sub) - sum(c in 'DE' for c in sub)
    return len(sub), float(h), float(q)


def featurise(seqs, cov, residues):
    rows, keys = [], []
    byprot = {p: g for p, g in cov.groupby('protein')}
    for p, g in byprot.items():
        s = seqs.get(p)
        if not s: continue
        cp = cut_positions(s)
        if len(cp) == 0: continue
        n = len(s)
        for r in g.itertuples(index=False):
            if r.aa not in residues: continue
            i = r.pos - 1
            if i < 0 or i >= n or s[i] != r.aa: continue
            j = np.searchsorted(cp, i)
            prev = cp[j - 1] if (j > 0 and cp[j - 1] < i) else -1
            k = np.searchsorted(cp, i)
            end0 = cp[k] if k < len(cp) else n - 1
            m = np.searchsorted(cp, i, side='right')
            end1 = cp[m] if m < len(cp) else n - 1
            L0, h0, q0 = pep_stats(s, prev + 1, end0 + 1)
            L1, h1, q1 = pep_stats(s, prev + 1, end1 + 1)
            # how crowded with cleavage sites the neighbourhood is: the direct cause of very short peptides
            near = int(((cp >= i - 10) & (cp <= i + 10)).sum())
            rows.append((L0, h0, q0, L1, h1, q1, i - prev - 1, end0 - i, near,
                         float(np.log(n)), i / n, int(s[i] in 'KR')))
            keys.append((p, r.pos, int(r.n_ends_at > 0), int(r.n_spans > 0), int(r.n_cover > 0)))
    cols = ['L0', 'hyd0', 'chg0', 'L1', 'hyd1', 'chg1', 'before_in_pep', 'after_in_pep', 'cut_density10',
            'loglen', 'relpos', 'is_kr']
    X = pd.DataFrame(rows, columns=cols)
    K = pd.DataFrame(keys, columns=['protein', 'pos', 'c0', 'c1', 'cany'])
    return X, K


def within_protein(y, score, prot):
    df = pd.DataFrame({'y': y, 's': score, 'g': prot}); a = []
    for _, s in df.groupby('g'):
        if s.y.nunique() == 2:
            a.append(roc_auc_score(s.y, s.s))
    return (float(np.mean(a)) if a else None), len(a)


def main():
    covp, fa, cl, out = sys.argv[1:5]
    residues = set(sys.argv[sys.argv.index('--residues') + 1]) if '--residues' in sys.argv else set('KR')
    rng = np.random.default_rng(0)

    cov = pd.read_parquet(covp)
    seqs = read_fasta(fa)
    cm = pd.read_csv(cl, sep='\t', header=None, names=['rep', 'mem'])
    acc = lambda s: s.split('|')[1] if '|' in s else s
    clus = dict(zip(cm.mem.map(acc), cm.rep.map(acc)))

    X, K = featurise(seqs, cov, residues)
    K['cl'] = K.protein.map(clus).fillna(K.protein)
    print(f'residues {sorted(residues)}: {len(X)} rows', flush=True)

    cids = K.cl.unique()
    test_c = set(rng.choice(cids, int(0.2 * len(cids)), replace=False))
    te = K.cl.isin(test_c).values
    tr = ~te
    print(f'train {tr.sum()}  test {te.sum()}  clusters {len(cids)}', flush=True)

    res = dict(n_rows=int(len(X)), n_train=int(tr.sum()), n_test=int(te.sum()),
               residues=''.join(sorted(residues)), coverage_file=covp, channels={})
    for ch in ['c0', 'c1', 'cany']:
        y = K[ch].values
        if len(set(y[tr])) < 2 or len(set(y[te])) < 2:
            res['channels'][ch] = dict(error='single class'); continue
        mdl = HistGradientBoostingClassifier(max_depth=4, learning_rate=0.1, max_iter=300, random_state=0)
        mdl.fit(X[tr], y[tr])
        p = mdl.predict_proba(X[te])[:, 1]
        wp, npro = within_protein(y[te], p, K.protein.values[te])
        # length-only control: if the whole signal is peptide length, the extra features add nothing
        lo = HistGradientBoostingClassifier(max_depth=4, learning_rate=0.1, max_iter=300, random_state=0)
        lo.fit(X.loc[tr, ['L0', 'L1']], y[tr])
        pl = lo.predict_proba(X.loc[te, ['L0', 'L1']])[:, 1]
        wpl, _ = within_protein(y[te], pl, K.protein.values[te])
        res['channels'][ch] = dict(
            base_rate=float(y.mean()), pooled_auroc=float(roc_auc_score(y[te], p)),
            within_protein_auroc=wp, n_proteins=npro,
            length_only_within_protein_auroc=wpl,
            gate_B_pass=bool(wp is not None and wp >= 0.65))
        print(f'{ch}: pooled {roc_auc_score(y[te], p):.3f}  within-protein {wp}  (length-only {wpl})', flush=True)
    json.dump(res, open(out, 'w'), indent=1)
    print('wrote', out, flush=True)


if __name__ == '__main__':
    main()
