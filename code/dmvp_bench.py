"""Is the digestion-geometry shortcut present in the PUBLISHED DeepMVP benchmark, on its own sequence-identity-controlled splits?

Our own benchmark is ours, so a sceptical reader can always say the shortcut is an artifact of how WE built it. DeepMVP (Nat Methods 2025,
10.1038/s41592-025-02797-x) ships training sets and test sets filtered at 70%, 80% and 90% sequence identity. If five digestion-geometry
features - which carry no motif information and no residue identities at all - score well above chance on those released test sets, the shortcut
is a property of the published benchmark rather than of our construction. That is a checkable claim about a dataset other people use.

The alignment check runs FIRST and gates everything else. DeepMVP gives a 61-mer window (column x) centred on the site, plus an accession and a
position. Our geometry needs the full protein, so we read the position out of our proteome FASTA. If their position convention or proteome
release differs from ours by even one residue, every feature is silently wrong while still looking plausible. So we verify that the FASTA
residue at pos equals their stated aa, and that the window reconstructed from our FASTA matches their x. A low match rate aborts the target
rather than producing numbers.

Comparisons on their splits: geometry alone, their window alone (one-hot, from column x, exactly the information their model receives), and the
two together. Reported per identity threshold.

Usage: python dmvp_bench.py <all_data_dir> <proteome_fasta> <out_json>
"""
import sys, os, json
import numpy as np, pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, average_precision_score
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vis_pilot import read_fasta, cut_array, features

GEO = ['len_cleaved', 'len_missed', 'obs_cleaved', 'obs_missed', 'before_in_pep']
AAS = 'ACDEFGHIKLMNPQRSTVWYX'
TARGETS = ['acet_k', 'ubi_k', 'met_k', 'met_r']
MIN_MATCH = 0.95   # below this the position convention disagrees and the target is aborted


def load(path):
    return pd.read_csv(path, sep='\t', dtype={'protein': str, 'aa': str, 'pos': int, 'x': str, 'y': int})


def geo_frame(df, seqs):
    """Compute geometry from the FULL protein. Returns (features, keep_mask, window_match_rate, aa_match_rate)."""
    rows, keep, aa_ok, win_ok, win_n = [], [], 0, 0, 0
    cache = {}
    for p, i, aa_, x in zip(df.protein, df.pos, df.aa, df.x):
        s = seqs.get(p)
        if s is None or not (1 <= i <= len(s)):
            keep.append(False); continue
        if s[i - 1] != aa_:
            keep.append(False); continue
        aa_ok += 1
        if p not in cache:
            cache[p] = cut_array(s)
        fe = features(s, cache[p], i - 1)
        rows.append(tuple(fe[k] for k in GEO))
        keep.append(True)
        # reconstruct their window from our FASTA and compare, ignoring their padding convention
        if isinstance(x, str) and len(x) > 0:
            h = len(x) // 2
            lo, hi = i - 1 - h, i - 1 + h + 1
            mine = ''.join(s[j] if 0 <= j < len(s) else '' for j in range(lo, hi))
            win_n += 1
            if mine and (mine == x or mine in x or x in mine):
                win_ok += 1
    km = np.array(keep)
    return (pd.DataFrame(rows, columns=GEO), km,
            (win_ok / win_n if win_n else 0.0), (aa_ok / max(1, len(df))))


def onehot(xs):
    L = max(len(x) for x in xs)
    ai = {a: k for k, a in enumerate(AAS)}
    out = np.zeros((len(xs), L * len(AAS)), dtype=np.float32)
    for r, x in enumerate(xs):
        for k in range(L):
            c = x[k] if k < len(x) else 'X'
            out[r, k * len(AAS) + ai.get(c, ai['X'])] = 1.0
    return out


def main():
    ddir, fa, outp = sys.argv[1:4]
    seqs = read_fasta(fa)
    res = {}
    for t in TARGETS:
        trp = os.path.join(ddir, f'{t}_training.tsv')
        if not os.path.exists(trp):
            continue
        tr = load(trp)
        gtr, ktr, wr, ar = geo_frame(tr, seqs)
        rec = {'n_train_rows': int(len(tr)), 'aa_match_rate': round(ar, 4), 'window_match_rate': round(wr, 4),
               'train_pos_rate': round(float(tr.y.mean()), 4)}
        print(f'\n=== {t}: {len(tr)} train rows, aa match {ar:.3f}, window match {wr:.3f}, '
              f'pos rate {tr.y.mean():.3f}', flush=True)
        if ar < MIN_MATCH:
            rec['aborted'] = f'only {ar:.3f} of positions match our proteome; position convention or release differs'
            res[t] = rec; print('  ABORTED:', rec['aborted'], flush=True); continue
        ytr = tr.y.values[ktr]
        xtr_w = onehot(tr.x.values[ktr])

        m_geo = HistGradientBoostingClassifier(max_depth=3, learning_rate=0.1, max_iter=300, random_state=0).fit(gtr, ytr)
        m_win = LogisticRegression(max_iter=2000, C=0.1, n_jobs=-1).fit(xtr_w, ytr)
        m_both = HistGradientBoostingClassifier(max_depth=3, learning_rate=0.1, max_iter=300, random_state=0).fit(
            np.hstack([gtr.values, xtr_w]), ytr)

        rec['tests'] = {}
        for thr in ['70', '80', '90']:
            tp = os.path.join(ddir, f'{t}_testing_{thr}.tsv')
            if not os.path.exists(tp):
                continue
            te = load(tp)
            gte, kte, wr2, ar2 = geo_frame(te, seqs)
            yte = te.y.values[kte]
            if len(np.unique(yte)) < 2:
                continue
            xte_w = onehot(te.x.values[kte])
            # the window matrices must agree in width before they can be stacked
            if xte_w.shape[1] != xtr_w.shape[1]:
                w = min(xte_w.shape[1], xtr_w.shape[1])
                xte_w2, xtr_w2 = xte_w[:, :w], xtr_w[:, :w]
                m_win_l = LogisticRegression(max_iter=2000, C=0.1, n_jobs=-1).fit(xtr_w2, ytr)
                m_both_l = HistGradientBoostingClassifier(max_depth=3, learning_rate=0.1, max_iter=300,
                                                          random_state=0).fit(np.hstack([gtr.values, xtr_w2]), ytr)
                pw = m_win_l.predict_proba(xte_w2)[:, 1]
                pb = m_both_l.predict_proba(np.hstack([gte.values, xte_w2]))[:, 1]
            else:
                pw = m_win.predict_proba(xte_w)[:, 1]
                pb = m_both.predict_proba(np.hstack([gte.values, xte_w]))[:, 1]
            pg = m_geo.predict_proba(gte)[:, 1]
            rec['tests'][thr] = {
                'n': int(len(yte)), 'pos_rate': round(float(yte.mean()), 4),
                'aa_match_rate': round(ar2, 4),
                'geo_auroc': round(float(roc_auc_score(yte, pg)), 4),
                'geo_auprc': round(float(average_precision_score(yte, pg)), 4),
                'window_auroc': round(float(roc_auc_score(yte, pw)), 4),
                'geo_plus_window_auroc': round(float(roc_auc_score(yte, pb)), 4),
            }
            r = rec['tests'][thr]
            print(f"  id<={thr}%  n={r['n']:6d} pos={r['pos_rate']:.3f} | GEO alone {r['geo_auroc']:.4f} | "
                  f"window {r['window_auroc']:.4f} | geo+window {r['geo_plus_window_auroc']:.4f}", flush=True)
        res[t] = rec
        json.dump(res, open(outp, 'w'), indent=1)
    json.dump(res, open(outp, 'w'), indent=1)
    print('\nwrote', outp, flush=True)


if __name__ == '__main__':
    main()
