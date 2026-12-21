"""Stage A2 pilot: digestion-visibility-only baselines on the DeepMVP benchmark. See PREREG.md (decision rule fixed beforehand).

Usage: python vis_pilot.py <train_test_dir> <fasta> <out_json> [boot=1000]
Files expected in train_test_dir: <name>_train.tsv / <name>_test.tsv style; pairs are auto-discovered.
TSV columns: protein, aa, pos (1-based), x (31-mer window), y (0/1).
"""
import sys, os, re, json, glob
import numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.metrics import roc_auc_score, average_precision_score

LO, HI = 7, 35  # observable tryptic peptide length range (fixed a priori)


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


def cut_array(s):
    n = len(s); c = np.zeros(n, bool)
    for j in range(n):
        if s[j] in 'KR' and not (j + 1 < n and s[j + 1] == 'P'):
            c[j] = True
    return c  # c[j]: cleavage after residue j (0-based)


def features(seq, cut, i):
    n = len(seq); s = i
    prev = np.flatnonzero(cut[:s])
    prev_cut = prev[-1] if len(prev) else -1
    after_incl = np.flatnonzero(cut[s:]); nxt_incl = s + after_incl[0] if len(after_incl) else n - 1
    after_excl = np.flatnonzero(cut[s + 1:]); nxt_excl = s + 1 + after_excl[0] if len(after_excl) else n - 1
    len_cleaved = nxt_incl - prev_cut
    len_missed = nxt_excl - prev_cut
    w = seq[max(0, s - 5): s + 6]
    kr = sum(ch in 'KR' for ch in w) - (seq[s] in 'KR')
    return dict(
        len_cleaved=min(len_cleaved, 100), len_missed=min(len_missed, 100),
        obs_cleaved=int(LO <= len_cleaved <= HI), obs_missed=int(LO <= len_missed <= HI),
        before_in_pep=min(s - prev_cut - 1, 60), is_kr=int(seq[s] in 'KR'),
        next_is_p=int(s + 1 < n and seq[s + 1] == 'P'), kr_flank5=kr,
        adj_kr=int((s > 0 and seq[s - 1] in 'KR') or (s + 1 < n and seq[s + 1] in 'KR')),
        loglen=np.log(n), relpos=s / n)


V1 = ['len_cleaved', 'len_missed', 'obs_cleaved', 'obs_missed', 'before_in_pep', 'is_kr', 'next_is_p', 'kr_flank5', 'adj_kr']
V2 = V1 + ['loglen', 'relpos']


def build(df, seqs, cuts):
    rows, keep, bad = [], [], 0
    for r in df.itertuples(index=False):
        sq = seqs.get(r.protein)
        if sq is None or r.pos < 1 or r.pos > len(sq) or sq[r.pos - 1] != r.aa:
            bad += 1; keep.append(False); continue
        if r.protein not in cuts: cuts[r.protein] = cut_array(sq)
        rows.append(features(sq, cuts[r.protein], r.pos - 1)); keep.append(True)
    return pd.DataFrame(rows), np.array(keep), bad


def boot_auc(y, p, prot, B, rng, fn):
    # cluster bootstrap over proteins
    # equivalent to resampling proteins with replacement: per-protein multiplicity -> per-site sample weights
    codes, uniq = pd.factorize(prot); G = len(uniq); out = []
    for _ in range(B):
        cnt = np.bincount(rng.integers(0, G, G), minlength=G)
        w = cnt[codes].astype(float)
        if len(np.unique(y[w > 0])) < 2: continue
        out.append(roc_auc_score(y, p, sample_weight=w))
    return float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5))


def run(name, trp, tep, seqs, B, rng):
    tr, te = pd.read_csv(trp, sep='\t'), pd.read_csv(tep, sep='\t')
    cuts = {}
    Xtr, ktr, btr = build(tr, seqs, cuts); Xte, kte, bte = build(te, seqs, cuts)
    ytr, yte = tr.y.values[ktr], te.y.values[kte]; pte = te.protein.values[kte]
    res = dict(ptm=name, n_train=int(len(ytr)), n_test=int(len(yte)), pos_rate_train=float(ytr.mean()), pos_rate_test=float(yte.mean()),
               unmatched_train=int(btr), unmatched_test=int(bte),
               test_protein_overlap_with_train=float(np.isin(pte, tr.protein.values[ktr]).mean()), models={})
    disjoint = ~np.isin(pte, tr.protein.values[ktr])
    for fs_name, fs in (('V1', V1), ('V2', V2)):
        for mname, mk in (('LR', lambda: make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=1000))),
                          ('HGB', lambda: HistGradientBoostingClassifier(max_depth=3, learning_rate=0.1, max_iter=200, random_state=0))):
            m = mk().fit(Xtr[fs].values, ytr); p = m.predict_proba(Xte[fs].values)[:, 1]
            lo, hi = boot_auc(yte, p, pte, B, rng, roc_auc_score)
            e = dict(auroc=float(roc_auc_score(yte, p)), auroc_ci=[lo, hi], auprc=float(average_precision_score(yte, p)))
            if disjoint.sum() > 200 and len(set(yte[disjoint])) == 2:
                e['auroc_protein_disjoint_subset'] = float(roc_auc_score(yte[disjoint], p[disjoint])); e['n_disjoint'] = int(disjoint.sum())
            res['models'][f'{fs_name}_{mname}'] = e
    # label-shuffle control (HGB, V1)
    ys = rng.permutation(ytr); m = HistGradientBoostingClassifier(max_depth=3, learning_rate=0.1, max_iter=200, random_state=0).fit(Xtr[V1].values, ys)
    res['control_shuffled_train_labels_V1_HGB_auroc'] = float(roc_auc_score(yte, m.predict_proba(Xte[V1].values)[:, 1]))
    return res


if __name__ == '__main__':
    d, fa, out = sys.argv[1:4]; B = int(sys.argv[4]) if len(sys.argv) > 4 else 1000
    rng = np.random.default_rng(0); seqs = read_fasta(fa); print('proteins in fasta', len(seqs), flush=True)
    pairs = {}
    for f in sorted(glob.glob(os.path.join(d, '*.tsv'))):
        b = os.path.basename(f); m = re.match(r'(.+?)_(train|test)(?:_data)?\.tsv$', b) or re.match(r'(.+)_(train|test)\.tsv$', b)
        if m: pairs.setdefault(m.group(1), {})[m.group(2)] = f
    results = []
    for name, v in sorted(pairs.items()):
        if 'train' in v and 'test' in v:
            print('running', name, flush=True); results.append(run(name, v['train'], v['test'], seqs, B, rng))
            json.dump(results, open(out, 'w'), indent=1)
    print('done', len(results), 'PTM sets')
