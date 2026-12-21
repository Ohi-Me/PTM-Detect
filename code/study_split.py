"""Does the K/R-spacing signal generalise to INDEPENDENT EXPERIMENTS? A better-powered prospective test.

Why this exists: the UniProt time-split (T1 in ascertain.py) is the cleanest prospective test in principle but is badly underpowered - UniProt
curated only 210 new acetyl-K sites between releases 2019_01 and 2026_03, leaving 55 in held-out clusters, so its 0.550 estimate spans roughly
[0.42, 0.68]. The PeptideAtlas tables carry per-site sample provenance, which supports the same question with far more data (98,900 Ub-K and
25,199 acetyl-K sites at >=2 PSM).

Design: hold out whole SAMPLES (independent experiments), not residues.
  positives in test = sites detected ONLY in held-out samples, i.e. discoveries new relative to the training experiments
  negatives in test = other target residues in the same proteins, never reported
  training        = sites detected in at least one training sample
Protein clusters (30% identity) AND samples are both held out, so a test positive shares neither its protein nor its experiment with training.
This is the practical generalisation question, and the regime where Zou 2021 (PLoS CB, 10.1371/journal.pcbi.1009682) found published predictors
collapse (lysine methylation AUC 0.951 as reported vs 0.606 on new experiments).

Reading: if geometry predicts sites discovered in unseen experiments about as well as training-sample sites, the signal generalises and is most
plausibly biological. If it predicts training-sample sites well but unseen-experiment sites near chance, the signal is largely the structure of
the existing annotation corpus, and benchmarks built from it reward learning that structure.

Usage: python study_split.py <pa_sites_dir> <proteome_fasta> <cluster_tsv> <out_json> [--min-psm 2]
"""
import sys, os, json
import numpy as np, pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import roc_auc_score
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vis_pilot import read_fasta, cut_array, features

LEN = ['len_cleaved', 'len_missed', 'obs_cleaved', 'obs_missed', 'before_in_pep']
TARGETS = [('acetyl', 'K', ['Acetyl']), ('ubiquitin', 'K', ['GG', 'LRGG']),
           ('methyl', 'R', ['Methyl', 'Dimethyl', 'Trimethyl']), ('methyl', 'K', ['Methyl', 'Dimethyl', 'Trimethyl'])]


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
    sdir, fa, cl, out = sys.argv[1:5]
    min_psm = int(sys.argv[sys.argv.index('--min-psm') + 1]) if '--min-psm' in sys.argv else 2
    seqs = read_fasta(fa)
    cm = pd.read_csv(cl, sep='\t', header=None, names=['rep', 'mem'])
    acc = lambda s: s.split('|')[1] if '|' in s else s
    clus = dict(zip(cm.mem.map(acc), cm.rep.map(acc)))

    res = []
    for src, aa_t, mods in TARGETS:
        f = os.path.join(sdir, f'{src}_f.parquet')
        if not os.path.exists(f):
            print('missing', f, flush=True); continue
        s = pd.read_parquet(f)
        if 'sample_ids' not in s.columns:
            print('no sample_ids column in', f, '- rerun pa_sites.py', flush=True); continue
        s = s[(s.aa == aa_t) & (s['mod'].isin(mods)) & (s.n_psm >= min_psm)].copy()
        if len(s) < 300: continue
        s['sids'] = s.sample_ids.fillna('').map(lambda v: {x for x in str(v).split(',') if x})
        all_samples = sorted({x for v in s.sids for x in v})
        if len(all_samples) < 4:
            res.append(dict(target=f'{src}_{aa_t}', n_sites=int(len(s)), n_samples=len(all_samples),
                            skipped='fewer than 4 samples, cannot hold experiments out'))
            print(f'{src}_{aa_t}: only {len(all_samples)} samples, skipped', flush=True); continue

        rng = np.random.default_rng(0)
        held = set(rng.choice(all_samples, max(1, len(all_samples) // 4), replace=False))
        train_only = s[s.sids.map(lambda v: bool(v - held))]
        held_only = s[s.sids.map(lambda v: bool(v) and not (v - held))]

        prots = set(s.protein)
        df = candidates(seqs, aa_t, prots)
        df['cl'] = df.protein.map(clus).fillna(df.protein)
        tr_keys = set(zip(train_only.protein, train_only.pos))
        ho_keys = set(zip(held_only.protein, held_only.pos))
        key = list(zip(df.protein, df.pos))
        df['y_train'] = [int(k in tr_keys) for k in key]
        df['y_heldout'] = [int(k in ho_keys) for k in key]

        cids = df.cl.unique()
        tc = set(rng.choice(cids, max(1, int(0.25 * len(cids))), replace=False))
        trn = df[~df.cl.isin(tc)]
        tst = df[df.cl.isin(tc) & (df.y_train == 0)]

        rec = dict(target=f'{src}_{aa_t}', min_psm=min_psm, n_sites=int(len(s)),
                   n_samples_total=len(all_samples), n_samples_held_out=len(held),
                   n_train_positives=int(trn.y_train.sum()), n_test_rows=int(len(tst)),
                   n_heldout_only_in_test=int(tst.y_heldout.sum()))
        if trn.y_train.nunique() == 2 and tst.y_heldout.nunique() == 2 and tst.y_heldout.sum() >= 30:
            m = HistGradientBoostingClassifier(max_depth=3, learning_rate=0.1, max_iter=200, random_state=0)
            m.fit(trn[LEN], trn.y_train)
            p = m.predict_proba(tst[LEN])[:, 1]
            wp, npro = within_protein(tst.y_heldout.values, p, tst.protein.values)
            rec.update(auroc_heldout_experiment_sites=float(roc_auc_score(tst.y_heldout, p)),
                       within_protein_auroc=wp, n_proteins=npro)
            ref = df[df.cl.isin(tc)]
            pr = m.predict_proba(ref[LEN])[:, 1]
            wr, nr = within_protein(ref.y_train.values, pr, ref.protein.values)
            rec.update(reference_auroc_training_sample_labels=float(roc_auc_score(ref.y_train, pr)),
                       reference_within_protein=wr, reference_n_proteins=nr)
            rec['approx_se_auroc'] = float(0.5 / np.sqrt(int(tst.y_heldout.sum())))
        else:
            rec['skipped'] = 'too few held-out-sample-only positives in held-out clusters'
        res.append(rec)
        json.dump(res, open(out, 'w'), indent=1)
        print(rec['target'], 'heldout-exp', rec.get('auroc_heldout_experiment_sites'),
              'ref', rec.get('reference_auroc_training_sample_labels'),
              'n_pos', rec.get('n_heldout_only_in_test'), flush=True)


if __name__ == '__main__':
    main()
