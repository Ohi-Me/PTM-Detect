"""Does observability-aware geometry add anything to a frozen protein language model? The decisive utility test.

Everything established so far says the K/R-spacing signal is real, replicates on independently built negatives, survives restriction to richly
observed residues, and generalises to unseen experiments. None of that makes it USEFUL. ESM-2 reads the raw sequence, which already contains
every K and R, so in principle it can derive spacing itself. The only honest way to find out is to give one head the embedding, another the
embedding plus the features, and hold everything else identical.

Controls, because "adding features helped" is the easiest result in machine learning to fake:
  esm+win   - adds a one-hot window block of comparable width instead of geometry. If ANY extra block helps, the gain is head capacity, not
              geometry, and the geometry result means nothing.
  esm+shuf  - adds the geometry features shuffled WITHIN the split, destroying the site-to-feature correspondence while preserving every
              marginal distribution. Must not help. If it does, the pipeline leaks.
  geo, cov, obs, win - each feature block alone, so the comparison reports what each contributes rather than only the best combination.

Statistics: test clusters are the resampling unit, since residues within a protein and homologs within a cluster are not independent. Headline
numbers carry cluster-bootstrap intervals, and model-vs-model differences use a PAIRED cluster bootstrap on the same resamples, which is the
comparison that supports a claim of improvement. Several seeds are averaged so a single lucky initialisation cannot carry a conclusion.

Model selection, early stopping and thresholds use the validation split ONLY. Test is touched once, for the final numbers.

Usage: python compare_models.py <candidates_dir> <esm_dir> <proteome_fasta> <out_json> [--targets a,b] [--seeds 3] [--boot 1000]
"""
import sys, os, json, time
import numpy as np, pandas as pd, torch, torch.nn as nn
from sklearn.metrics import roc_auc_score, average_precision_score, brier_score_loss
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vis_pilot import read_fasta

GEO = ['len_cleaved', 'len_missed', 'obs_cleaved', 'obs_missed', 'before_in_pep']
COV = ['n_cover', 'n_ends_at', 'n_spans']
AAS = 'ACDEFGHIKLMNPQRSTVWYX'
WIN = 15  # +-15 residues -> 31-mer, matching the window published PTM predictors typically use


def onehot_windows(seqs, prot, pos):
    """31-mer one-hot around each site; out-of-range padded as X."""
    out = np.zeros((len(prot), (2 * WIN + 1) * len(AAS)), dtype=np.float32)
    ai = {a: i for i, a in enumerate(AAS)}
    for r, (p, i) in enumerate(zip(prot, pos)):
        s = seqs.get(p, '')
        for k, j in enumerate(range(i - 1 - WIN, i + WIN)):
            c = s[j] if 0 <= j < len(s) else 'X'
            out[r, k * len(AAS) + ai.get(c, ai['X'])] = 1.0
    return out


class Head(nn.Module):
    """One architecture for every model, so differences come from the inputs and nothing else."""
    def __init__(self, d, hidden=256, p=0.3):
        super().__init__()
        self.net = nn.Sequential(nn.Linear(d, hidden), nn.ReLU(), nn.Dropout(p),
                                 nn.Linear(hidden, hidden // 2), nn.ReLU(), nn.Dropout(p),
                                 nn.Linear(hidden // 2, 1))
    def forward(self, x):
        return self.net(x).squeeze(-1)


def train_eval(Xtr, ytr, Xva, yva, Xte, seed, dev, epochs=40, patience=5, bs=4096, lr=1e-3):
    torch.manual_seed(seed); np.random.seed(seed)
    mu, sd = Xtr.mean(0, keepdims=True), Xtr.std(0, keepdims=True) + 1e-6   # fitted on TRAIN only
    f = lambda X: torch.from_numpy(((X - mu) / sd).astype(np.float32))
    xtr, xva, xte = f(Xtr), f(Xva), f(Xte)
    ttr = torch.from_numpy(ytr.astype(np.float32))
    m = Head(Xtr.shape[1]).to(dev)
    opt = torch.optim.AdamW(m.parameters(), lr=lr, weight_decay=1e-2)
    pw = torch.tensor([max(1.0, (ytr == 0).sum() / max(1, (ytr == 1).sum()))], device=dev)
    lossf = nn.BCEWithLogitsLoss(pos_weight=pw)
    n = len(xtr); best, best_state, bad = -1, None, 0
    for ep in range(epochs):
        m.train(); perm = torch.randperm(n)
        for k in range(0, n, bs):
            idx = perm[k:k + bs]
            opt.zero_grad()
            loss = lossf(m(xtr[idx].to(dev)), ttr[idx].to(dev))
            loss.backward(); opt.step()
        m.eval()
        with torch.no_grad():
            pv = torch.sigmoid(torch.cat([m(xva[k:k + 65536].to(dev)).cpu() for k in range(0, len(xva), 65536)])).numpy()
        ap = average_precision_score(yva, pv) if len(np.unique(yva)) == 2 else 0.0
        if ap > best:
            best, best_state, bad = ap, {k: v.detach().clone() for k, v in m.state_dict().items()}, 0
        else:
            bad += 1
            if bad >= patience:
                break
    m.load_state_dict(best_state); m.eval()
    with torch.no_grad():
        pt = torch.sigmoid(torch.cat([m(xte[k:k + 65536].to(dev)).cpu() for k in range(0, len(xte), 65536)])).numpy()
        pv = torch.sigmoid(torch.cat([m(xva[k:k + 65536].to(dev)).cpu() for k in range(0, len(xva), 65536)])).numpy()
    return pt, pv, best


def within_protein(y, s, prot):
    df = pd.DataFrame({'y': y, 's': s, 'g': prot}); a = []
    for _, g in df.groupby('g'):
        if g.y.nunique() == 2:
            a.append(roc_auc_score(g.y, g.s))
    return (float(np.mean(a)) if a else None), len(a)


def main():
    cdir, edir, fa, outp = sys.argv[1:5]
    seeds = int(sys.argv[sys.argv.index('--seeds') + 1]) if '--seeds' in sys.argv else 3
    nboot = int(sys.argv[sys.argv.index('--boot') + 1]) if '--boot' in sys.argv else 1000
    want = sys.argv[sys.argv.index('--targets') + 1].split(',') if '--targets' in sys.argv else \
        ['acetyl_K', 'ubiquitin_K', 'methyl_K', 'methyl_R']
    dev = 'cuda' if torch.cuda.is_available() else 'cpu'
    seqs = read_fasta(fa)
    print('device', dev, flush=True)

    results = {}
    for target in want:
        aa_t = target[-1]
        cand = pd.read_parquet(os.path.join(cdir, f'candidates_{aa_t}.parquet'))
        if f'y_{target}' not in cand.columns:
            print('no label for', target, flush=True); continue
        d = cand[cand[f'inscope_{target}'] == 1].reset_index(drop=True)
        ix = pd.read_parquet(os.path.join(edir, f'esm_{aa_t}_index.parquet'))
        E = np.load(os.path.join(edir, f'esm_{aa_t}.f16.npy'), mmap_mode='r')
        d = d.merge(ix, on=['protein', 'pos'], how='inner')          # key join, never positional
        y = d[f'y_{target}'].values.astype(np.int64)
        print(f'\n=== {target}: {len(d)} candidates, {y.sum()} positives '
              f'({100*y.mean():.2f}%), {d.cluster.nunique()} clusters', flush=True)
        if y.sum() < 500:
            results[target] = {'skipped': f'only {int(y.sum())} positives'}; continue

        esm = np.asarray(E[d.row.values], dtype=np.float32)
        geo = d[GEO].values.astype(np.float32)
        cov = d[COV].values.astype(np.float32)
        win = onehot_windows(seqs, d.protein.values, d.pos.values)
        rng = np.random.default_rng(0)
        shuf = geo.copy()
        for sp in d.split.unique():                                  # shuffle WITHIN split, preserving marginals
            m_ = (d.split == sp).values
            shuf[m_] = geo[m_][rng.permutation(m_.sum())]

        # builders, not materialised matrices: a concatenated esm+win block is 2 GB on its own, and holding
        # every combination at once is what killed the first run
        blocks = {
            'geo': lambda: geo, 'cov': lambda: cov, 'obs': lambda: np.hstack([geo, cov]), 'win': lambda: win,
            'esm': lambda: esm, 'esm+geo': lambda: np.hstack([esm, geo]),
            'esm+obs': lambda: np.hstack([esm, geo, cov]),
            'esm+win': lambda: np.hstack([esm, win]), 'esm+shuf': lambda: np.hstack([esm, shuf]),
        }
        tr, va, te = (d.split == 'train').values, (d.split == 'val').values, (d.split == 'test').values
        print(f'  split sizes train={tr.sum()} val={va.sum()} test={te.sum()}; '
              f'test positives={int(y[te].sum())}', flush=True)

        preds, rec = {}, {}
        for name, build in blocks.items():
            X = np.ascontiguousarray(build(), dtype=np.float32)
            t0 = time.time(); ps = []
            for s in range(seeds):
                pt, pv, vap = train_eval(X[tr], y[tr], X[va], y[va], X[te], 1000 + s, dev)
                ps.append(pt)
            p = np.mean(ps, axis=0)
            preds[name] = p
            wp, npro = within_protein(y[te], p, d.protein.values[te])
            rec[name] = dict(dim=int(X.shape[1]),
                             auroc=float(roc_auc_score(y[te], p)),
                             auprc=float(average_precision_score(y[te], p)),
                             brier=float(brier_score_loss(y[te], p)),
                             within_protein_auroc=wp, n_proteins=npro,
                             seconds=round(time.time() - t0, 1))
            print(f'  {name:9s} d={X.shape[1]:5d}  AUROC {rec[name]["auroc"]:.4f}  '
                  f'AUPRC {rec[name]["auprc"]:.4f}  wp {wp if wp is None else round(wp,4)}  '
                  f'({rec[name]["seconds"]}s)', flush=True)
            del X

        # persist predictions first: two runs were killed during bootstrapping, discarding completed fits
        np.savez_compressed(outp.replace('.json', f'_{target}_preds.npz'),
                            y=y[te], cluster=d.cluster.values[te].astype(str),
                            protein=d.protein.values[te].astype(str),
                            covsum=d[COV].sum(axis=1).values[te],
                            **{k: v.astype(np.float32) for k, v in preds.items()})
        print('  saved predictions for', target, flush=True)

        # ---- cluster bootstrap: resample test CLUSTERS, not residues
        del esm, win, shuf, blocks          # nothing below needs the feature matrices
        tc = d.cluster.values[te]; yte = y[te]
        uc = np.unique(tc)
        bycl = {c: np.where(tc == c)[0] for c in uc}     # computed ONCE
        bidx = []
        rng2 = np.random.default_rng(7)
        for _ in range(nboot):
            pick = rng2.choice(uc, len(uc), replace=True)
            bidx.append(np.concatenate([bycl[c] for c in pick]))
        for name, p in preds.items():
            vals = [roc_auc_score(yte[b], p[b]) for b in bidx if len(np.unique(yte[b])) == 2]
            rec[name]['auroc_ci95'] = [float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))]
        # paired deltas on the SAME resamples
        deltas = {}
        for a, b in [('esm+geo', 'esm'), ('esm+obs', 'esm'), ('esm+win', 'esm'), ('esm+shuf', 'esm'),
                     ('esm+geo', 'esm+shuf'), ('esm+obs', 'esm+shuf'), ('esm+geo', 'esm+win'),
                     ('esm+obs', 'esm+geo'), ('obs', 'geo'), ('esm', 'win'), ('obs', 'win')]:
            dv = [roc_auc_score(yte[bi], preds[a][bi]) - roc_auc_score(yte[bi], preds[b][bi])
                  for bi in bidx if len(np.unique(yte[bi])) == 2]
            deltas[f'{a} - {b}'] = dict(mean=float(np.mean(dv)),
                                        ci95=[float(np.percentile(dv, 2.5)), float(np.percentile(dv, 97.5))],
                                        frac_positive=float(np.mean(np.array(dv) > 0)))
            print(f'  D {a} - {b}: {np.mean(dv):+.4f} '
                  f'[{np.percentile(dv,2.5):+.4f},{np.percentile(dv,97.5):+.4f}]', flush=True)
        # Coverage features score 0.80 pooled but only 0.63 within protein, i.e. they separate PROTEINS more than
        # sites, so part of any gain could be predicting detection rather than modification. Re-score every model on
        # the subset of test rows that are ALL well covered, where coverage can no longer act as that proxy.
        covsum = d[COV].sum(axis=1).values[te]
        wellcov = covsum >= np.percentile(covsum, 50)
        rec_wc = {}
        if wellcov.sum() > 200 and len(np.unique(yte[wellcov])) == 2:
            for name, p in preds.items():
                wp2, np2 = within_protein(yte[wellcov], p[wellcov], d.protein.values[te][wellcov])
                rec_wc[name] = dict(auroc=float(roc_auc_score(yte[wellcov], p[wellcov])),
                                    auprc=float(average_precision_score(yte[wellcov], p[wellcov])),
                                    within_protein_auroc=wp2)
            print('  -- well-covered half (n=%d, pos=%d): esm %.4f  esm+obs %.4f  obs %.4f' % (
                int(wellcov.sum()), int(yte[wellcov].sum()), rec_wc['esm']['auroc'],
                rec_wc['esm+obs']['auroc'], rec_wc['obs']['auroc']), flush=True)

        results[target] = dict(n=int(len(d)), n_pos=int(y.sum()), well_covered_half=rec_wc, n_clusters=int(d.cluster.nunique()),
                               n_test=int(te.sum()), n_test_pos=int(yte.sum()),
                               n_test_clusters=int(len(uc)), seeds=seeds, models=rec, paired_deltas=deltas)
        json.dump(results, open(outp, 'w'), indent=1)
    json.dump(results, open(outp, 'w'), indent=1)
    print('\nwrote', outp, flush=True)


if __name__ == '__main__':
    main()
