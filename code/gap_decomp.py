"""Decompose the DeepMVP transport gap: are their POSITIVES easier, or their NEGATIVES easier?

Sections N and O eliminated digestion-geometry composition and internal leakage as explanations
for the released ensemble scoring 0.9862 on its own benchmark and 0.7536 on ours. The remaining
candidate was label provenance / negative selection, unisolated. This isolates it.

Four AUROCs from the SAME model and the SAME scores, differing only in which positives and which
negatives are pooled:
      A = their test (id<=70%) positives      B = their test negatives
      C = our test positives, UNSEEN only     D = our test negatives, UNSEEN only
  AUROC(A|B) their benchmark      AUROC(A|D) their positives, our negatives
  AUROC(C|B) our positives, their negatives   AUROC(C|D) our benchmark

If A|D stays high and C|B falls, the gap lives in the POSITIVES: their positive sites are more
confidently modified / easier. If C|B stays high and A|D falls, it lives in the NEGATIVES.

'unseen' restricts our rows to (protein,pos) absent from their training file, so their
memorisation of our positives cannot carry the comparison. Scores are produced in ONE pass per
row set with their own released weights and code path, so no scaling or recalibration is implied
across the four cells: it is one score function throughout.

Caveat that limits this test: the four cells mix different proteins, so protein composition
varies between cells. It separates positives from negatives, which is what it is for; it does not
control protein identity.

Usage: gap_decomp.py <model_dir> <fasta> <all_data_dir> <candidates_dir> <audit_dir> <out_json>
"""
import sys, os, json, tempfile
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import run_deepmvp as R

MDIR, FA, DDIR, CDIR, AUD, OUT = sys.argv[1:7]
PTMS = {'acetyl_K': ('acetylation_k', 'acet_k', 'K'),
        'ubiquitin_K': ('ubiquitination_k', 'ubi_k', 'K')}

seqs = R.read_fasta_ids(FA)
res = json.load(open(OUT)) if os.path.exists(OUT) else {}
tmp = tempfile.mkdtemp(prefix='gap_', dir=os.path.dirname(OUT))

for target, (folder, prefix, aa) in PTMS.items():
    if target in res:
        print(f'{target}: already done', flush=True)
        continue
    md = os.path.join(MDIR, folder)
    tep = os.path.join(DDIR, f'{prefix}_testing_70.tsv')
    if not (os.path.isdir(md) and os.path.exists(tep)):
        continue

    # --- their test rows: score them and keep the labels
    te = pd.read_csv(tep, sep='\t')
    te = te[te.protein.isin(seqs)].reset_index(drop=True)
    s_their = R.predict(md, te, FA, tmp, f'{target}_gap_their')
    if s_their is None:
        print(f'{target}: scoring their rows failed', flush=True)
        continue
    y_their = te.y.values.astype(int)

    # --- our rows: scores already saved by the head-to-head run, aligned to dmvp_rows_*
    sp = os.path.join(AUD, f'dmvp_scores_{target}.npy')
    rp = os.path.join(AUD, f'dmvp_rows_{target}.parquet')
    s_our = np.load(sp)
    r_our = pd.read_parquet(rp)
    assert len(s_our) == len(r_our), f'{target}: our score/row length mismatch'
    y_our = r_our[f'y_{target}'].values.astype(int)

    tr = pd.read_csv(os.path.join(DDIR, f'{prefix}_training.tsv'), sep='\t')
    seen = set(zip(tr.protein.astype(str), tr.pos.astype(int)))
    unseen = np.array([(p, int(q)) not in seen
                       for p, q in zip(r_our.protein.astype(str), r_our['pos'].astype(int))])

    A = s_their[y_their == 1]                      # their positives
    B = s_their[y_their == 0]                      # their negatives
    C = s_our[(y_our == 1) & unseen]               # our positives, unseen by them
    D = s_our[(y_our == 0) & unseen]               # our negatives, unseen by them

    def auc(pos, neg):
        y = np.r_[np.ones(len(pos)), np.zeros(len(neg))]
        s = np.r_[pos, neg]
        return round(float(roc_auc_score(y, s)), 4)

    rec = {'n_their_pos': len(A), 'n_their_neg': len(B), 'n_our_pos': len(C), 'n_our_neg': len(D),
           'their_pos_their_neg': auc(A, B), 'their_pos_OUR_neg': auc(A, D),
           'OUR_pos_their_neg': auc(C, B), 'OUR_pos_OUR_neg': auc(C, D),
           'mean_score_their_pos': round(float(A.mean()), 4),
           'mean_score_their_neg': round(float(B.mean()), 4),
           'mean_score_OUR_pos': round(float(C.mean()), 4),
           'mean_score_OUR_neg': round(float(D.mean()), 4)}
    print(f'=== {target}', flush=True)
    for k, v in rec.items():
        print(f'   {k}: {v}', flush=True)
    res[target] = rec
    json.dump(res, open(OUT, 'w'), indent=1)

json.dump(res, open(OUT, 'w'), indent=1)
print('wrote', OUT, flush=True)
