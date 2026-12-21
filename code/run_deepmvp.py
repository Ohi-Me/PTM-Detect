"""Run the RELEASED DeepMVP ensembles, reproducing their inference exactly, and score them on our frozen test split.

Citing a paper's reported numbers and placing them beside our own is not a controlled comparison: the rows differ, the negatives differ, and the
metric definitions may differ. Running their released weights on OUR rows removes all of that. Every step below was read out of their published
source (github bzhanglab/DeepMVP), not guessed:
  window   lib/DataIO.getPeptideSequence - pad the protein with `flank` X characters each side via str.center, then take [pos-1 : pos+2*flank],
           giving a (2*flank+1)-mer. model.json sets peptide_length per ensemble member, so flank = (peptide_length-1)/2 (28 or 61-mer -> 30).
  encoding lib/PeptideEncode.encodePeptideOneHot - 22 channels ordered ACDEFGHIKLMNPQRSTVWYUB, 'X' left as an all-zero row, unknown residue 0.5.
  ensemble lib/PTModels.dl_models_predict then lib/Utils.combine_rts(method="mean", remove_outlier=True) - drop members outside
           [Q1-1.5*IQR, Q3+1.5*IQR], then average the rest.

SANITY GATE, run before any comparison is reported: score their own TRAINING rows. Their models were fitted on those, so a correct
reimplementation must score them very high. A result near 0.5 would mean the encoding is wrong and every number below is noise, so the check is
reported alongside the results rather than hidden. Validating an encoding on training rows selects nothing and is legitimate.

Each ensemble member runs in its OWN SUBPROCESS. TensorFlow does not release graph memory reliably between load_model calls, even with
clear_session and gc, and that killed two earlier jobs part-way through scoring. Process isolation makes the memory bound per member, not
cumulative.

Usage: python run_deepmvp.py <models_dir> <proteome_fasta> <all_data_dir> <candidates_dir> <out_json>
   or: python run_deepmvp.py --worker <model_h5> <flank> <rows_tsv> <proteome_fasta> <out_npy>
"""
import sys, os, json, subprocess, tempfile
import numpy as np, pandas as pd
from scipy.stats import iqr
from sklearn.metrics import roc_auc_score, average_precision_score

os.environ.setdefault('TF_USE_LEGACY_KERAS', '1')
os.environ.setdefault('TF_CPP_MIN_LOG_LEVEL', '3')

LETTERS = {a: i for i, a in enumerate('ACDEFGHIKLMNPQRSTVWYUB')}
NCH = len(LETTERS)
PTMS = {
    'acetyl_K':    ('acetylation_k',    'acet_k', 'K'),
    'ubiquitin_K': ('ubiquitination_k', 'ubi_k',  'K'),
    'methyl_K':    ('methylation_k',    'met_k',  'K'),
    'methyl_R':    ('methylation_r',    'met_r',  'R'),
}


def read_fasta_ids(path):
    seqs, k, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith('>'):
                if k:
                    seqs[k] = ''.join(buf).replace('#', '')
                k = line[1:].strip().split()[0]; buf = []
            else:
                buf.append(line.strip())
    if k:
        seqs[k] = ''.join(buf).replace('#', '')
    out = {}
    for kk, v in seqs.items():
        out[kk] = v
        if '|' in kk:
            out[kk.split('|')[1]] = v
    return out


def get_window(seq, pos, flank):
    p = seq.center(len(seq) + flank * 2, 'X')
    return p[pos - 1: pos + flank + flank]


def encode(peptides):
    L = len(peptides[0])
    x = np.zeros((len(peptides), L, NCH), dtype=np.float32)
    for r, pep in enumerate(peptides):
        for i, aa in enumerate(pep):
            if aa == 'X':
                continue
            j = LETTERS.get(aa)
            if j is None:
                x[r, i] = 0.5
            else:
                x[r, i, j] = 1.0
    return x


def worker():
    """One ensemble member, one process. Writes scores and exits, so its memory goes back to the OS."""
    h5, flank, rows_tsv, fa, outnpy = sys.argv[2:7]
    flank = int(flank)
    import tf_keras as keras
    seqs = read_fasta_ids(fa)
    rows = pd.read_csv(rows_tsv, sep='\t')
    m = keras.models.load_model(h5, compile=False)
    scores = np.empty(len(rows), dtype=np.float32)
    # Fixed batch shape on every call: m.predict with a ragged tail batch makes tf.function
    # retrace and cache a new concrete function each time, and that cache is what grew until
    # the job was OOM-killed on the larger targets. predict_on_batch with a padded tail keeps
    # exactly one traced shape for the whole run.
    B = 2048
    prot = rows.protein.tolist(); posn = rows.pos.tolist()
    for s in range(0, len(rows), B):
        e = min(s + B, len(rows))
        x = encode([get_window(seqs[prot[k]], int(posn[k]), flank) for k in range(s, e)])
        if len(x) < B:
            x = np.concatenate([x, np.zeros((B - len(x),) + x.shape[1:], dtype=np.float32)], 0)
        scores[s:e] = m.predict_on_batch(x).reshape(-1)[:e - s]
        del x
    np.save(outnpy, scores)


def predict(model_dir, rows, fa, tmpdir, tag):
    man = json.load(open(os.path.join(model_dir, 'model.json')))
    rows_tsv = os.path.join(tmpdir, f'rows_{tag}.tsv')
    rows[['protein', 'pos']].to_csv(rows_tsv, sep='\t', index=False)
    cols = []
    for name, spec in sorted(man['dp_model'].items(), key=lambda kv: int(kv[0])):
        flank = int((spec['peptide_length'] - 1) / 2)
        h5 = os.path.join(model_dir, os.path.basename(spec['model']))
        outnpy = os.path.join(tmpdir, f'sc_{tag}_{name}.npy')
        r = subprocess.run([sys.executable, os.path.abspath(__file__), '--worker',
                            h5, str(flank), rows_tsv, fa, outnpy],
                           capture_output=True, text=True)
        if not os.path.exists(outnpy):
            print(f'    member {name} FAILED: {r.stderr[-400:]}', flush=True)
            continue
        p = np.load(outnpy)
        cols.append(p)
        print(f'    member {name} (len {spec["peptide_length"]}) mean {p.mean():.4f}', flush=True)
        os.remove(outnpy)
    if not cols:
        return None
    M = np.vstack(cols).T
    out = np.empty(len(M), dtype=np.float32)
    for r_ in range(len(M)):
        v = M[r_]
        lo = np.percentile(v, 25) - 1.5 * iqr(v)
        hi = np.percentile(v, 75) + 1.5 * iqr(v)
        kept = v[(v >= lo) & (v <= hi)]
        out[r_] = kept.mean() if len(kept) else v.mean()
    return out


def score(y, p):
    return dict(n=int(len(y)), pos_rate=round(float(np.mean(y)), 4),
                auroc=round(float(roc_auc_score(y, p)), 4),
                auprc=round(float(average_precision_score(y, p)), 4))


def main():
    mdir, fa, ddir, cdir, outp = sys.argv[1:6]
    seqs = read_fasta_ids(fa)
    res = {}
    if os.path.exists(outp):
        try:
            res = json.load(open(outp))      # resume: do not redo targets already scored
        except Exception:
            res = {}
    tmpdir = tempfile.mkdtemp(prefix='dmvp_', dir=os.path.dirname(outp))
    for tgt, (folder, prefix, aa_t) in PTMS.items():
        md = os.path.join(mdir, folder)
        if not os.path.isdir(md):
            continue
        rec = res.get(tgt, {})
        print(f'\n===== {tgt} ({folder})', flush=True)

        if 'sanity_their_training_rows' not in rec:
            trp = os.path.join(ddir, f'{prefix}_training.tsv')
            if os.path.exists(trp):
                tr = pd.read_csv(trp, sep='\t').sample(n=5000, random_state=0)
                tr = tr[tr.protein.isin(seqs)]
                p = predict(md, tr, fa, tmpdir, f'{tgt}_tr')
                if p is not None:
                    rec['sanity_their_training_rows'] = score(tr.y.values, p)
                    a = rec['sanity_their_training_rows']['auroc']
                    rec['sanity_verdict'] = ('encoding reproduced' if a >= 0.85 else
                                             'SUSPECT - too low for rows the model was fitted on')
                    print(f'  SANITY: AUROC {a} -> {rec["sanity_verdict"]}', flush=True)

        rec.setdefault('their_test', {})
        for thr in ['70', '80', '90']:
            if thr in rec['their_test']:
                continue
            tp = os.path.join(ddir, f'{prefix}_testing_{thr}.tsv')
            if not os.path.exists(tp):
                continue
            te = pd.read_csv(tp, sep='\t')
            te = te[te.protein.isin(seqs)]
            p = predict(md, te, fa, tmpdir, f'{tgt}_te{thr}')
            if p is not None:
                rec['their_test'][thr] = score(te.y.values, p)
                print(f'  their test id<={thr}%: {rec["their_test"][thr]}', flush=True)
            res[tgt] = rec; json.dump(res, open(outp, 'w'), indent=1)

        if 'our_test' not in rec:
            cp = os.path.join(cdir, f'candidates_{aa_t}.parquet')
            if os.path.exists(cp):
                d = pd.read_parquet(cp)
                d = d[(d[f'inscope_{tgt}'] == 1) & (d.split == 'test') & (d.protein.isin(seqs))]
                if len(d) and d[f'y_{tgt}'].nunique() == 2:
                    p = predict(md, d, fa, tmpdir, f'{tgt}_our')
                    if p is not None:
                        y = d[f'y_{tgt}'].values
                        rec['our_test'] = score(y, p)
                        wp = [roc_auc_score(g.y, g.s) for _, g in
                              pd.DataFrame({'y': y, 's': p, 'g': d.protein.values}).groupby('g')
                              if g.y.nunique() == 2]
                        rec['our_test']['within_protein_auroc'] = round(float(np.mean(wp)), 4) if wp else None
                        rec['our_test']['n_proteins'] = len(wp)
                        od = os.path.dirname(outp)
                        np.save(os.path.join(od, f'dmvp_scores_{tgt}.npy'), p)
                        d[['protein', 'pos', 'cluster', f'y_{tgt}']].to_parquet(
                            os.path.join(od, f'dmvp_rows_{tgt}.parquet'), index=False)
                        print(f'  OUR frozen test split: {rec["our_test"]}', flush=True)
        res[tgt] = rec
        json.dump(res, open(outp, 'w'), indent=1)
    print('\nwrote', outp, flush=True)


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == '--worker':
        worker()
    else:
        main()
