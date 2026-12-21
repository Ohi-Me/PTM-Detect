"""Is the digestion-geometry signal mass-spectrometry detection bias, or modification biology?

This is the test the study-held-out split could NOT settle. Holding out whole experiments rules
out corpus- and lab-specific ascertainment, but every experiment in PeptideAtlas is digested with
trypsin (protease ids 1 and 10 are 'Trypsin' and 'Trypsin and LysC'; both cleave after K/R), so a
bias that is universal to tryptic proteomics survives that control untouched.

UniProt evidence codes give an independent channel. For a MOD_RES line:
  ECO:0007744 (ECO:0000244 in older releases) = combinatorial evidence used in manual assertion,
      which in UniProt PTM practice is the large-scale mass-spectrometry proteomics tag.
  ECO:0000269 = experimental evidence from a publication, i.e. small-scale work: antibodies,
      site-directed mutagenesis, radiolabelling, structures.

Define two positive sets among the SAME candidate residues and score them with the SAME models:
  ms_only   annotated with the MS tag and NOT with ECO:0000269
  nonms     annotated with ECO:0000269 and NOT with the MS tag
Negatives are candidates of the same residue type with no UniProt annotation of that modification.

Reading:
  geometry predicts ms_only but NOT nonms  -> the signal is MS detection bias, and our feature
      predicts reportability rather than modification. That would be a negative result for the
      biological reading and must be reported as one.
  geometry predicts both about equally     -> the signal is not specific to the MS channel.

Known confounds, not removable, to be stated with the numbers:
  - nonms sites are concentrated in intensively studied proteins (histones above all for
    methylation), which are short and K/R-rich, so their geometry is atypical. The within-protein
    AUROC and the protein counts are reported for exactly this reason.
  - Many nonms sites were first discovered by MS and later validated by a small-scale study, so
    the two channels are not independent; this biases the test TOWARDS finding agreement.
  - Absence of a UniProt annotation is not evidence of absence.

Scores are NOT refitted here. They are the frozen test-split predictions from the model
comparison, so nothing in this analysis can leak: every row scored was in a held-out cluster.

Usage: evidence_channel.py <candidates_dir> <audit_dir> <modres_tsv> <proteome_fasta> <out_json>
"""
import sys, os, json
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

CDIR, AUD, MODRES, FA, OUT = sys.argv[1:6]
BOOT = int(sys.argv[6]) if len(sys.argv) > 6 else 1000

TYPES = {
    'acetyl_K':    ('K', ['N6-acetyllysine']),
    'methyl_K':    ('K', ['N6-methyllysine', 'N6,N6-dimethyllysine', 'N6,N6,N6-trimethyllysine']),
    'methyl_R':    ('R', ['Omega-N-methylarginine', 'Asymmetric dimethylarginine',
                          'Symmetric dimethylarginine']),
    'ubiquitin_K': ('K', []),      # UniProt records ubiquitination as CROSSLNK, not MOD_RES
}
MODELS = ['geo', 'obs', 'esm', 'esm+geo', 'esm+obs', 'win']


def read_fasta(p):
    seqs, k, buf = {}, None, []
    for line in open(p):
        if line.startswith('>'):
            if k:
                seqs[k] = ''.join(buf)
            k = line.split('|')[1] if '|' in line else line[1:].split()[0]
            buf = []
        else:
            buf.append(line.strip())
    if k:
        seqs[k] = ''.join(buf)
    return seqs


def boot_auroc(y, s, cl, boot):
    uc = np.unique(cl)
    bycl = {c: np.where(cl == c)[0] for c in uc}
    rng = np.random.default_rng(0)
    v = []
    for _ in range(boot):
        pick = rng.choice(uc, len(uc), replace=True)
        idx = np.concatenate([bycl[c] for c in pick])
        yy = y[idx]
        if yy.min() == yy.max():
            continue
        v.append(roc_auc_score(yy, s[idx]))
    if not v:
        return None
    return [round(float(np.percentile(v, 2.5)), 4), round(float(np.percentile(v, 97.5)), 4)]


seqs = read_fasta(FA)
md = pd.read_csv(MODRES, sep='\t')
md['eco'] = md.eco.fillna('')
md['is_ms'] = md.eco.str.contains('ECO:0007744|ECO:0000244')
md['is_exp'] = md.eco.str.contains('ECO:0000269')

res = {}
for target, (aa, mods) in TYPES.items():
    if not mods:
        print(f'{target}: skipped (not a MOD_RES feature in UniProt)', flush=True)
        continue
    npz = os.path.join(AUD, f'cmp2_{target}_{target}_preds.npz')
    if not os.path.exists(npz):
        print(f'{target}: skip, no predictions', flush=True)
        continue

    d = pd.read_parquet(os.path.join(CDIR, f'candidates_{aa}.parquet'))
    d = d[(d[f'inscope_{target}'] == 1) & (d.split == 'test')].reset_index(drop=True)
    z = np.load(npz, allow_pickle=True)

    # alignment gate: the npz must be these rows, in this order
    if not (len(z['y']) == len(d)
            and bool((z['y'].astype(int) == d[f'y_{target}'].values.astype(int)).all())
            and bool((z['protein'].astype(str) == d.protein.astype(str).values).all())
            and bool((z['cluster'].astype(str) == d.cluster.astype(str).values).all())):
        print(f'{target}: ABORT - prediction rows do not match the candidate test rows', flush=True)
        res[target] = {'error': 'row misalignment'}
        continue

    m = md[md['mod'].isin(mods) & (md.aa == aa)]
    # position-convention gate: UniProt pos must name the same residue in OUR proteome
    chk = m[m.acc.isin(seqs)]
    good = sum(1 for a, p_, r_ in zip(chk.acc, chk.pos, chk.aa)
               if 0 < int(p_) <= len(seqs[a]) and seqs[a][int(p_) - 1] == r_)
    frac = good / max(1, len(chk))
    print(f'{target}: UniProt residue-match {frac:.3f} on {len(chk)} annotated sites', flush=True)
    if frac < 0.95:
        print(f'{target}: ABORT - UniProt positions disagree with our proteome', flush=True)
        res[target] = {'error': f'position convention mismatch {frac:.3f}'}
        continue

    ms_only = set(zip(m[m.is_ms & ~m.is_exp].acc, m[m.is_ms & ~m.is_exp].pos.astype(int)))
    nonms = set(zip(m[m.is_exp & ~m.is_ms].acc, m[m.is_exp & ~m.is_ms].pos.astype(int)))
    anyann = set(zip(m.acc, m.pos.astype(int)))

    key = list(zip(d.protein.astype(str), d.pos.astype(int)))
    in_ms = np.array([k in ms_only for k in key])
    in_nm = np.array([k in nonms for k in key])
    in_any = np.array([k in anyann for k in key])
    neg = ~in_any                      # no UniProt annotation of this modification at all

    rec = {'n_test_rows': int(len(d)), 'uniprot_residue_match': round(frac, 4),
           'n_ms_only_in_test': int(in_ms.sum()), 'n_nonms_in_test': int(in_nm.sum()),
           'n_negatives': int(neg.sum())}
    print(f'  {target}: ms_only {int(in_ms.sum())}, nonms {int(in_nm.sum())}, '
          f'negatives {int(neg.sum())}', flush=True)

    for chan, pos_mask in [('ms_only', in_ms), ('nonms', in_nm)]:
        if pos_mask.sum() < 25:
            print(f'  {target}/{chan}: too few positives ({int(pos_mask.sum())}), skipped', flush=True)
            rec[chan] = {'n_pos': int(pos_mask.sum()), 'note': 'underpowered, not evaluated'}
            continue
        sel = pos_mask | neg
        y = pos_mask[sel].astype(int)
        cl = d.cluster.astype(str).values[sel]
        prot = d.protein.astype(str).values[sel]
        out = {'n_pos': int(y.sum()), 'n': int(sel.sum()),
               'n_proteins_with_pos': int(pd.Series(prot[y == 1]).nunique())}
        for k in MODELS:
            if k not in z.files:
                continue
            s = z[k].astype(np.float64)[sel]
            wp = [roc_auc_score(g.y, g.s) for _, g in
                  pd.DataFrame({'y': y, 's': s, 'g': prot}).groupby('g') if g.y.nunique() == 2]
            out[k] = {'auroc': round(float(roc_auc_score(y, s)), 4),
                      'auroc_ci95': boot_auroc(y, s, cl, BOOT),
                      'within_protein_auroc': round(float(np.mean(wp)), 4) if wp else None,
                      'n_proteins': len(wp)}
            print(f'  {target}/{chan} {k}: {out[k]}', flush=True)
        rec[chan] = out

    # paired difference between channels, for the models that were scored in both
    if isinstance(rec.get('ms_only'), dict) and isinstance(rec.get('nonms'), dict):
        diff = {}
        for k in MODELS:
            a = rec['ms_only'].get(k)
            b = rec['nonms'].get(k)
            if isinstance(a, dict) and isinstance(b, dict):
                diff[k] = round(a['auroc'] - b['auroc'], 4)
        rec['auroc_ms_minus_nonms'] = diff
        print(f'  {target} AUROC(ms_only) - AUROC(nonms): {diff}', flush=True)

    res[target] = rec
    json.dump(res, open(OUT, 'w'), indent=1)

json.dump(res, open(OUT, 'w'), indent=1)
print('wrote', OUT, flush=True)
