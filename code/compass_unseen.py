"""GATE 2: which of our test rows did COMPASS-PTM actually never see in training?

Section AA reports COMPASS-PTM's AUROC on our rows in strata named 'unseen_omnik' and
'unseen_both'. Those strata were built from OmniK's and DeepMVP's training sites. COMPASS's own
training sites were NOT in hand at the time, so for COMPASS even the most conservative stratum was
UNVERIFIED, not proven-unseen -- and a margin measured on sites a competitor memorised is not a
margin in generalisation. Their stage-1 train and valid CSVs are now on disk, so this closes it.

Their CSV carries Uniprot_ID, Start, End, Peptide_sequence, Sites (1-based positions as a stringly
list), PTMs (a parallel list of PTM names) and the full Sequence. We take the (accession, position,
PTM) triples straight from Sites x PTMs, and also record which accessions appear at all, because a
site can be learned through its protein even when that exact position is not labelled.

Outputs a parquet of per-row flags keyed by (protein, pos) for every target, so allcmp.py can add
'unseen_compass' and 'unseen_all' strata without re-reading 443 MB of CSV.

Usage: compass_unseen.py <compass_stage1_dir> <candidates_dir> <out_parquet> <out_json>
"""
import sys, os, json, ast
import numpy as np, pandas as pd

STAGE1, CDIR, OUTPQ, OUTJS = sys.argv[1:5]
TARGETS = {'acetyl_K': ('K', 'Acetylation'), 'ubiquitin_K': ('K', 'Ubiquitination'),
           'methyl_K': ('K', 'Methylation'), 'methyl_R': ('R', 'Methylation')}

site_ptm = set()      # (accession, position, PTM) -- labelled positive in their training data
site_any = set()      # (accession, position)      -- labelled positive for ANY PTM
prot_seen = set()     # accession appears in their training data at all
pep_span = {}         # accession -> list of (start, end) peptide spans they trained on
nrows = 0
for fn in ('train_data.csv', 'valid_data.csv'):
    path = os.path.join(STAGE1, fn)
    for chunk in pd.read_csv(path, usecols=['Uniprot_ID', 'Start', 'End', 'Sites', 'PTMs'],
                             chunksize=200_000):
        nrows += len(chunk)
        for acc, st, en, sites, ptms in chunk.itertuples(index=False):
            acc = str(acc)
            prot_seen.add(acc)
            pep_span.setdefault(acc, []).append((int(st), int(en)))
            try:
                ss = ast.literal_eval(sites) if isinstance(sites, str) else []
                pp = ast.literal_eval(ptms) if isinstance(ptms, str) else []
            except (ValueError, SyntaxError):
                continue
            if len(ss) != len(pp):
                continue
            for s_, p_ in zip(ss, pp):
                q = int(s_)
                site_any.add((acc, q))
                site_ptm.add((acc, q, str(p_)))
        print(f'  {fn}: {nrows} rows so far, {len(site_ptm)} triples', flush=True)
print(f'COMPASS training data: {nrows} peptides, {len(prot_seen)} accessions, '
      f'{len(site_any)} distinct labelled sites, {len(site_ptm)} (site,PTM) triples', flush=True)

# collapse peptide spans per accession into sorted arrays for a fast covered-position test
span = {a: (np.array([x[0] for x in v]), np.array([x[1] for x in v])) for a, v in pep_span.items()}


def covered(acc, q):
    if acc not in span:
        return False
    st, en = span[acc]
    return bool(((st <= q) & (q <= en)).any())


rep = {'compass_train_peptides': nrows, 'compass_train_accessions': len(prot_seen),
       'compass_train_sites': len(site_any), 'compass_train_site_ptm': len(site_ptm),
       'per_target': {}}
frames = []
for target, (aa, ptm) in TARGETS.items():
    d = pd.read_parquet(os.path.join(CDIR, f'candidates_{aa}.parquet'))
    d = d[(d[f'inscope_{target}'] == 1) & (d.split == 'test')].reset_index(drop=True)
    pk = list(zip(d.protein.astype(str), d['pos'].astype(int)))
    y = d[f'y_{target}'].values.astype(int)
    f = pd.DataFrame({
        'target': target,
        'protein': [a for a, _ in pk],
        'pos': [q for _, q in pk],
        'y': y,
        'compass_site_ptm': [(a, q, ptm) in site_ptm for a, q in pk],
        'compass_site_any': [(a, q) in site_any for a, q in pk],
        'compass_protein': [a in prot_seen for a, _ in pk],
        'compass_peptide_covered': [covered(a, q) for a, q in pk],
    })
    frames.append(f)
    pos = f.y.values == 1
    rep['per_target'][target] = {
        'n_test_rows': int(len(f)), 'n_pos': int(pos.sum()),
        'positives_in_compass_training_for_this_ptm': round(float(f.compass_site_ptm[pos].mean()), 4),
        'positives_in_compass_training_any_ptm': round(float(f.compass_site_any[pos].mean()), 4),
        'positives_whose_protein_compass_saw': round(float(f.compass_protein[pos].mean()), 4),
        'positives_inside_a_compass_training_peptide': round(float(f.compass_peptide_covered[pos].mean()), 4),
        'all_rows_whose_protein_compass_saw': round(float(f.compass_protein.mean()), 4),
    }
    r = rep['per_target'][target]
    print(f'\n{target}: {len(f)} test rows, {int(pos.sum())} positives', flush=True)
    print(f'   positives COMPASS was trained on for THIS PTM : '
          f'{r["positives_in_compass_training_for_this_ptm"]*100:.1f}%', flush=True)
    print(f'   positives labelled in its training for any PTM: '
          f'{r["positives_in_compass_training_any_ptm"]*100:.1f}%', flush=True)
    print(f'   positives inside one of its training peptides : '
          f'{r["positives_inside_a_compass_training_peptide"]*100:.1f}%', flush=True)
    print(f'   positives whose PROTEIN it saw                : '
          f'{r["positives_whose_protein_compass_saw"]*100:.1f}%', flush=True)

pd.concat(frames, ignore_index=True).to_parquet(OUTPQ, index=False)
json.dump(rep, open(OUTJS, 'w'), indent=1)
print('\nwrote', OUTPQ, 'and', OUTJS, flush=True)
