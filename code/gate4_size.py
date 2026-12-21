"""GATE 4 (sizing): can we run the SYMMETRIC control -- our model on THEIR test set, THEIR labels?

Section AB showed that >=64% of our test positives are residues COMPASS was explicitly trained to
call negative. That makes our margin on our rows uninterpretable as model quality, and the only
experiment that resolves the direction is the mirror image: score OUR model on THEIR test peptides
under THEIR labels. Before promising it, we check whether it is possible at all.

Two hard requirements on their test proteins:
  1. ESM-2 650M embeddings -- obtainable for any sequence, but needs GPU time and disk.
  2. Our observability features -- len_cleaved, len_missed, obs_cleaved, obs_missed, before_in_pep,
     n_cover, n_ends_at, n_spans. These are DERIVED FROM OBSERVED MS PEPTIDE EVIDENCE in our
     PeptideAtlas/PRIDE corpus, which covers the human reference proteome only. For a protein with
     no evidence in that corpus the coverage features are structurally zero, which is not a
     measurement -- it is an absence. So the symmetric control is only honest on the intersection.

This reports the size of that intersection, by accession and by labelled site, so the decision to
run or to drop the control is made on numbers rather than on hope.

Usage: gate4_size.py <compass_stage1_dir> <candidates_dir> <out_json>
"""
import sys, os, json, ast
import numpy as np, pandas as pd

STAGE1, CDIR, OUT = sys.argv[1:4]
PTM_TO_TARGET = {('Acetylation', 'K'): 'acetyl_K', ('Ubiquitination', 'K'): 'ubiquitin_K',
                 ('Methylation', 'K'): 'methyl_K', ('Methylation', 'R'): 'methyl_R'}

ours = {}
for aa in ('K', 'R'):
    d = pd.read_parquet(os.path.join(CDIR, f'candidates_{aa}.parquet'))
    ours[aa] = d
our_prot = set()
for aa in ('K', 'R'):
    our_prot |= set(ours[aa].protein.astype(str))
# proteins for which we actually have observed-peptide evidence (non-zero coverage anywhere)
cov_prot = set()
for aa in ('K', 'R'):
    d = ours[aa]
    nz = d.groupby(d.protein.astype(str))[['n_cover', 'n_spans']].max().sum(axis=1)
    cov_prot |= set(nz[nz > 0].index)
print(f'our proteome: {len(our_prot)} proteins, {len(cov_prot)} with observed MS peptide evidence',
      flush=True)

t = pd.read_csv(os.path.join(STAGE1, 'test_data.csv'),
                usecols=['Uniprot_ID', 'Start', 'End', 'Sites', 'PTMs', 'Sequence'])
t['Uniprot_ID'] = t.Uniprot_ID.astype(str)
their_prot = set(t.Uniprot_ID)
print(f'their test set: {len(t)} peptides over {len(their_prot)} accessions', flush=True)

inter_all = their_prot & our_prot
inter_cov = their_prot & cov_prot
rep = {'their_test_peptides': int(len(t)), 'their_test_accessions': len(their_prot),
       'our_accessions': len(our_prot), 'our_accessions_with_ms_evidence': len(cov_prot),
       'intersection_any': len(inter_all), 'intersection_with_ms_evidence': len(inter_cov),
       'per_target': {}}
print(f'intersection: {len(inter_all)} accessions ({len(inter_all)/len(their_prot)*100:.1f}% of '
      f'their test set); with MS evidence {len(inter_cov)} '
      f'({len(inter_cov)/len(their_prot)*100:.1f}%)', flush=True)

# how many of THEIR labelled sites fall in the usable intersection, per target
cnt = {k: {'all': 0, 'usable': 0} for k in PTM_TO_TARGET.values()}
pep_in, pep_usable = 0, 0
for acc, st, en, sites, ptms, seq in t.itertuples(index=False):
    if acc in inter_all:
        pep_in += 1
    if acc in inter_cov:
        pep_usable += 1
    try:
        ss = ast.literal_eval(sites) if isinstance(sites, str) else []
        pp = ast.literal_eval(ptms) if isinstance(ptms, str) else []
    except (ValueError, SyntaxError):
        continue
    if len(ss) != len(pp):
        continue
    for s_, p_ in zip(ss, pp):
        q = int(s_)
        if not (1 <= q <= len(str(seq))):
            continue
        aa = str(seq)[q - 1]
        tg = PTM_TO_TARGET.get((str(p_), aa))
        if tg is None:
            continue
        cnt[tg]['all'] += 1
        if acc in inter_cov:
            cnt[tg]['usable'] += 1
rep['their_peptides_in_intersection'] = pep_in
rep['their_peptides_usable'] = pep_usable
rep['per_target'] = cnt
print(f'\ntheir test peptides in our proteome: {pep_in} ({pep_in/len(t)*100:.1f}%); '
      f'usable (with MS evidence): {pep_usable} ({pep_usable/len(t)*100:.1f}%)', flush=True)
print('\ntheir labelled sites on the right residue, per our targets:')
for k, v in cnt.items():
    frac = v['usable'] / v['all'] * 100 if v['all'] else 0.0
    print(f'  {k:<14} total {v["all"]:>7}   usable {v["usable"]:>7}  ({frac:.1f}%)', flush=True)
json.dump(rep, open(OUT, 'w'), indent=1)
print('\nwrote', OUT, flush=True)
