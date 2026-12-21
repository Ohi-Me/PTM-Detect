"""Build OmniK's input contract for the proteins we actually need to compare on.

Per the contamination map (RESULTS_LOG section V2) a fair OmniK comparison is only powered on
ubiquitin_K and marginally acetyl_K, so only the proteins carrying those test rows are prepared,
not all 11,741.

OmniK requires data/fasta/<id>.fasta and data/pdb/<id>.pdb, and its own demo verifies an exact
FASTA/PDB match. Our proteome FASTA is swiss_prot_human_20190214 while AlphaFold DB v6 is built on
current UniProt, so some sequences will disagree. Any protein whose AlphaFold model sequence does
not match our FASTA exactly is DROPPED and counted, because a mismatch would silently misalign
residue positions and corrupt every prediction for that protein.

Writes: <out>/fasta/, <out>/pdb/, <out>/test.csv (OmniK's 73-residue window format, labels -1
meaning unknown), and prep_report.json.

Usage: omnik_prep.py <candidates_dir> <proteome_fasta> <af_pdb_dir> <out_dir>
"""
import sys, os, json, shutil
import numpy as np, pandas as pd

CDIR, FA, PDBDIR, OUT = sys.argv[1:5]
TARGETS = sys.argv[5].split(',') if len(sys.argv) > 5 else ['acetyl_K', 'ubiquitin_K']
THREE = {'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C', 'GLU': 'E', 'GLN': 'Q',
         'GLY': 'G', 'HIS': 'H', 'ILE': 'I', 'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F',
         'PRO': 'P', 'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V'}
W, HALF = 73, 36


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


def pdb_seq(path):
    """Sequence and first residue number from a single-chain AlphaFold model."""
    out, seen = [], set()
    first = None
    for line in open(path):
        if line.startswith('ATOM') and line[12:16].strip() == 'CA':
            rn = int(line[22:26])
            if rn in seen:
                continue
            seen.add(rn)
            if first is None:
                first = rn
            out.append(THREE.get(line[17:20].strip(), 'X'))
    return ''.join(out), first


seqs = read_fasta(FA)
d = pd.read_parquet(os.path.join(CDIR, 'candidates_K.parquet'))
m = np.zeros(len(d), bool)
for t in TARGETS:
    m |= ((d[f'inscope_{t}'] == 1) & (d.split == 'test')).values
d = d[m].reset_index(drop=True)
prots = sorted(set(d.protein.astype(str)))
print(f'{len(d)} test rows over {len(prots)} proteins', flush=True)

os.makedirs(os.path.join(OUT, 'fasta'), exist_ok=True)
os.makedirs(os.path.join(OUT, 'pdb'), exist_ok=True)
keep, drop = [], {'no_pdb': [], 'no_fasta': [], 'seq_mismatch': [], 'offset': []}
for p in prots:
    s = seqs.get(p)
    pp = os.path.join(PDBDIR, f'{p}.pdb')
    if s is None:
        drop['no_fasta'].append(p); continue
    if not os.path.exists(pp):
        drop['no_pdb'].append(p); continue
    ps, first = pdb_seq(pp)
    if first != 1:
        drop['offset'].append(p); continue
    if ps != s:                      # must match exactly, else positions are not comparable
        drop['seq_mismatch'].append(p); continue
    with open(os.path.join(OUT, 'fasta', f'{p}.fasta'), 'w') as fh:
        fh.write(f'>{p}\n')
        for i in range(0, len(s), 60):
            fh.write(s[i:i + 60] + '\n')
    dst = os.path.join(OUT, 'pdb', f'{p}.pdb')
    if not os.path.exists(dst):
        shutil.copyfile(pp, dst)
    keep.append(p)

kp = set(keep)
rows = d[d.protein.astype(str).isin(kp)].copy()
win = []
for p, q in zip(rows.protein.astype(str), rows['pos'].astype(int)):
    s = seqs[p]
    a, b = q - 1 - HALF, q - 1 + HALF + 1
    left = 'X' * max(0, -a)
    right = 'X' * max(0, b - len(s))
    win.append(left + s[max(0, a):min(len(s), b)] + right)
rows['window_sequence'] = win
assert all(len(x) == W for x in win), 'window length wrong'
assert all(x[HALF] == 'K' for x in win), 'window not centred on K'

TASKCOLS = ['ubiquitination', 'sumoylation', 'succinylation', 'methylation', 'crotonylation',
            'acetylation', 'hydroxyisobutyrylation', 'lactylation']
out = pd.DataFrame({
    'site_id': [f'{p}_{q}' for p, q in zip(rows.protein.astype(str), rows['pos'].astype(int))],
    'uniprot_id': rows.protein.astype(str).values,
    'position': rows['pos'].astype(int).values,
    'residue': 'K',
    'window_sequence': rows.window_sequence.values})
for c in TASKCOLS:
    out[c] = -1                      # unknown: OmniK masks these, we only need the probabilities
out.to_csv(os.path.join(OUT, 'test.csv'), index=False)

rep = {'test_rows_requested': int(len(d)), 'proteins_requested': len(prots),
       'proteins_kept': len(keep), 'rows_kept': int(len(out)),
       'dropped_counts': {k: len(v) for k, v in drop.items()},
       'dropped_examples': {k: v[:5] for k, v in drop.items()}}
json.dump(rep, open(os.path.join(OUT, 'prep_report.json'), 'w'), indent=1)
print(json.dumps(rep, indent=1), flush=True)
print(f'kept {len(keep)}/{len(prots)} proteins and {len(out)}/{len(d)} rows '
      f'({100*len(out)/max(1,len(d)):.1f}%)', flush=True)
