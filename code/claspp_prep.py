"""Build CLASPP's own 21-mer input file for every one of our test sites.

CLASPP ships a CLI (claspp_forward.py -S 0 -i peps.txt), so we drive THEIR code rather than
reimplementing the model: their tokenisation, their sigmoid, their max-over-strata aggregation and
their residue gating all stay exactly as published. All we supply is the input file in their
documented format -- "protein peptides 21 in length with the center residue being the PTM
modification site" -- and a parallel key file so output rows can be mapped back to our sites.

Their write_output emits one row per input peptide in input order, so order is the join key.
Their getlab reads the centre residue as pep[10], which this script asserts for every row.
Termini are padded with '-', which their preprocess_function turns into <pad>, as in their
shipped fake.txt.

Usage: claspp_prep.py <candidates_dir> <proteome_fasta> <out_peps_txt> <out_keys_csv>
"""
import sys, os
import pandas as pd

CDIR, FA, OUTP, OUTK = sys.argv[1:5]
TARGETS = {'acetyl_K': 'K', 'ubiquitin_K': 'K', 'methyl_K': 'K', 'methyl_R': 'R'}
HALF = 10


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


seqs = read_fasta(FA)
need = {}
for t, aa in TARGETS.items():
    d = pd.read_parquet(os.path.join(CDIR, f'candidates_{aa}.parquet'),
                        columns=['protein', 'pos', 'split', f'inscope_{t}'])
    d = d[(d[f'inscope_{t}'] == 1) & (d.split == 'test')]
    for p, q in zip(d.protein.astype(str), d['pos'].astype(int)):
        need.setdefault((p, q), set()).add(t)
print(f'{len(need)} unique test sites across {len(TARGETS)} targets', flush=True)

keys, peps, skipped = [], [], 0
for (p, q) in sorted(need):
    s = seqs.get(p)
    if s is None or not (1 <= q <= len(s)):
        skipped += 1
        continue
    a, b = q - 1 - HALF, q - 1 + HALF + 1
    w = ('-' * max(0, -a)) + s[max(0, a):min(len(s), b)] + ('-' * max(0, b - len(s)))
    assert len(w) == 21 and w[HALF] == s[q - 1], f'window broken at {p}:{q}'
    peps.append(w)
    keys.append((p, q, s[q - 1], ';'.join(sorted(need[(p, q)]))))

with open(OUTP, 'w') as fh:
    fh.write('\n'.join(peps) + '\n')
pd.DataFrame(keys, columns=['protein', 'pos', 'residue', 'targets']).to_csv(OUTK, index=False)
print(f'wrote {len(peps)} 21-mers (skipped {skipped}) -> {OUTP}', flush=True)
