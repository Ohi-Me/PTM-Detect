"""Build a per-residue, two-channel observability map of the human proteome from PeptideAtlas observed peptides.

Why: a PTM "negative" label means "no modified peptide was reported here", which is only evidence of absence if the residue could have been
seen at all. For a K/R residue trypsin gives two distinct, separately measurable channels:
  * a peptide that ENDS at the residue  -> the cleaved (unmodified-compatible) form was actually observed
  * a peptide that SPANS the residue    -> a missed cleavage at that residue was actually observed
The second is the channel a modified K/R must travel through, because the modification blocks cleavage (Tran et al., PROTEOMICS 2018,
doi 10.1002/pmic.201700471). Measuring both directly replaces the modelled detectability proxy g(L) used in PREREG2.md.

Input peptides are stripped sequences, so mapping is exact substring matching. Peptides matching more than one protein are counted for each
match and the ambiguity is recorded, so downstream analysis can restrict to unique peptides.

Usage: python coverage_map.py <APD_peptides.fasta> <proteome.fasta> <out.parquet> [--unique-only] [--exclude <file>]

--exclude takes a file of peptide sequences, one per line, which are SKIPPED when building the map. This is required to decontaminate the
map: 95-97% of each PeptideAtlas PTM build's peptides also appear in the global build, so without excluding them a modified residue would
count as "spanned" because it was observed modified, making any positive-vs-negative comparison circular.
"""
import sys
import numpy as np
import pandas as pd

K = 8  # k-mer index length; peptides shorter than K are matched by direct scan


def read_fasta_pairs(path):
    name, buf = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith('>'):
                if name is not None:
                    yield name, ''.join(buf)
                name, buf = line[1:], []
            elif line:
                buf.append(line)
    if name is not None:
        yield name, ''.join(buf)


def load_proteome(path):
    ids, seqs = [], []
    for h, s in read_fasta_pairs(path):
        acc = h.split('|')[1] if '|' in h else h.split()[0]
        ids.append(acc); seqs.append(s)
    return ids, seqs


def main():
    apd, prot_fa, out = sys.argv[1], sys.argv[2], sys.argv[3]
    unique_only = '--unique-only' in sys.argv
    excl = set()
    if '--exclude' in sys.argv:
        with open(sys.argv[sys.argv.index('--exclude') + 1]) as fh:
            excl = {ln.strip() for ln in fh if ln.strip()}
        print(f'excluding {len(excl)} peptide sequences (PTM-build decontamination)', flush=True)

    ids, seqs = load_proteome(prot_fa)
    n_prot = len(ids)
    offs = np.zeros(n_prot + 1, dtype=np.int64)
    for i, s in enumerate(seqs):
        offs[i + 1] = offs[i] + len(s) + 1          # +1 for a separator that cannot occur in a peptide
    cat = '|'.join(seqs)
    total = offs[-1] - 1
    print(f'proteome: {n_prot} proteins, {total} residues concatenated', flush=True)

    # k-mer index over the concatenated proteome
    idx = {}
    for p in range(len(cat) - K + 1):
        km = cat[p:p + K]
        if '|' in km:
            continue
        idx.setdefault(km, []).append(p)
    print(f'index: {len(idx)} distinct {K}-mers', flush=True)

    n_cover = np.zeros(total + n_prot, dtype=np.int32)   # indexed in concatenated coordinates
    n_ends = np.zeros_like(n_cover)
    n_spans = np.zeros_like(n_cover)
    n_starts = np.zeros_like(n_cover)

    n_pep = n_mapped = n_ambig = n_unmapped = n_excluded = 0
    for _, pep in read_fasta_pairs(apd):
        n_pep += 1
        if pep in excl:
            n_excluded += 1; continue
        if n_pep % 500000 == 0:
            print(f'  {n_pep} peptides, mapped {n_mapped}, ambiguous {n_ambig}, unmapped {n_unmapped}', flush=True)
        L = len(pep)
        if L < 5:
            continue
        if L >= K:
            cands = idx.get(pep[:K])
            hits = [p for p in (cands or []) if cat[p:p + L] == pep]
        else:
            hits, st = [], 0
            while True:
                p = cat.find(pep, st)
                if p < 0: break
                hits.append(p); st = p + 1
        if not hits:
            n_unmapped += 1; continue
        n_mapped += 1
        if len(hits) > 1:
            n_ambig += 1
            if unique_only:
                continue
        for p in hits:
            n_cover[p:p + L] += 1
            n_starts[p] += 1
            n_ends[p + L - 1] += 1
            if L > 2:
                n_spans[p + 1:p + L - 1] += 1   # residues strictly interior = a missed cleavage if they are K/R

    print(f'peptides {n_pep}, excluded {n_excluded}, mapped {n_mapped}, ambiguous {n_ambig}, unmapped {n_unmapped}', flush=True)

    rows = []
    for i, (acc, s) in enumerate(zip(ids, seqs)):
        a, b = offs[i], offs[i] + len(s)
        aa = np.frombuffer(s.encode(), dtype='S1')
        rows.append(pd.DataFrame(dict(
            protein=acc, pos=np.arange(1, len(s) + 1, dtype=np.int32),
            aa=aa.astype(str), n_cover=n_cover[a:b], n_ends_at=n_ends[a:b],
            n_spans=n_spans[a:b], n_starts_at=n_starts[a:b])))
    df = pd.concat(rows, ignore_index=True)
    keep = df.aa.isin(['K', 'R', 'S', 'T', 'Y', 'N'])
    df = df[keep].reset_index(drop=True)
    df.to_parquet(out, index=False)
    print('wrote', out, len(df), 'rows', flush=True)
    for aa in ['K', 'R', 'S', 'T', 'Y', 'N']:
        s = df[df.aa == aa]
        if not len(s): continue
        print(f'{aa}: n={len(s)} covered={100*(s.n_cover>0).mean():.1f}% ends_at={100*(s.n_ends_at>0).mean():.1f}% '
              f'spans={100*(s.n_spans>0).mean():.1f}%', flush=True)


if __name__ == '__main__':
    main()
