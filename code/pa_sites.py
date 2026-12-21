"""Build an authoritative PTM site table from a PeptideAtlas build dump, with the provenance the DeepMVP TSVs lack.

The DeepMVP benchmark files carry only protein/aa/pos/31-mer/label, so study-held-out splits, PSM-count evidence weighting and protease
stratification are all impossible with them. A PeptideAtlas build dump carries all three, uniformly reprocessed at a stated PSM FDR.

Chain of joins:
  modified_peptide_instance (modified_peptide_sequence, peptide_instance_id, n_observations, sample_ids)
    -> peptide_instance      (peptide_id, protease_ids, n_samples)
    -> peptide               (peptide_sequence)
    -> peptide_mapping       (matched_biosequence_id, start_in_biosequence, is_unique)
    -> biosequence           (biosequence_accession)
  sample (sample_id -> protease_id) for protease stratification.

The modified position is recovered by walking modified_peptide_sequence: a bracketed term attaches to the residue BEFORE it, so in
GEWTC[Carbamidomethyl]K[Acetyl]PIAEK the Acetyl sits on the K at stripped offset 5. A leading "[Mod]-" is an N-terminal modification and is
attributed to offset 0. Protein position = start_in_biosequence + offset.

Usage: python pa_sites.py <build.tsv.zip> <ptm_label> <out.parquet> [--keep-mod NAME[,NAME...]] [--accessions <proteome.fasta>]

--accessions restricts output to the canonical accessions in that FASTA. Without it the counts are inflated by roughly an order of magnitude,
because biosequence.tsv carries every isoform, variant and contaminant (454,741 entries for the ubiquitination build against 20,413 canonical
human proteins), so one peptide maps to many sequences.
--keep-mod selects the modification names to retain. The dumps also contain SILAC labels (Label:13C(6)...) and alkylation artifacts
(Carbamidomethyl), which are not PTMs of interest and must be excluded explicitly.
"""
import sys, io, csv, zipfile, re
from collections import defaultdict
import pandas as pd

csv.field_size_limit(1 << 30)


def rows(z, name, cols):
    """Stream a table, yielding dicts restricted to cols (missing columns yield None)."""
    with z.open(name) as fh:
        rd = csv.reader(io.TextIOWrapper(fh, encoding='utf-8', errors='replace'), delimiter='\t')
        hdr = next(rd)
        idx = {c: (hdr.index(c) if c in hdr else None) for c in cols}
        for r in rd:
            yield {c: (r[i] if (i is not None and i < len(r)) else None) for c, i in idx.items()}


def parse_mods(mseq):
    """Return (stripped_sequence, [(offset, mod_name), ...])."""
    out, mods, i, n = [], [], 0, len(mseq)
    while i < n:
        ch = mseq[i]
        if ch == '[':
            j = mseq.find(']', i)
            if j < 0: break
            name = mseq[i + 1:j]
            off = len(out) - 1
            if off < 0:
                off = 0                      # leading [Mod]- : N-terminal
            mods.append((off, name))
            i = j + 1
            if i < n and mseq[i] == '-':      # the dash after an N-terminal modification
                i += 1
        elif ch.isalpha():
            out.append(ch); i += 1
        else:
            i += 1
    return ''.join(out), mods


def main():
    zp, label, out = sys.argv[1], sys.argv[2], sys.argv[3]
    keep_set = None
    if '--keep-mod' in sys.argv:
        keep_set = {m.strip().lower() for m in sys.argv[sys.argv.index('--keep-mod') + 1].split(',') if m.strip()}
    allowed = None
    if '--accessions' in sys.argv:
        allowed = set()
        with open(sys.argv[sys.argv.index('--accessions') + 1]) as fh:
            for line in fh:
                if line.startswith('>'):
                    allowed.add(line.split('|')[1] if '|' in line else line[1:].split()[0])
        print(f'restricting to {len(allowed)} canonical accessions', flush=True)

    with zipfile.ZipFile(zp) as z:
        sample_protease = {}
        for r in rows(z, 'sample.tsv', ['sample_id', 'protease_id', 'sample_accession']):
            if r['sample_id']: sample_protease[r['sample_id']] = (r['protease_id'], r['sample_accession'])
        print(f'samples: {len(sample_protease)}', flush=True)

        pi = {}
        for r in rows(z, 'peptide_instance.tsv', ['peptide_instance_id', 'peptide_id', 'protease_ids', 'n_samples']):
            if r['peptide_instance_id']: pi[r['peptide_instance_id']] = r
        print(f'peptide_instance: {len(pi)}', flush=True)

        pepseq = {}
        for r in rows(z, 'peptide.tsv', ['peptide_id', 'peptide_sequence']):
            if r['peptide_id']: pepseq[r['peptide_id']] = r['peptide_sequence']
        print(f'peptide: {len(pepseq)}', flush=True)

        # peptide_instance_id -> list of (biosequence_id, start, is_unique)
        pmap = defaultdict(list)
        for r in rows(z, 'peptide_mapping.tsv',
                      ['peptide_instance_id', 'matched_biosequence_id', 'start_in_biosequence', 'is_unique']):
            if r['peptide_instance_id'] and r['start_in_biosequence'] and r['start_in_biosequence'].lstrip('-').isdigit():
                pmap[r['peptide_instance_id']].append(
                    (r['matched_biosequence_id'], int(r['start_in_biosequence']), r['is_unique']))
        print(f'peptide_mapping: {len(pmap)} instances', flush=True)

        need = {b for v in pmap.values() for b, _, _ in v}
        bioacc = {}
        for r in rows(z, 'biosequence.tsv', ['biosequence_id', 'biosequence_accession']):
            if r['biosequence_id'] in need:
                bioacc[r['biosequence_id']] = r['biosequence_accession']
        print(f'biosequence: {len(bioacc)} of {len(need)} needed', flush=True)

        recs, n_mpi, n_skip = [], 0, 0
        for r in rows(z, 'modified_peptide_instance.tsv',
                      ['modified_peptide_sequence', 'peptide_instance_id', 'n_observations', 'sample_ids']):
            n_mpi += 1
            ms, pid = r['modified_peptide_sequence'], r['peptide_instance_id']
            if not ms or pid not in pi:
                n_skip += 1; continue
            stripped, mods = parse_mods(ms)
            if not mods: continue
            inst = pi[pid]
            ref = pepseq.get(inst['peptide_id'])
            if ref and ref != stripped:
                n_skip += 1; continue          # parse disagreed with the stored stripped sequence: drop rather than guess
            nobs = int(r['n_observations']) if (r['n_observations'] or '').isdigit() else 0
            sids = [s for s in (r['sample_ids'] or '').split(',') if s]
            prot_ids = sorted({sample_protease.get(s, (None, None))[0] for s in sids} - {None})
            for bio, start, uniq in pmap.get(pid, []):
                accn = bioacc.get(bio)
                if not accn: continue
                if allowed is not None and accn not in allowed: continue
                for off, name in mods:
                    if keep_set is not None and name.lower() not in keep_set:
                        continue
                    if off >= len(stripped): continue
                    recs.append((accn, start + off, stripped[off], name, nobs,
                                 int(inst['n_samples']) if (inst['n_samples'] or '').isdigit() else 0,
                                 ','.join(prot_ids), uniq, ','.join(sorted(set(sids)))))
        print(f'modified_peptide_instance rows {n_mpi}, skipped {n_skip}, site records {len(recs)}', flush=True)

    df = pd.DataFrame(recs, columns=['protein', 'pos', 'aa', 'mod', 'n_psm', 'n_samples', 'protease_ids',
                                     'is_unique', 'sample_ids'])
    if len(df):
        join_ids = lambda s: ','.join(sorted({x for v in s for x in str(v).split(',') if x}))
        agg = df.groupby(['protein', 'pos', 'aa', 'mod'], as_index=False).agg(
            n_psm=('n_psm', 'sum'), n_samples=('n_samples', 'max'),
            protease_ids=('protease_ids', join_ids),
            sample_ids=('sample_ids', join_ids),
            n_peptide_forms=('n_psm', 'size'))
        agg['ptm_build'] = label
        agg.to_parquet(out, index=False)
        print('wrote', out, len(agg), 'distinct sites', flush=True)
        print(agg['mod'].value_counts().head(15).to_string(), flush=True)
        print('single-PSM sites: %.1f%%' % (100 * (agg.n_psm <= 1).mean()), flush=True)
    else:
        print('NO RECORDS - check table names and column headers', flush=True)


if __name__ == '__main__':
    main()
