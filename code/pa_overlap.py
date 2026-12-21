"""Quantify the circularity risk in the measured coverage map.

The coverage map is built from the GLOBAL PeptideAtlas human build. If that build already contains the PTM-enriched datasets, then a modified
peptide's stripped sequence is itself in the global peptide list, and a modified residue would appear "spanned" BECAUSE it was observed
modified. That would make any positive-vs-negative comparison on measured spanning evidence circular.

This script measures the overlap directly: what fraction of each PTM build's peptide sequences also occur in the global build, and what
fraction of the global build is accounted for by them. It also writes the PTM-build peptide sequence set so a decontaminated coverage map can
be rebuilt excluding exactly those sequences.

Usage: python pa_overlap.py <global_APD.fasta> <out_dir> <ptm_zip> [<ptm_zip> ...]
Each <ptm_zip> is a PeptideAtlas build TSV dump; peptide.tsv inside it has a header row containing peptide_sequence.
"""
import sys, os, io, csv, json, zipfile


def read_apd(path):
    s = set()
    with open(path) as fh:
        for line in fh:
            if not line.startswith('>'):
                line = line.strip()
                if line: s.add(line)
    return s


def build_peptides(zpath):
    """Return the set of stripped peptide sequences in a PeptideAtlas build dump."""
    out = set()
    with zipfile.ZipFile(zpath) as z:
        with z.open('peptide.tsv') as fh:
            rd = csv.reader(io.TextIOWrapper(fh, encoding='utf-8', errors='replace'), delimiter='\t')
            hdr = next(rd)
            try:
                ci = hdr.index('peptide_sequence')
            except ValueError:
                return out, hdr
            for row in rd:
                if len(row) > ci and row[ci]:
                    out.add(row[ci])
    return out, hdr


def main():
    apd_path, outdir = sys.argv[1], sys.argv[2]
    zips = sys.argv[3:]
    os.makedirs(outdir, exist_ok=True)
    glob_set = read_apd(apd_path)
    print(f'global build: {len(glob_set)} distinct peptide sequences', flush=True)

    report = dict(global_n=len(glob_set), builds={})
    union = set()
    for z in zips:
        name = os.path.basename(z).split('_')[0]
        pep, hdr = build_peptides(z)
        inter = pep & glob_set
        report['builds'][name] = dict(
            n_peptides=len(pep), n_also_in_global=len(inter),
            frac_of_build_in_global=round(len(inter) / max(1, len(pep)), 4),
            frac_of_global_from_build=round(len(inter) / max(1, len(glob_set)), 5))
        print(f'{name}: {len(pep)} peptides, {len(inter)} also in global '
              f'({100*len(inter)/max(1,len(pep)):.1f}% of build, {100*len(inter)/max(1,len(glob_set)):.3f}% of global)', flush=True)
        union |= pep
    report['union_n'] = len(union)
    report['union_in_global'] = len(union & glob_set)
    report['frac_global_from_any_ptm_build'] = round(len(union & glob_set) / max(1, len(glob_set)), 5)
    print(f"union of PTM builds: {len(union)}, of which {len(union & glob_set)} are in global "
          f"({100*report['frac_global_from_any_ptm_build']:.3f}% of global)", flush=True)

    with open(os.path.join(outdir, 'ptm_build_peptides.txt'), 'w') as fh:
        for p in sorted(union):
            fh.write(p + '\n')
    json.dump(report, open(os.path.join(outdir, 'pa_overlap.json'), 'w'), indent=1)
    print('wrote', outdir, flush=True)


if __name__ == '__main__':
    main()
