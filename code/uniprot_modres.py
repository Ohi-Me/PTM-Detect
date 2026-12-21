"""Extract human MOD_RES annotations (with evidence codes and PubMed IDs) from a UniProt Swiss-Prot release archive.

Usage: python uniprot_modres.py <uniprot_sprot-onlyYYYY_NN.tar.gz> <out.tsv> [<out_sequences.fasta>]
Streams the .dat.gz member of the tarball (no full extraction). Keeps entries with OX=9606.
Output columns: acc, pos, aa, mod, eco, pmids   (pos 1-based; mod = /note text before any ';'; eco = ';'-joined ECO ids; pmids = ';'-joined)
Isoform-specific and range features (a..b) are skipped; only single-residue MOD_RES are kept.
"""
import sys, tarfile, gzip, re, io


def parse(fh, out, fasta):
    acc = None; human = False; seq = []; feats = []; in_seq = False
    cur = None  # (pos, note, evid)

    def flush_feat():
        nonlocal cur
        if cur is not None:
            feats.append(cur)
        cur = None

    def finish():
        nonlocal acc, human, seq, feats
        if acc and human:
            s = ''.join(seq)
            if fasta: fasta.write(f'>sp|{acc}|\n{s}\n')
            for pos, note, ev in feats:
                if pos < 1 or pos > len(s): continue
                # Pre-2019_11 releases put evidence inline in the note as "{ECO:0000244|PubMed:23186163}", so scan both fields.
                both = note + ' ' + ev
                eco = ';'.join(sorted(set(re.findall(r'ECO:\d+', both))))
                pm = ';'.join(sorted(set(re.findall(r'PubMed:(\d+)', both))))
                # Strip the inline evidence block, then the old format's trailing period, so type names match across releases.
                # A continuation line can leave a second period behind the removed brace block ("Phosphothreonine. ."),
                # so strip any run of trailing whitespace and periods rather than a single one.
                nm = re.sub(r'\{[^}]*\}', '', note)
                nm = re.sub(r'[\s.]+$', '', nm.split(';')[0]).strip()
                out.write(f'{acc}\t{pos}\t{s[pos-1]}\t{nm}\t{eco}\t{pm}\n')
        acc = None; human = False; seq = []; feats = []

    for raw in fh:
        line = raw.decode('utf-8', 'replace') if isinstance(raw, bytes) else raw
        if line.startswith('ID   '):
            finish(); in_seq = False; cur = None
        elif line.startswith('AC   ') and acc is None:
            acc = line[5:].split(';')[0].strip()
        elif line.startswith('OX   '):
            if 'NCBI_TaxID=9606;' in line: human = True
        elif line.startswith('FT   '):
            body = line[5:].rstrip('\n')
            if body[:1] != ' ' and body.strip():  # new feature key
                flush_feat()
                m = re.match(r'(\S+)', body)
                if m and m.group(1) == 'MOD_RES':
                    rest = body[m.end(1):].strip()
                    parts = rest.split(None, 2)
                    # Releases before ~2019_11 use "MOD_RES  <start>  <end>  <description>" on one line;
                    # later releases use a bare position with the text on a following /note= line.
                    if len(parts) >= 2 and re.fullmatch(r'\d+', parts[0]) and re.fullmatch(r'\d+', parts[1]):
                        if parts[0] == parts[1]:
                            cur = [int(parts[0]), (parts[2] if len(parts) > 2 else ''), '']
                    elif parts and re.fullmatch(r'\d+', parts[0]):
                        cur = [int(parts[0]), '', '']
            elif cur is not None:
                t = body.strip()
                if t.startswith('/note='): cur[1] = t[7:].strip('"')
                elif t.startswith('/evidence='): cur[2] += t[10:].strip('"') + ' '
                elif cur[2] and not t.startswith('/'): cur[2] += t.strip('"') + ' '
                elif cur[1] and not t.startswith('/') and not cur[2]: cur[1] += ' ' + t.strip('"')
        elif line.startswith('SQ   '):
            flush_feat(); in_seq = True
        elif line.startswith('//'):
            flush_feat(); in_seq = False; finish()
        elif in_seq:
            seq.append(line.strip().replace(' ', ''))
    flush_feat(); finish()


if __name__ == '__main__':
    tgz, outp = sys.argv[1:3]; fa = open(sys.argv[3], 'w') if len(sys.argv) > 3 else None
    with tarfile.open(tgz, 'r|gz') as tf, open(outp, 'w') as out:
        out.write('acc\tpos\taa\tmod\teco\tpmids\n')
        for m in tf:
            if m.name.endswith('.dat.gz') and 'sprot' in m.name:
                f = tf.extractfile(m); g = io.TextIOWrapper(gzip.GzipFile(fileobj=f), encoding='utf-8', errors='replace')
                parse(g, out, fa); break
            elif m.name.endswith('.dat') and 'sprot' in m.name:
                parse(io.TextIOWrapper(tf.extractfile(m), encoding='utf-8', errors='replace'), out, fa); break
    print('wrote', outp)
