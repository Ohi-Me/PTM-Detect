"""Per-residue structural features from AlphaFold DB v6 predictions.

Three 2025-2026 methods (OmniK via ESM-IF1, MeToken via micro-environment tokens, AstraPTM2 via
AlphaFold2) all add structure, and Zuallaert et al. report that predicted PTM probability tracks
solvent accessibility. This extracts the cheap, interpretable subset so we can test whether
structure adds anything to esm+obs INDEPENDENTLY, rather than assuming it does.

Features per residue:
  plddt        AlphaFold per-residue confidence, taken from the B-factor column. Low pLDDT marks
               intrinsic disorder, and PTM sites are reported to be enriched in disordered regions,
               so this is a biologically motivated feature and not just a quality score.
  plddt_w9     mean pLDDT over a +-4 residue window: local rather than point disorder.
  rsa          relative solvent accessibility, Shrake-Rupley SASA over the residue divided by a
               per-residue-type maximum. A buried lysine cannot be reached by a modifying enzyme.
  cn10, cn14   contact number: CA atoms within 10 A and 14 A. A packing-density proxy that does not
               depend on the SASA reference values.
  ss_H/E/L     secondary structure from pydssp (helix / strand / loop), one-hot.
  chain_len    residues in the model, to normalise nothing but to record scale.

The PDB files are downloaded, untrusted data: this script takes their directory as an argument and
is meant to be run with -I so that nothing is imported from the data directory.

Usage: extract_struct.py <pdb_dir> <accessions.txt> <out_parquet> [workers]
"""
import sys, os, warnings
import numpy as np, pandas as pd
from multiprocessing import Pool

warnings.filterwarnings('ignore')
PDBDIR, ACCS, OUT = sys.argv[1:4]
WORKERS = int(sys.argv[4]) if len(sys.argv) > 4 else 8

# Tien et al. 2013 theoretical maxima, used as the RSA denominator.
MAXASA = {'A': 129, 'R': 274, 'N': 195, 'D': 193, 'C': 167, 'E': 223, 'Q': 225, 'G': 104,
          'H': 224, 'I': 197, 'L': 201, 'K': 236, 'M': 224, 'F': 240, 'P': 159, 'S': 155,
          'T': 172, 'W': 285, 'Y': 263, 'V': 174}
THREE = {'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C', 'GLU': 'E', 'GLN': 'Q',
         'GLY': 'G', 'HIS': 'H', 'ILE': 'I', 'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F',
         'PRO': 'P', 'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V'}


def one(acc):
    from Bio.PDB import PDBParser, ShrakeRupley
    f = os.path.join(PDBDIR, f'{acc}.pdb')
    if not os.path.exists(f):
        return None
    try:
        st = PDBParser(QUIET=True).get_structure(acc, f)
        ch = next(iter(next(iter(st))))
        res = [r for r in ch if r.id[0] == ' ' and 'CA' in r]
        if not res:
            return None
        pos = np.array([r.id[1] for r in res])
        aa = np.array([THREE.get(r.get_resname(), 'X') for r in res])
        ca = np.array([r['CA'].coord for r in res], dtype=np.float32)
        plddt = np.array([r['CA'].get_bfactor() for r in res], dtype=np.float32)

        # local disorder: mean pLDDT over a +-4 window, edge-safe
        k = np.ones(9) / 9.0
        pad = np.pad(plddt, 4, mode='edge')
        plddt_w9 = np.convolve(pad, k, mode='valid').astype(np.float32)

        dm = np.linalg.norm(ca[:, None, :] - ca[None, :, :], axis=-1)
        cn10 = ((dm < 10.0).sum(1) - 1).astype(np.int16)
        cn14 = ((dm < 14.0).sum(1) - 1).astype(np.int16)

        ShrakeRupley().compute(ch, level='R')
        sasa = np.array([getattr(r, 'sasa', np.nan) for r in res], dtype=np.float32)
        denom = np.array([MAXASA.get(a, 200) for a in aa], dtype=np.float32)
        rsa = np.clip(sasa / denom, 0, 2).astype(np.float32)

        ssH = np.zeros(len(res), np.int8); ssE = np.zeros(len(res), np.int8)
        try:
            import pydssp
            bb = []
            ok = True
            for r in res:
                if all(a in r for a in ('N', 'CA', 'C', 'O')):
                    bb.append([r['N'].coord, r['CA'].coord, r['C'].coord, r['O'].coord])
                else:
                    ok = False
                    break
            if ok and len(bb) > 4:
                s = pydssp.assign(np.array(bb, dtype=np.float32), out_type='c3')
                s = np.asarray(list(s)) if isinstance(s, str) else np.asarray(s)
                ssH = (s == 'H').astype(np.int8)
                ssE = (s == 'E').astype(np.int8)
        except Exception:
            pass

        return pd.DataFrame({'protein': acc, 'pos': pos, 'res_aa': aa, 'plddt': plddt,
                             'plddt_w9': plddt_w9, 'rsa': rsa, 'cn10': cn10, 'cn14': cn14,
                             'ss_H': ssH, 'ss_E': ssE, 'chain_len': np.int32(len(res))})
    except Exception:
        return None


if __name__ == '__main__':
    accs = [a.strip() for a in open(ACCS) if a.strip()]
    print(f'{len(accs)} accessions', flush=True)
    out, bad = [], 0
    with Pool(WORKERS) as pool:
        for i, r in enumerate(pool.imap_unordered(one, accs, chunksize=20)):
            if r is None:
                bad += 1
            else:
                out.append(r)
            if (i + 1) % 1000 == 0:
                print(f'  {i+1}/{len(accs)} parsed, {bad} missing/failed', flush=True)
    df = pd.concat(out, ignore_index=True)
    df['ss_L'] = (1 - df.ss_H - df.ss_E).astype(np.int8)
    df.to_parquet(OUT, index=False)
    print(f'wrote {OUT}: {len(df)} residues, {df.protein.nunique()} proteins, '
          f'{bad} accessions missing or unparsable', flush=True)
    print(df[['plddt', 'plddt_w9', 'rsa', 'cn10', 'cn14']].describe().round(2).to_string(),
          flush=True)
    print('secondary structure fractions: H %.3f E %.3f L %.3f'
          % (df.ss_H.mean(), df.ss_E.mean(), df.ss_L.mean()), flush=True)
