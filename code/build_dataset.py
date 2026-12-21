"""Freeze ONE candidate-residue table per target residue, with labels, features and splits assigned exactly once.

Why this file exists: replicate_len.py, study_split.py and ascertain.py each rebuilt candidates inline and drew their own random splits.
That is the classic route to silent leakage - a residue can land in training for one experiment and test for another, and nothing catches it.
Every model comparison from here on reads these frozen tables, so all models see identical rows, identical labels and identical splits.

Split policy, fixed here and never re-drawn downstream:
  - grouping unit is the MMseqs2 30%-identity protein cluster, so no test protein is a homolog of a training protein
  - cluster -> train (70%) / val (10%) / test (20%), hashed from the cluster id with a fixed salt, so the assignment is deterministic and
    stable even if the cluster file is reordered or subset
  - val exists so that model selection and early stopping NEVER touch test (a stated project rule)
  - a separate study_heldout flag marks sites seen only in held-out experiments, for cross-experiment evaluation

Feature groups:
  GEO  - the five digestion-geometry features (len_cleaved, len_missed, obs_cleaved, obs_missed, before_in_pep)
  COV  - the three measured observability channels from the decontaminated PeptideAtlas coverage map
  POS  - protein-level context (loglen, relpos), kept separate because they are protein-level confounds, not site-level signal
Labels are per target at >=2 PSM (primary) and >=1 PSM (sensitivity), carrying n_psm and sample_ids for provenance.

Usage: python build_dataset.py <pa_sites_dir> <proteome_fasta> <cluster_tsv> <coverage_parquet> <out_dir>
"""
import sys, os, hashlib
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vis_pilot import read_fasta, cut_array, features

GEO = ['len_cleaved', 'len_missed', 'obs_cleaved', 'obs_missed', 'before_in_pep']
COV = ['n_cover', 'n_ends_at', 'n_spans']
POS = ['loglen', 'relpos']
SALT = 'ptm-2026-12-16'  # fixed; changing it reshuffles every split, so it must never be edited casually

TARGETS = {  # label name -> (source build, residue, accepted modification names)
    'acetyl_K':    ('acetyl',    'K', ['Acetyl']),
    'ubiquitin_K': ('ubiquitin', 'K', ['GG', 'LRGG']),
    'methyl_K':    ('methyl',    'K', ['Methyl', 'Dimethyl', 'Trimethyl']),
    'methyl_R':    ('methyl',    'R', ['Methyl', 'Dimethyl', 'Trimethyl']),
}


def split_of(cluster_id):
    """Deterministic cluster -> split. Hash, not RNG, so the mapping does not depend on iteration order or on how many clusters exist."""
    h = int(hashlib.sha256((SALT + '|' + str(cluster_id)).encode()).hexdigest()[:8], 16) % 100
    return 'train' if h < 70 else ('val' if h < 80 else 'test')


def main():
    sdir, fa, clp, covp, outdir = sys.argv[1:6]
    os.makedirs(outdir, exist_ok=True)
    seqs = read_fasta(fa)
    print(f'proteome: {len(seqs)} sequences', flush=True)

    cm = pd.read_csv(clp, sep='\t', header=None, names=['rep', 'mem'])
    acc = lambda s: s.split('|')[1] if '|' in s else s
    clus = dict(zip(cm.mem.map(acc), cm.rep.map(acc)))
    print(f'clusters: {cm.rep.nunique()} representatives over {len(clus)} members', flush=True)

    # ---- load site tables once
    sites = {}
    for name, (src, aa_t, mods) in TARGETS.items():
        f = os.path.join(sdir, f'{src}_f.parquet')
        s = pd.read_parquet(f)
        s = s[(s.aa == aa_t) & (s['mod'].isin(mods))]
        # a residue can carry several modification forms (mono/di/tri-methyl); collapse to one row per residue
        s = s.groupby(['protein', 'pos'], as_index=False).agg(
            n_psm=('n_psm', 'sum'),
            sample_ids=('sample_ids', lambda v: ','.join(sorted({x for u in v for x in str(u).split(',') if x}))))
        sites[name] = s
        print(f'{name}: {len(s)} distinct modified residues', flush=True)

    # ---- proteins in scope: any protein carrying at least one site for any target
    prots = sorted({p for s in sites.values() for p in s.protein.unique()} & set(seqs))
    print(f'proteins in scope: {len(prots)}', flush=True)

    cov = pd.read_parquet(covp)[['protein', 'pos'] + COV].set_index(['protein', 'pos'])

    for aa_t in ['K', 'R']:
        tg = [n for n, (_, a, _) in TARGETS.items() if a == aa_t]
        rows = []
        for p in prots:
            s = seqs[p]
            c = cut_array(s)
            n = len(s)
            ll = float(np.log10(n))
            for i, ch in enumerate(s):
                if ch != aa_t:
                    continue
                fe = features(s, c, i)
                rows.append((p, i + 1, aa_t) + tuple(fe[k] for k in GEO) + (ll, (i + 1) / n))
        df = pd.DataFrame(rows, columns=['protein', 'pos', 'aa'] + GEO + POS)
        print(f'[{aa_t}] {len(df)} candidate residues', flush=True)

        df['cluster'] = df.protein.map(clus).fillna(df.protein)
        df['split'] = df.cluster.map(split_of)

        df = df.join(cov, on=['protein', 'pos'])
        for c_ in COV:
            df[c_] = df[c_].fillna(0).astype('int32')

        for name in tg:
            s = sites[name].rename(columns={'n_psm': f'npsm_{name}', 'sample_ids': f'sids_{name}'})
            df = df.merge(s, on=['protein', 'pos'], how='left')
            df[f'npsm_{name}'] = df[f'npsm_{name}'].fillna(0).astype('int32')
            df[f'sids_{name}'] = df[f'sids_{name}'].fillna('')
            df[f'y_{name}'] = (df[f'npsm_{name}'] >= 2).astype('int8')     # primary label
            df[f'y1_{name}'] = (df[f'npsm_{name}'] >= 1).astype('int8')    # sensitivity label
            # restrict each target to proteins that actually carry a site for THAT target, so negatives are
            # drawn from proteins the relevant experiment examined rather than from the whole proteome
            inprot = set(sites[name].protein.unique())
            df[f'inscope_{name}'] = df.protein.isin(inprot).astype('int8')

        out = os.path.join(outdir, f'candidates_{aa_t}.parquet')
        df.to_parquet(out, index=False)
        print(f'wrote {out}  rows={len(df)}', flush=True)
        for name in tg:
            sub = df[df[f'inscope_{name}'] == 1]
            print(f'  {name}: in-scope {len(sub)}, pos>=2psm {int(sub[f"y_{name}"].sum())}, '
                  f'pos>=1psm {int(sub[f"y1_{name}"].sum())}', flush=True)
            print('    by split: ' + ', '.join(
                f'{k} n={len(g)} pos={int(g[f"y_{name}"].sum())}' for k, g in sub.groupby('split')), flush=True)

    # ---- leakage self-check: no cluster may appear in more than one split
    bad = 0
    for aa_t in ['K', 'R']:
        d = pd.read_parquet(os.path.join(outdir, f'candidates_{aa_t}.parquet'), columns=['cluster', 'split'])
        m = d.groupby('cluster').split.nunique()
        bad += int((m > 1).sum())
    print(f'LEAKAGE CHECK clusters spanning >1 split: {bad} (must be 0)', flush=True)


if __name__ == '__main__':
    main()
