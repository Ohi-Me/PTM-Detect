"""Detectability decomposition: separate "can this site be modified" from "would we see it".

Every PTM predictor in the literature is trained on ANNOTATED sites, and our own evidence-channel
result (RESULTS_LOG section L) showed what that conflates: digestion geometry predicts
MS-evidenced sites (AUROC ~0.76) but is at chance for antibody/mutagenesis-evidenced sites (~0.49),
while ESM-2 predicts both channels about equally. So an annotation-trained score is a product of
two things a biologist would want kept apart.

    P(annotated | x) = P(modifiable | x) * P(detected | x)

The usual obstacle to fitting this is that detectability is latent. Here it is NOT: PeptideAtlas
tells us directly whether each residue was ever covered by an observed peptide, so the
detectability factor is a SUPERVISED target, not something to be inferred. That is the asset this
project has and the published methods do not.

Three scorers, all fitted on the train split only:
    p_annot   LightGBM on esm+obs predicting the annotation label      (the incumbent)
    m_ratio   p_annot / d_hat, the post-hoc deconvolution              (no extra fitting)
    m_ipw     LightGBM on esm+obs with per-sample weights 1/d_hat      (fitted deconvolution)
where d_hat is a LightGBM on digestion geometry predicting whether the residue was observed at all.

THE TEST, pre-specified here before any result is seen. Score the two UniProt evidence channels
with all three, using the same candidate rows and the same negatives:
    ms_only  annotated with the MS tag and not ECO:0000269
    nonms    annotated with ECO:0000269 and not the MS tag   <- detectability-independent
A working decomposition must RAISE AUROC on the nonms channel relative to p_annot, and must SHRINK
the channel gap AUROC(ms_only) - AUROC(nonms).

FAIL CONDITION, also pre-specified: if m_ratio and m_ipw do not beat p_annot on the nonms channel,
the decomposition buys nothing and this is reported as a negative result.

Expected and NOT a failure: m_ratio and m_ipw should do WORSE than p_annot on the ordinary
annotation task, because they deliberately discard detectability information that genuinely helps
predict annotation. That direction is a signature of the decomposition acting as intended.

Confounds carried over from the evidence-channel analysis and not removable: nonms sites cluster in
intensively studied proteins; many were first found by MS and later confirmed, which biases the
test TOWARDS agreement between channels; absence of annotation is not evidence of absence.
ubiquitin_K cannot be tested at all because UniProt records ubiquitination as CROSSLNK, not MOD_RES.

Usage: decomp.py <candidates_dir> <modres_tsv> <proteome_fasta> <out_json> <target>
"""
import sys, os, json
import numpy as np, pandas as pd
import lightgbm as lgb
from sklearn.metrics import roc_auc_score, average_precision_score

CDIR, MODRES, FA, OUT, TARGET = sys.argv[1:6]
BOOT = 1000
EPS = 0.02                      # floor on d_hat; dividing by a near-zero propensity explodes
GEO = ['len_cleaved', 'len_missed', 'obs_cleaved', 'obs_missed', 'before_in_pep', 'loglen', 'relpos']
COV = ['n_cover', 'n_ends_at', 'n_spans']
TYPES = {
    'acetyl_K': ('K', ['N6-acetyllysine']),
    'methyl_K': ('K', ['N6-methyllysine', 'N6,N6-dimethyllysine', 'N6,N6,N6-trimethyllysine']),
    'methyl_R': ('R', ['Omega-N-methylarginine', 'Asymmetric dimethylarginine',
                       'Symmetric dimethylarginine']),
}
aa, MODNAMES = TYPES[TARGET]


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


d = pd.read_parquet(os.path.join(CDIR, f'candidates_{aa}.parquet'))
d = d[d[f'inscope_{TARGET}'] == 1].reset_index(drop=True)
y = d[f'y_{TARGET}'].values.astype(int)
sp = d.split.values
tr, va, te = sp == 'train', sp == 'val', sp == 'test'
obs_label = (d.n_spans.values >= 1).astype(int)      # the supervised detectability target

idx = pd.read_parquet(os.path.join(CDIR, f'esm_{aa}_index.parquet'))
key = {(p, int(q)): int(r) for p, q, r in zip(idx.protein, idx.pos, idx.row)}
rows = np.array([key[(p, int(q))] for p, q in zip(d.protein, d['pos'])])
E = np.load(os.path.join(CDIR, f'esm_{aa}.f16.npy'), mmap_mode='r')
esm = np.asarray(E[rows], dtype=np.float32)
del E
G = d[GEO].values.astype(np.float32)
X = np.hstack([esm, G, d[COV].values.astype(np.float32)])

P = dict(objective='binary', metric='average_precision', learning_rate=0.05, num_leaves=63,
         min_data_in_leaf=100, feature_fraction=0.5, bagging_fraction=0.8, bagging_freq=1,
         verbose=-1, num_threads=8, seed=0, force_row_wise=True)


def fit(Xm, lab, weight=None):
    tro = lgb.Dataset(Xm[tr], label=lab[tr], weight=None if weight is None else weight[tr])
    m = lgb.train(P, tro, num_boost_round=2000,
                  valid_sets=[lgb.Dataset(Xm[va], label=lab[va])],
                  callbacks=[lgb.early_stopping(100, verbose=False)])
    return m.predict(Xm), m.best_iteration


# 1. detectability, from digestion geometry only
d_hat, bi_d = fit(G, obs_label)
auc_d = roc_auc_score(obs_label[te], d_hat[te])
print(f'detectability model: best_iter {bi_d}, test AUROC for "residue observed" {auc_d:.4f}',
      flush=True)

# 2. the incumbent annotation model
p_annot, bi_a = fit(X, y)
print(f'annotation model: best_iter {bi_a}', flush=True)

# 3. the two deconvolutions
dc = np.clip(d_hat, EPS, 1.0)
m_ratio = p_annot / dc
w = 1.0 / dc
m_ipw, bi_w = fit(X, y, weight=w)
print(f'IPW model: best_iter {bi_w}', flush=True)

SC = {'p_annot': p_annot, 'm_ratio': m_ratio, 'm_ipw': m_ipw, 'd_hat': d_hat}

# ---- evidence channels among the SAME candidate rows -----------------------------------------
md = pd.read_csv(MODRES, sep='\t')
md.columns = [c.strip() for c in md.columns]
md = md[md['mod'].isin(MODNAMES)] if 'mod' in md.columns else md
md['is_ms'] = md.eco.astype(str).str.contains('ECO:0007744|ECO:0000244')
md['is_exp'] = md.eco.astype(str).str.contains('ECO:0000269')
seqs = read_fasta(FA)

ms_only, nonms, in_any = set(), set(), set()
for acc, pos, ms, ex in zip(md.acc.astype(str), md.pos.astype(int), md.is_ms, md.is_exp):
    in_any.add((acc, pos))
    if ms and not ex:
        ms_only.add((acc, pos))
    elif ex and not ms:
        nonms.add((acc, pos))

# position-convention gate: the UniProt position must name the expected residue in our proteome
hit = tot = 0
for acc, pos in list(in_any)[:4000]:
    s = seqs.get(acc)
    if s and 1 <= pos <= len(s):
        tot += 1
        hit += (s[pos - 1] == aa)
frac = hit / max(tot, 1)
print(f'position convention check: {frac:.4f} of {tot} UniProt sites are {aa} in our proteome',
      flush=True)
res = json.load(open(OUT)) if os.path.exists(OUT) else {}
if frac < 0.95:
    res[TARGET] = {'error': f'position convention mismatch {frac:.3f}'}
    json.dump(res, open(OUT, 'w'), indent=1)
    sys.exit(f'ABORT: position convention mismatch {frac:.3f}')

pk = list(zip(d.protein.astype(str), d['pos'].astype(int)))
is_ms = np.array([k in ms_only for k in pk])
is_nm = np.array([k in nonms for k in pk])
is_any = np.array([k in in_any for k in pk])
neg = ~is_any

rec = {'detectability_auroc': round(float(auc_d), 4), 'eps': EPS,
       'n_ms_only_test': int((is_ms & te).sum()), 'n_nonms_test': int((is_nm & te).sum()),
       'n_neg_test': int((neg & te).sum()),
       'n_ms_only_proteins': int(d.protein[is_ms & te].nunique()),
       'n_nonms_proteins': int(d.protein[is_nm & te].nunique())}
print(f'test channels: ms_only {rec["n_ms_only_test"]} '
      f'({rec["n_ms_only_proteins"]} prot), nonms {rec["n_nonms_test"]} '
      f'({rec["n_nonms_proteins"]} prot), neg {rec["n_neg_test"]}', flush=True)

# ---- annotation task, for the expected-direction check ----------------------------------------
rec['annotation_task'] = {}
for k, s in SC.items():
    rec['annotation_task'][k] = {
        'auroc': round(float(roc_auc_score(y[te], s[te])), 4),
        'auprc': round(float(average_precision_score(y[te], s[te])), 4)}
print('annotation task:', rec['annotation_task'], flush=True)

# ---- the channel test --------------------------------------------------------------------------
def channel(mask_pos):
    sel = te & (mask_pos | neg)
    return sel, (mask_pos[sel]).astype(int)


rng = np.random.default_rng(0)
rec['channels'] = {}
draws = {}
for cname, mk in [('ms_only', is_ms), ('nonms', is_nm)]:
    sel, lab = channel(mk)
    if lab.sum() < 20:
        rec['channels'][cname] = {'skipped': f'only {int(lab.sum())} positives'}
        continue
    prot = d.protein.astype(str).values[sel]
    up = np.unique(prot); byp = {p_: np.where(prot == p_)[0] for p_ in up}
    rec['channels'][cname] = {'n_pos': int(lab.sum()), 'n': int(sel.sum()), 'point': {}}
    draws[cname] = {}
    for k, s in SC.items():
        ss = s[sel]
        rec['channels'][cname]['point'][k] = round(float(roc_auc_score(lab, ss)), 4)
        bs = []
        for _ in range(BOOT):                     # bootstrap over PROTEINS: too few clusters here
            pick = rng.choice(up, len(up), replace=True)
            ii = np.concatenate([byp[p_] for p_ in pick])
            if lab[ii].min() == lab[ii].max():
                continue
            bs.append(roc_auc_score(lab[ii], ss[ii]))
        draws[cname][k] = np.array(bs)
        rec['channels'][cname][f'{k}_ci95'] = [round(float(np.percentile(bs, 2.5)), 4),
                                               round(float(np.percentile(bs, 97.5)), 4)]
    print(f'  {cname}: {rec["channels"][cname]["point"]}', flush=True)

# paired deltas within the nonms channel, and the channel gap per scorer
if 'nonms' in draws:
    rec['nonms_deltas'] = {}
    for k in ('m_ratio', 'm_ipw'):
        v = draws['nonms'][k] - draws['nonms']['p_annot']
        rec['nonms_deltas'][f'{k} - p_annot'] = {
            'mean': round(float(v.mean()), 4),
            'ci95': [round(float(np.percentile(v, 2.5)), 4),
                     round(float(np.percentile(v, 97.5)), 4)]}
        print(f'  DECISIVE nonms {k} - p_annot: {rec["nonms_deltas"][f"{k} - p_annot"]}', flush=True)
if 'ms_only' in draws and 'nonms' in draws:
    rec['channel_gap'] = {k: round(float(rec['channels']['ms_only']['point'][k]
                                         - rec['channels']['nonms']['point'][k]), 4)
                          for k in SC}
    print('  channel gap (ms_only - nonms), smaller is better:', rec['channel_gap'], flush=True)

res[TARGET] = rec
json.dump(res, open(OUT, 'w'), indent=1)
print('wrote', OUT, flush=True)
