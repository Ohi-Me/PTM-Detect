"""Why does COMPASS-PTM score 0.99 on its own test set and ~0.62 on ours? Decompose it.

Their stage-1 evaluation scores EVERY residue of every 50-mer core: 2.46M residues, of which the
acetylation positives are 0.49%. The negatives therefore include serine, glycine, proline -- every
residue type. But lysine acetylation can only occur on lysine, so a model that has merely learned
"acetylation implies K" already separates almost all of those negatives. Our evaluation restricts
candidates to lysines (or arginines), which removes that free signal entirely.

So this re-runs their own control and splits the AUROC two ways:
  all_residues   their evaluation as published
  modifiable     the SAME predictions and labels, restricted to the residue type the PTM occurs on
The gap between the two columns is the share of their headline number that comes from residue-type
identity rather than from discriminating modifiable sites. Same model, same weights, same data,
same labels -- only the negative set changes.

Usage: compass_ctrl2.py <compass_models_dir> <their_test_csv> <ckpt> <out_json>  (cwd = models dir)
"""
import sys, os, json, contextlib, io
import numpy as np, torch
from torch.utils.data import DataLoader
from sklearn.metrics import roc_auc_score, average_precision_score, f1_score, matthews_corrcoef

MODELS, TESTCSV, CKPT, OUT = sys.argv[1:5]
sys.path.insert(0, MODELS)
import config_pep                                               # noqa: E402
config_pep.config.version = 'stage1'
from config_pep import config                                   # noqa: E402
from dataset import load_data_                                  # noqa: E402
from model import create_model_trans_bias                       # noqa: E402
from transformers import AutoTokenizer                          # noqa: E402

HEADS = ['Acetylation', 'Methylation', 'Phosphorylation', 'Succinylation', 'Ubiquitination',
         'O-linked Glycosylation', 'N-linked Glycosylation', 'Other']
# residues each PTM can actually occupy; None = no restriction defensible
MODIFIABLE = {'Acetylation': set('K'), 'Ubiquitination': set('K'), 'Methylation': set('KR'),
              'Succinylation': set('K'), 'Phosphorylation': set('STY'),
              'O-linked Glycosylation': set('ST'), 'N-linked Glycosylation': set('N'),
              'Other': None}

dev = config.device
tok = AutoTokenizer.from_pretrained(config.model_checkpoint)
model = create_model_trans_bias(mode='lora', model_checkpoint=config.model_checkpoint).to(dev)
r = model.load_state_dict(torch.load(CKPT, map_location=dev), strict=False)
assert not r.missing_keys, f'missing parameters: {r.missing_keys}'
model.eval()
with contextlib.redirect_stdout(io.StringIO()):
    ds = load_data_(TESTCSV, tok)
print(f'their test set: {len(ds)} peptides', flush=True)

P, Y, R = [], [], []
with torch.no_grad():
    for bi, batch in enumerate(DataLoader(ds, batch_size=64, shuffle=False)):
        token, lab, mask, sl, seq = batch
        out = model(token.to(dev), mask.to(dev), seq)
        a, b, c = out.shape
        P.append(torch.sigmoid(out).float().cpu().numpy().reshape(a * b, c).astype(np.float16))
        Y.append(np.asarray(lab).reshape(a * b, -1).astype(np.int8))
        # the scored core is the 70-mer minus 10 flanks each side, matching forward()'s [:,10:-10]
        for s_ in seq:
            core = s_[10:10 + b]
            R.append(np.frombuffer(core.ljust(b, 'X').encode(), dtype='S1'))
        if (bi + 1) % 100 == 0:
            print(f'  {bi+1} batches', flush=True)
P = np.concatenate(P, 0); Y = np.concatenate(Y, 0); R = np.concatenate(R, 0)
print('probs', P.shape, 'labels', Y.shape, 'residues', R.shape, flush=True)
assert len(R) == len(P), f'residue/probability length mismatch {len(R)} vs {len(P)}'
res_chars = R.astype(str)

res = {'n_residues': int(len(P)), 'per_ptm': {}}
print('\nCOMPASS-PTM on its own test set: all residues vs modifiable residues only', flush=True)


def score(y, s):
    if y.sum() < 10 or y.min() == y.max():
        return None
    hard = (s >= np.quantile(s, 1 - y.mean())).astype(int)
    return {'n': int(len(y)), 'pos': int(y.sum()), 'prevalence': round(float(y.mean()), 5),
            'auroc': round(float(roc_auc_score(y, s)), 4),
            'auprc': round(float(average_precision_score(y, s)), 4),
            'f1': round(float(f1_score(y, hard, zero_division=0)), 4),
            'mcc': round(float(matthews_corrcoef(y, hard)), 4)}


for i, name in enumerate(HEADS[:min(P.shape[1], Y.shape[1])]):
    y = Y[:, i].astype(int); s = P[:, i].astype(np.float32)
    cell = {'all_residues': score(y, s)}
    mod = MODIFIABLE.get(name)
    if mod:
        m = np.isin(res_chars, list(mod))
        cell['modifiable_only'] = score(y[m], s[m])
        cell['positives_on_other_residues'] = int(y.sum() - y[m].sum())
    res['per_ptm'][name] = cell
    a = cell['all_residues']; b2 = cell.get('modifiable_only')
    if a and b2:
        print(f'  {name:<26} all n={a["n"]:>8} AUROC {a["auroc"]:.4f} | '
              f'{"".join(sorted(mod))}-only n={b2["n"]:>8} AUROC {b2["auroc"]:.4f} | '
              f'DROP {a["auroc"]-b2["auroc"]:+.4f} | pos off-residue {cell["positives_on_other_residues"]}',
              flush=True)
    elif a:
        print(f'  {name:<26} all n={a["n"]:>8} AUROC {a["auroc"]:.4f} (no restriction applied)',
              flush=True)
json.dump(res, open(OUT, 'w'), indent=1)
print('\nwrote', OUT, flush=True)
