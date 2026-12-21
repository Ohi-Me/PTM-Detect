"""Positive control: COMPASS-PTM's released stage-1 checkpoint on ITS OWN test data.

The point is to decide whether the weak COMPASS numbers on our rows (section AA) reflect a real
cross-dataset drop or a mistake in how we drive their model. So this uses their model, their code,
their checkpoint AND their own label construction: load_data_ is their function, and it builds the
per-residue multi-label targets from the Sites/PTMs columns exactly as their training did.

If AUROC here is high, our pipeline is correct and the drop on our rows is real.
If AUROC here is also near chance, the fault is ours (or the checkpoint's) and every COMPASS margin
in section AA must be withdrawn rather than reported.

Usage: compass_ctrl.py <compass_models_dir> <their_test_csv> <ckpt> <out_json>   (cwd = models dir)
"""
import sys, os, json, contextlib, io
import numpy as np, torch
from torch.utils.data import DataLoader
from sklearn.metrics import roc_auc_score, average_precision_score, f1_score, matthews_corrcoef

MODELS, TESTCSV, CKPT, OUT = sys.argv[1:5]
sys.path.insert(0, MODELS)
import config_pep                                               # noqa: E402
config_pep.config.version = 'stage1'                            # see compass_infer.py: ships as stage2
from config_pep import config                                   # noqa: E402
from dataset import load_data_                                  # noqa: E402  (their label builder)
from model import create_model_trans_bias                       # noqa: E402
from transformers import AutoTokenizer                          # noqa: E402

HEADS = ['Acetylation', 'Methylation', 'Phosphorylation', 'Succinylation', 'Ubiquitination',
         'O-linked Glycosylation', 'N-linked Glycosylation', 'Other']
dev = config.device
tok = AutoTokenizer.from_pretrained(config.model_checkpoint)
model = create_model_trans_bias(mode='lora', model_checkpoint=config.model_checkpoint).to(dev)
r = model.load_state_dict(torch.load(CKPT, map_location=dev), strict=False)
assert not r.missing_keys, f'missing parameters: {r.missing_keys}'
model.eval()
print('checkpoint loaded, no missing parameters', flush=True)

with contextlib.redirect_stdout(io.StringIO()):
    ds = load_data_(TESTCSV, tok)
print(f'their test set: {len(ds)} peptides', flush=True)

P, Y = [], []
with torch.no_grad():
    for bi, batch in enumerate(DataLoader(ds, batch_size=64, shuffle=False)):
        token, lab, mask, sl, seq = batch
        out = model(token.to(dev), mask.to(dev), seq)
        a, b, c = out.shape
        P.append(torch.sigmoid(out).float().cpu().numpy().reshape(a * b, c))
        Y.append(np.asarray(lab).reshape(a * b, -1))
        if (bi + 1) % 20 == 0:
            print(f'  {bi+1} batches', flush=True)
P = np.concatenate(P, 0); Y = np.concatenate(Y, 0)
print('probs', P.shape, 'labels', Y.shape, flush=True)
n = min(P.shape[1], Y.shape[1])

res = {'n_residues': int(len(P)), 'per_ptm': {}}
print('\nPOSITIVE CONTROL: COMPASS-PTM on ITS OWN stage-1 test set', flush=True)
for i in range(n):
    y = Y[:, i].astype(int); s = P[:, i]
    name = HEADS[i] if i < len(HEADS) else f'head{i}'
    if y.sum() < 10 or y.min() == y.max():
        res['per_ptm'][name] = {'skipped': int(y.sum())}
        print(f'  {name:<26} skipped ({int(y.sum())} positives)', flush=True); continue
    hard = (s >= np.quantile(s, 1 - y.mean())).astype(int)
    m = {'n': int(len(y)), 'pos': int(y.sum()), 'prevalence': round(float(y.mean()), 4),
         'auroc': round(float(roc_auc_score(y, s)), 4),
         'auprc': round(float(average_precision_score(y, s)), 4),
         'f1': round(float(f1_score(y, hard, zero_division=0)), 4),
         'mcc': round(float(matthews_corrcoef(y, hard)), 4)}
    res['per_ptm'][name] = m
    print(f'  {name:<26} n={m["n"]:>7} pos={m["pos"]:>6} prev={m["prevalence"]:.4f} '
          f'AUROC {m["auroc"]:.4f} AUPRC {m["auprc"]:.4f} F1 {m["f1"]:.4f} MCC {m["mcc"]:.4f}',
          flush=True)
json.dump(res, open(OUT, 'w'), indent=1)
print('\nwrote', OUT, flush=True)
