"""GATE 1: is the +0.116 AUROC inflation a property of COMPASS-PTM, or of the PROTOCOL?

Section AA.4 showed that re-scoring COMPASS-PTM's own predictions on modifiable residues only costs
it a mean of 0.116 AUROC. That is one model on one benchmark. This tests whether the effect belongs
to the all-residue token-classification protocol itself, by two routes that need no second model.

  (a) RESIDUE-IDENTITY NULL. Score every residue 1 if it can carry the PTM and 0 otherwise -- a
      predictor with no biological knowledge beyond the amino-acid alphabet, which cannot tell a
      modified lysine from an unmodified one. Its all-residue AUROC is the floor this protocol hands
      ANY model for free. A high floor means the headline number is the protocol's, not the model's.

  (b) EXACT DECOMPOSITION. AUROC is P(random positive outranks random negative). Partition the
      negatives into those on a modifiable residue (N_m) and those that are not (N_x). The two sets
      are disjoint and exhaust the negatives, so

          AUROC_all = w * AUROC_modifiable + (1 - w) * AUROC_offresidue,   w = N_m / (N_m + N_x)

      holds EXACTLY whenever every positive sits on a modifiable residue -- no approximation, no
      model assumption. Inflation is therefore (1 - w) * (AUROC_offresidue - AUROC_modifiable), and
      both factors are properties of the EVALUATION SET and of residue identity, not of the model's
      ability to find real sites. The identity is verified numerically, which also re-checks AA.4.
      Its value is that any paper using this protocol can have its inflation bounded from its own
      reported residue composition, without anyone obtaining its weights -- PTMGPT2 included.

Inference follows compass_ctrl2.py exactly (the authors' loader, their checkpoint, their label
builder, flat imports from their models/ directory). Probabilities, labels and residue identities
are saved so no later question about this benchmark needs another GPU job.

Usage: compass_ctrl3.py <compass_models_dir> <test_csv> <ckpt> <out_json> <out_npz>
"""
import sys, os, json, contextlib, io
import numpy as np, torch
from torch.utils.data import DataLoader
from sklearn.metrics import roc_auc_score, average_precision_score

MODELS, TESTCSV, CKPT, OUT, NPZ = sys.argv[1:6]
sys.path.insert(0, MODELS)
import config_pep                                               # noqa: E402
# Their shipped config_pep.py hardcodes version="stage2", on which forward() returns raw 640-d
# hidden states instead of the 8 PTM logits. stage1 is the branch the released checkpoint matches.
config_pep.config.version = 'stage1'
from config_pep import config                                   # noqa: E402
assert config.version == 'stage1'
from dataset import load_data_                                  # noqa: E402
from model import create_model_trans_bias                       # noqa: E402
from transformers import AutoTokenizer                          # noqa: E402

HEADS = ['Acetylation', 'Methylation', 'Phosphorylation', 'Succinylation', 'Ubiquitination',
         'O-linked Glycosylation', 'N-linked Glycosylation', 'Other']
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
        if (bi + 1) % 200 == 0:
            print(f'  {bi+1} batches', flush=True)
P = np.concatenate(P, 0); Y = np.concatenate(Y, 0); R = np.concatenate(R, 0)
assert len(R) == len(P) == len(Y), f'length mismatch {len(R)} {len(P)} {len(Y)}'
print('probs', P.shape, 'labels', Y.shape, 'residues', R.shape, flush=True)
np.savez_compressed(NPZ, probs=P, labels=Y.astype(np.int8), residues=R)
print('saved arrays to', NPZ, flush=True)
rch = R.astype(str)

rec = {'n_residues': int(len(P)), 'per_ptm': {}}
print('\nGATE 1 -- does the inflation belong to the model or to the protocol?\n', flush=True)
hdr = (f'{"head":<24}{"AUROC_all":>10}{"NULL_all":>10}{"AUROC_mod":>11}{"AUROC_off":>11}'
       f'{"w":>9}{"infl":>9}{"resid":>9}')
print(hdr, flush=True); print('-' * len(hdr), flush=True)
for j, ptm in enumerate(HEADS[:min(P.shape[1], Y.shape[1])]):
    y = Y[:, j].astype(int); s = P[:, j].astype(np.float32)
    cell = {'auroc_all': round(float(roc_auc_score(y, s)), 4),
            'auprc_all': round(float(average_precision_score(y, s)), 4),
            'n_pos': int(y.sum())}
    mod = MODIFIABLE.get(ptm)
    if not mod:
        rec['per_ptm'][ptm] = cell
        print(f'{ptm:<24}{cell["auroc_all"]:>10.4f}      (no restriction defensible)', flush=True)
        continue
    m = np.isin(rch, list(mod))

    # (a) residue-identity null. roc_auc_score's tie correction gives 0.5 credit inside each group,
    #     which is the correct reading of "this predictor cannot separate these at all".
    null_all = float(roc_auc_score(y, m.astype(np.float32)))

    # (b) exact partition of the negatives
    pos_on = m & (y == 1)
    neg_m = m & (y == 0)
    neg_x = (~m) & (y == 0)
    pos_off = int(((~m) & (y == 1)).sum())
    a_mod = float(roc_auc_score(y[m], s[m]))
    sel = pos_on | neg_x                      # same positives, off-residue negatives only
    a_off = float(roc_auc_score(y[sel], s[sel]))
    nm, nx = int(neg_m.sum()), int(neg_x.sum())
    w = nm / (nm + nx)
    recon = w * a_mod + (1 - w) * a_off
    gap = abs(recon - cell['auroc_all'])      # exact only when pos_off == 0

    cell.update({'auroc_modifiable': round(a_mod, 4), 'auroc_offresidue': round(a_off, 4),
                 'null_auroc_all': round(null_all, 4), 'w_modifiable_negatives': round(w, 6),
                 'n_neg_modifiable': nm, 'n_neg_offresidue': nx, 'positives_off_residue': pos_off,
                 'reconstructed_auroc_all': round(recon, 4), 'identity_residual': round(gap, 5),
                 'inflation': round(cell['auroc_all'] - a_mod, 4),
                 'inflation_predicted': round((1 - w) * (a_off - a_mod), 4),
                 'null_share_of_auroc': round(null_all / cell['auroc_all'], 4)})
    rec['per_ptm'][ptm] = cell
    print(f'{ptm:<24}{cell["auroc_all"]:>10.4f}{null_all:>10.4f}{a_mod:>11.4f}{a_off:>11.4f}'
          f'{w:>9.4f}{cell["inflation"]:>+9.4f}{gap:>9.5f}', flush=True)

ok = [v['identity_residual'] for v in rec['per_ptm'].values()
      if 'identity_residual' in v and v.get('positives_off_residue', 1) == 0]
rec['identity_max_residual_where_exact'] = round(max(ok), 6) if ok else None
infl = [v['inflation'] for v in rec['per_ptm'].values() if 'inflation' in v]
nulls = [v['null_auroc_all'] for v in rec['per_ptm'].values() if 'null_auroc_all' in v]
share = [v['null_share_of_auroc'] for v in rec['per_ptm'].values() if 'null_share_of_auroc' in v]
rec['mean_inflation'] = round(float(np.mean(infl)), 4)
rec['mean_null_auroc_all'] = round(float(np.mean(nulls)), 4)
rec['mean_null_share'] = round(float(np.mean(share)), 4)
print(f'\nmean inflation {rec["mean_inflation"]:+.4f}', flush=True)
print(f'mean all-residue AUROC of a predictor that knows ONLY the amino-acid letter: '
      f'{rec["mean_null_auroc_all"]:.4f}  '
      f'({rec["mean_null_share"]*100:.1f}% of the trained model\'s reported AUROC)', flush=True)
print(f'exact-identity max residual over heads with no off-residue positives: '
      f'{rec["identity_max_residual_where_exact"]}', flush=True)
json.dump(rec, open(OUT, 'w'), indent=1)
print('wrote', OUT, flush=True)
