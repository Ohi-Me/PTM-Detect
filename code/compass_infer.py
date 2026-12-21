"""Score our test rows with COMPASS-PTM's released stage-1 checkpoint.

COMPASS is sequence-only, so unlike OmniK it needs no structures and loses no proteins: it can
cover all four of our targets, arginine methylation included (their 'Methylation' label is not
residue-restricted -- it is one head applied at every position).

Their own preprocess_sequence / dataset / model code is IMPORTED, never reimplemented, so the
tiling, tokenisation and cross-talk matrix are exactly theirs. The only thing added here is a
POSITION GATE: their tiler emits 70-mers as 10 flank + 50 core + 10 flank, so concatenating the
cores must reconstruct the protein. If it does not for a protein, that protein is dropped rather
than silently misaligned, because a one-residue shift would quietly corrupt every site in it.

Output columns are their 8 heads, of which we use
  Acetylation (0) -> acetyl_K,  Methylation (1) -> methyl_K and methyl_R,  Ubiquitination (4) -> ubiquitin_K

Usage: compass_infer.py <compass_models_dir> <candidates_dir> <proteome_fasta> <ckpt> <out_parquet>
Run with cwd = <compass_models_dir>: their model loads ../data/matrix.pt by relative path.
"""
import sys, os, json
import numpy as np, pandas as pd, torch
from torch.utils.data import DataLoader

MODELS, CDIR, FA, CKPT, OUT = sys.argv[1:6]
sys.path.insert(0, MODELS)
import config_pep                                                # noqa: E402
# Their shipped config_pep.py hardcodes version = "stage2", and LoRAESMWithTransformer.forward
# RETURNS RAW 640-d HIDDEN STATES on that branch instead of the 8 PTM logits. Running their stage-1
# notebook unmodified therefore yields hidden states that still look like a tensor of numbers.
# Stage 1 is the multi-label site task we want, so this must be set before the model is built.
config_pep.config.version = "stage1"
from config_pep import config                                    # noqa: E402
assert config.version == "stage1"
from dataset import load_data_inference, preprocess_sequence     # noqa: E402
from model import create_model_trans_bias                        # noqa: E402
from transformers import AutoTokenizer                           # noqa: E402

HEADS = ['Acetylation', 'Methylation', 'Phosphorylation', 'Succinylation', 'Ubiquitination',
         'O-linked Glycosylation', 'N-linked Glycosylation', 'Other']
TARGETS = {'acetyl_K': 'K', 'ubiquitin_K': 'K', 'methyl_K': 'K', 'methyl_R': 'R'}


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


seqs = read_fasta(FA)
want = {}                                   # protein -> set of positions we need
for t, aa in TARGETS.items():
    d = pd.read_parquet(os.path.join(CDIR, f'candidates_{aa}.parquet'),
                        columns=['protein', 'pos', 'split', f'inscope_{t}'])
    d = d[(d[f'inscope_{t}'] == 1) & (d.split == 'test')]
    for p, q in zip(d.protein.astype(str), d['pos'].astype(int)):
        want.setdefault(p, set()).add(q)
prots = sorted(want)
print(f'{len(prots)} test proteins, {sum(len(v) for v in want.values())} site-positions', flush=True)

dev = config.device
tok = AutoTokenizer.from_pretrained(config.model_checkpoint)
model = create_model_trans_bias(mode='lora', model_checkpoint=config.model_checkpoint).to(dev)
# strict=True fails on exactly one extra key (absolute position embeddings, unused by ESM-2 which
# is rotary) under our transformers version, so load non-strictly and PROVE nothing real is missing:
# if any trained parameter were absent the predictions would be silently wrong.
res = model.load_state_dict(torch.load(CKPT, map_location=dev), strict=False)
print('missing keys:', list(res.missing_keys), flush=True)
print('unexpected keys:', list(res.unexpected_keys), flush=True)
assert not res.missing_keys, f'checkpoint is missing parameters: {res.missing_keys}'
assert all('position_embeddings' in k or 'position_ids' in k for k in res.unexpected_keys), \
    f'unexpected non-positional keys: {res.unexpected_keys}'
model.eval()
print('checkpoint loaded', flush=True)

rows, dropped = [], {'no_seq': [], 'gate_failed': [], 'error': []}
import contextlib, io
for n, p in enumerate(prots):
    s = seqs.get(p)
    if s is None:
        dropped['no_seq'].append(p); continue
    try:
        # position gate: their 70-mers are 10 + 50 core + 10; cores must rebuild the protein
        peps = preprocess_sequence(s)
        core = ''.join(x[10:60] for x in peps)[:len(s)]
        if core != s:
            dropped['gate_failed'].append(p); continue
        with contextlib.redirect_stdout(io.StringIO()):      # their loaders print per protein
            ds = load_data_inference(s, tok)
        dl = DataLoader(ds, batch_size=len(ds), shuffle=False)
        probs = []
        with torch.no_grad():
            for token, _, mask, seq_lens, seq in dl:
                out = model(token.to(dev), mask.to(dev), seq)
                a, b, c = out.shape
                probs.append(torch.sigmoid(out.view(a * b, c)).float().cpu().numpy())
        P = np.concatenate(probs, 0)[:len(s)]
        if len(P) != len(s):
            dropped['gate_failed'].append(p); continue
        for q in sorted(want[p]):
            if 1 <= q <= len(s):
                rows.append((p, q, s[q - 1], *P[q - 1].tolist()))
    except Exception as e:
        dropped['error'].append(f'{p}: {type(e).__name__} {e}')
    if (n + 1) % 200 == 0:
        print(f'  {n+1}/{len(prots)} proteins, {len(rows)} sites', flush=True)

out = pd.DataFrame(rows, columns=['protein', 'pos', 'residue'] + [f'p_{h}' for h in HEADS])
out.to_parquet(OUT, index=False)
rep = {'proteins': len(prots), 'sites_scored': len(out),
       'dropped': {k: len(v) for k, v in dropped.items()},
       'examples': {k: v[:5] for k, v in dropped.items()}}
json.dump(rep, open(OUT.replace('.parquet', '_report.json'), 'w'), indent=1)
print(json.dumps(rep, indent=1), flush=True)
print('wrote', OUT, out.shape, flush=True)
