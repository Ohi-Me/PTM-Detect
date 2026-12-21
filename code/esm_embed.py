"""Extract frozen ESM-2 per-residue embeddings for every candidate K/R residue.

Frozen embeddings plus a trained head are the standard strong PLM baseline for PTM site prediction, and they keep the comparison honest:
every model in the comparison then differs ONLY in which features its head receives, not in how much the backbone was tuned. Fine-tuning is a
separate, later question; if frozen ESM-2 already absorbs the geometry signal, no amount of fine-tuning makes the geometry features useful.

Long proteins: ESM-2 takes 1024 positions including the two special tokens, so proteins longer than 1022 residues are cut into overlapping
windows. Each residue takes its embedding from the window where it sits FURTHEST from any window edge, because representations near a window
boundary are computed from truncated context and are systematically worse.

Embeddings are written as a float16 matrix plus a (protein, pos) -> row index table. Downstream code joins on the key, never on row order,
so a reordering or a partial rebuild cannot silently misalign features and labels.

Usage: python esm_embed.py <candidates_dir> <proteome_fasta> <out_dir> [--model facebook/esm2_t33_650M_UR50D] [--batch-tokens 16384]
"""
import sys, os, time
import numpy as np, pandas as pd, torch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vis_pilot import read_fasta

W = 1022          # residues per window (1024 model positions minus cls and eos)
OVERLAP = 256     # so every interior residue has >=128 residues of real context on each side


def windows(n):
    """Start offsets covering [0, n) with overlap. Returns list of (start, end) half-open in residue coordinates."""
    if n <= W:
        return [(0, n)]
    step = W - OVERLAP
    out, s = [], 0
    while True:
        e = min(s + W, n)
        out.append((s, e))
        if e >= n:
            break
        s += step
    return out


def pick_window(wins, i):
    """Index of the window whose edges are furthest from residue i (0-based)."""
    best, bd = 0, -1
    for k, (s, e) in enumerate(wins):
        if s <= i < e:
            d = min(i - s, e - 1 - i)
            if d > bd:
                bd, best = d, k
    return best


def main():
    cdir, fa, outdir = sys.argv[1:4]
    model_id = sys.argv[sys.argv.index('--model') + 1] if '--model' in sys.argv else 'facebook/esm2_t33_650M_UR50D'
    btok = int(sys.argv[sys.argv.index('--batch-tokens') + 1]) if '--batch-tokens' in sys.argv else 16384
    os.makedirs(outdir, exist_ok=True)

    from transformers import AutoTokenizer, EsmModel
    tok = AutoTokenizer.from_pretrained(model_id)
    dev = 'cuda' if torch.cuda.is_available() else 'cpu'
    model = EsmModel.from_pretrained(model_id, torch_dtype=torch.float16 if dev == 'cuda' else torch.float32)
    model.eval().to(dev)
    dim = model.config.hidden_size
    print(f'model={model_id} dim={dim} device={dev} cuda={torch.cuda.get_device_name(0) if dev=="cuda" else "-"}', flush=True)

    seqs = read_fasta(fa)
    for aa_t in ['K', 'R']:
        cp = os.path.join(cdir, f'candidates_{aa_t}.parquet')
        if not os.path.exists(cp):
            print('missing', cp, flush=True); continue
        cand = pd.read_parquet(cp, columns=['protein', 'pos'])
        # one entry per protein: the 0-based residue indices we need
        need = {}
        for p, g in cand.groupby('protein'):
            if p in seqs:
                need[p] = np.sort(g.pos.values - 1)
        order = sorted(need, key=lambda p: len(seqs[p]))
        total = sum(len(v) for v in need.values())
        print(f'[{aa_t}] {len(order)} proteins, {total} residues to embed', flush=True)

        emb = np.zeros((total, dim), dtype=np.float16)
        idx_p, idx_pos, cursor = [], [], 0
        t0 = time.time()

        # build the full list of (protein, window) jobs so batching can mix proteins of similar length
        jobs = []
        for p in order:
            wins = windows(len(seqs[p]))
            wanted = {}
            for i in need[p]:
                k = pick_window(wins, int(i))
                wanted.setdefault(k, []).append(int(i))
            for k, ids in wanted.items():
                jobs.append((p, wins[k], ids))

        # assign output rows up front, keyed by (protein, pos)
        rowof = {}
        for p in order:
            for i in need[p]:
                rowof[(p, int(i) + 1)] = cursor
                idx_p.append(p); idx_pos.append(int(i) + 1)
                cursor += 1

        batch, btoks, done = [], 0, 0
        def flush(batch):
            if not batch:
                return
            texts = [seqs[p][s:e] for p, (s, e), _ in batch]
            enc = tok(texts, return_tensors='pt', padding=True, add_special_tokens=True)
            enc = {k: v.to(dev) for k, v in enc.items()}
            with torch.no_grad():
                out = model(**enc).last_hidden_state  # [B, 1+L+1, dim]
            out = out.detach().to(torch.float16).cpu().numpy()
            for bi, (p, (s, e), ids) in enumerate(batch):
                for i in ids:
                    # +1 for the cls token; i - s is the 0-based offset inside this window
                    emb[rowof[(p, i + 1)]] = out[bi, 1 + (i - s)]

        for j in jobs:
            L = j[1][1] - j[1][0]
            if btoks + L > btok and batch:
                flush(batch); done += len(batch); batch, btoks = [], 0
                if done % 2000 < len(jobs) // 50 + 1:
                    print(f'  [{aa_t}] {done}/{len(jobs)} windows  {time.time()-t0:.0f}s', flush=True)
            batch.append(j); btoks += L
        flush(batch)

        np.save(os.path.join(outdir, f'esm_{aa_t}.f16.npy'), emb)
        pd.DataFrame({'protein': idx_p, 'pos': idx_pos, 'row': np.arange(cursor)}).to_parquet(
            os.path.join(outdir, f'esm_{aa_t}_index.parquet'), index=False)
        nz = int((np.abs(emb).sum(1) == 0).sum())
        print(f'[{aa_t}] wrote {cursor} x {dim} in {time.time()-t0:.0f}s; all-zero rows={nz} (must be 0)', flush=True)


if __name__ == '__main__':
    main()
