"""Does LoRA fine-tuning of ESM-2 absorb the digestion-geometry signal?

The frozen-embedding comparison cannot answer this. A frozen backbone is not allowed to learn
anything about digestion geometry, so an explicit geometry feature is bound to help it. The
question a reviewer will ask is whether a backbone that IS allowed to adapt rediscovers the same
information from sequence alone. If it does, the geometry features are a cheap shortcut and not
new information, and the contribution shrinks to an efficiency claim. If it does not, they carry
information a sequence model cannot reach, and the contribution stands.

Three fine-tuning runs, identical in every respect except what the per-residue head is given:
  lora        hidden state only
  lora+geo    hidden state + 5 standardised digestion-geometry features
  lora+shuf   hidden state + the SAME 5 features permuted within the split
              (matched width, matched marginals: the capacity / noise control)

The decisive contrast is (lora+geo) - (lora+shuf) on identical test rows, paired over MMseqs2
30%-identity clusters. Its size is compared against the same contrast under a frozen backbone:
+0.0285 for acetyl_K, +0.0596 for ubiquitin_K.

Splits, labels and in-scope flags are READ from the frozen candidates parquet. Nothing is
re-drawn here. Long proteins are cut into the same 1022-residue overlapping windows used for the
frozen embeddings, and each residue is scored in the window where it sits furthest from an edge,
so the row set is identical to the frozen comparison.

Usage: lora_probe.py <candidates_dir> <proteome_fasta> <out_json> <target> [epochs] [--runs a,b,c]
"""
import sys, os, json, time, random
import numpy as np, pandas as pd, torch
import torch.nn as nn
from sklearn.metrics import roc_auc_score, average_precision_score
from transformers import AutoTokenizer, AutoModel
from peft import LoraConfig, get_peft_model

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vis_pilot import read_fasta
from esm_embed import windows, pick_window

MODEL = 'facebook/esm2_t33_650M_UR50D'
GEO = ['len_cleaved', 'len_missed', 'obs_cleaved', 'obs_missed', 'before_in_pep']
W = 1022
SEED = 0


class Head(nn.Module):
    """Same shape as the head used in the frozen comparison, so the two are comparable."""
    def __init__(self, d, hidden=256, p=0.3):
        super().__init__()
        self.net = nn.Sequential(nn.Linear(d, hidden), nn.ReLU(), nn.Dropout(p),
                                 nn.Linear(hidden, hidden // 2), nn.ReLU(), nn.Dropout(p),
                                 nn.Linear(hidden // 2, 1))

    def forward(self, x):
        return self.net(x).squeeze(-1)


def build_units(d, seqs):
    """One unit per (protein, window). Carries the residue offsets inside the window and the
    index back into the dataframe, so scores can be written back in dataframe order."""
    units = {}
    for ridx, (prot, pos) in enumerate(zip(d.protein.values, d.pos.values)):
        s = seqs[prot]
        wins = windows(len(s))
        wi = pick_window(wins, int(pos) - 1)
        key = (prot, wi)
        if key not in units:
            units[key] = {'protein': prot, 'start': wins[wi][0], 'end': wins[wi][1],
                          'off': [], 'row': []}
        u = units[key]
        u['off'].append(int(pos) - 1 - u['start'])
        u['row'].append(ridx)
    out = list(units.values())
    for u in out:
        u['off'] = np.array(u['off'], dtype=np.int64)
        u['row'] = np.array(u['row'], dtype=np.int64)
    return out


def run_one(mode, units_tr, units_va, units_te, seqs, y, X, tok, dev, epochs, bs, lr, log):
    """mode: 'lora' | 'lora+geo' | 'lora+shuf'. X is the standardised extra-feature matrix
    (already permuted for 'lora+shuf'), or None for 'lora'."""
    torch.manual_seed(SEED); np.random.seed(SEED); random.seed(SEED)
    base = AutoModel.from_pretrained(MODEL, dtype=torch.bfloat16)
    cfg = LoraConfig(r=8, lora_alpha=16, lora_dropout=0.05, bias='none',
                     target_modules=['query', 'value'])
    model = get_peft_model(base, cfg).to(dev)
    extra = 0 if X is None else X.shape[1]
    head = Head(1280 + extra).to(dev).float()
    params = [p for p in model.parameters() if p.requires_grad] + list(head.parameters())
    ntrain = sum(p.numel() for p in params)
    opt = torch.optim.AdamW(params, lr=lr, weight_decay=1e-2)
    lossf = nn.BCEWithLogitsLoss()

    def forward(batch, train):
        seqsb = [seqs[u['protein']][u['start']:u['end']] for u in batch]
        enc = tok(seqsb, return_tensors='pt', padding=True, add_special_tokens=True)
        enc = {k: v.to(dev) for k, v in enc.items()}
        with torch.set_grad_enabled(train):
            h = model(**enc).last_hidden_state            # (B, L, 1280), position 0 is <cls>
            feats, ys, rows = [], [], []
            for bi, u in enumerate(batch):
                tokidx = torch.as_tensor(u['off'] + 1, device=dev)
                f = h[bi].index_select(0, tokidx).float()
                if X is not None:
                    f = torch.cat([f, torch.as_tensor(X[u['row']], device=dev, dtype=torch.float32)], 1)
                feats.append(f); ys.append(y[u['row']]); rows.append(u['row'])
            f = torch.cat(feats, 0)
            logit = head(f)
        return logit, torch.as_tensor(np.concatenate(ys), device=dev, dtype=torch.float32), np.concatenate(rows)

    def evaluate(units):
        model.eval(); head.eval()
        sc = np.full(len(y), np.nan, dtype=np.float64)
        with torch.no_grad():
            for i in range(0, len(units), bs):
                logit, _, rows = forward(units[i:i + bs], False)
                sc[rows] = logit.detach().float().cpu().numpy()
        assert not np.isnan(sc[np.concatenate([u['row'] for u in units])]).any()
        return sc

    best, best_state, bad = -1.0, None, 0
    for ep in range(epochs):
        model.train(); head.train()
        order = list(range(len(units_tr))); random.shuffle(order)
        tot, nb, t0 = 0.0, 0, time.time()
        for i in range(0, len(order), bs):
            batch = [units_tr[j] for j in order[i:i + bs]]
            logit, yy, _ = forward(batch, True)
            loss = lossf(logit, yy)
            opt.zero_grad(set_to_none=True); loss.backward()
            torch.nn.utils.clip_grad_norm_(params, 1.0); opt.step()
            tot += float(loss); nb += 1
        sv = evaluate(units_va)
        rv = np.concatenate([u['row'] for u in units_va])
        ap = average_precision_score(y[rv], sv[rv])
        log(f'    [{mode}] epoch {ep} loss {tot / max(nb,1):.4f} val AUPRC {ap:.4f} ({time.time()-t0:.0f}s)')
        if ap > best:
            best, bad = ap, 0
            best_state = ({k: v.detach().clone() for k, v in model.state_dict().items() if 'lora' in k},
                          {k: v.detach().clone() for k, v in head.state_dict().items()})
        else:
            bad += 1
            if bad >= 2:
                log(f'    [{mode}] early stop at epoch {ep}')
                break
    if best_state is not None:
        model.load_state_dict(best_state[0], strict=False); head.load_state_dict(best_state[1])
    st = evaluate(units_te)
    rt = np.concatenate([u['row'] for u in units_te])
    del model, head, base
    torch.cuda.empty_cache()
    return st, rt, {'trainable_params': int(ntrain), 'best_val_auprc': round(float(best), 4)}


def main():
    cdir, fa, outp, target = sys.argv[1:5]
    epochs = int(sys.argv[5]) if len(sys.argv) > 5 else 3
    runs = ['lora', 'lora+geo', 'lora+shuf']
    for a in sys.argv[6:]:
        if a.startswith('--runs'):
            runs = a.split('=', 1)[1].split(',')
    logp = outp.replace('.json', '.log')
    lf = open(logp, 'a')

    def log(m):
        print(m, flush=True); lf.write(m + '\n'); lf.flush()

    aa = 'R' if target.endswith('_R') else 'K'
    d = pd.read_parquet(os.path.join(cdir, f'candidates_{aa}.parquet'))
    d = d[d[f'inscope_{target}'] == 1].reset_index(drop=True)
    seqs = read_fasta(fa)
    seqs = {k.split('|')[1] if '|' in k else k: v for k, v in seqs.items()}
    d = d[d.protein.isin(seqs)].reset_index(drop=True)
    y = d[f'y_{target}'].values.astype(np.float32)
    log(f'{target}: {len(d)} in-scope rows, {int(y.sum())} positives, '
        f'splits {d.split.value_counts().to_dict()}')

    tr_m, va_m, te_m = (d.split == 'train').values, (d.split == 'val').values, (d.split == 'test').values
    G = d[GEO].values.astype(np.float64)
    mu, sd = G[tr_m].mean(0), G[tr_m].std(0) + 1e-8
    Gs = ((G - mu) / sd).astype(np.float32)
    rng = np.random.default_rng(SEED)
    Gsh = Gs.copy()
    for m in (tr_m, va_m, te_m):           # permute WITHIN split: same marginals, no information
        idx = np.where(m)[0]
        Gsh[idx] = Gs[rng.permutation(idx)]

    units = {s: build_units(d[d.split == s].reset_index(), seqs) for s in ['train', 'val', 'test']}
    # build_units indexes into the per-split frame; remap to global row ids
    for s in units:
        gidx = np.where((d.split == s).values)[0]
        for u in units[s]:
            u['row'] = gidx[u['row']]
    log('windows per split: ' + str({k: len(v) for k, v in units.items()}))

    dev = 'cuda' if torch.cuda.is_available() else 'cpu'
    tok = AutoTokenizer.from_pretrained(MODEL)
    res = json.load(open(outp)) if os.path.exists(outp) else {}
    rec = res.get(target, {})
    rt_ref = None
    scores = {}
    npzp = outp.replace('.json', f'_{target}_preds.npz')
    if os.path.exists(npzp):
        z = np.load(npzp, allow_pickle=True)
        scores = {k: z[k] for k in z.files if k not in ('y', 'cluster', 'protein')}

    for mode in runs:
        if mode in scores:
            log(f'  {mode}: already done, skipping')
            continue
        X = None if mode == 'lora' else (Gs if mode == 'lora+geo' else Gsh)
        log(f'  === {mode} ===')
        st, rt, info = run_one(mode, units['train'], units['val'], units['test'],
                               seqs, y, X, tok, dev, epochs, bs=8, lr=1e-4, log=log)
        rt_ref = rt if rt_ref is None else rt_ref
        scores[mode] = st[rt]
        yt = y[rt]
        wp = [roc_auc_score(g.y, g.s) for _, g in
              pd.DataFrame({'y': yt, 's': st[rt], 'g': d.protein.values[rt]}).groupby('g')
              if g.y.nunique() == 2]
        rec[mode] = dict(info,
                         auroc=round(float(roc_auc_score(yt, st[rt])), 4),
                         auprc=round(float(average_precision_score(yt, st[rt])), 4),
                         within_protein_auroc=round(float(np.mean(wp)), 4), n_proteins=len(wp))
        log(f'  {mode}: {rec[mode]}')
        res[target] = rec
        json.dump(res, open(outp, 'w'), indent=1)
        np.savez_compressed(npzp, y=y[rt], cluster=d.cluster.values[rt].astype(str),
                            protein=d.protein.values[rt].astype(str), **scores)

    # paired cluster bootstrap over whatever runs are present
    if len(scores) >= 2:
        z = np.load(npzp, allow_pickle=True)
        yt, cl = z['y'], z['cluster'].astype(str)
        uc = np.unique(cl); bycl = {c: np.where(cl == c)[0] for c in uc}
        rng2 = np.random.default_rng(0)
        names = [k for k in ['lora', 'lora+geo', 'lora+shuf'] if k in scores]
        draws = {k: [] for k in names}
        for _ in range(500):
            pick = rng2.choice(uc, len(uc), replace=True)
            idx = np.concatenate([bycl[c] for c in pick])
            if yt[idx].min() == yt[idx].max():
                continue
            for k in names:
                draws[k].append(roc_auc_score(yt[idx], scores[k][idx]))
        dl = {}
        for a, b in [('lora+geo', 'lora+shuf'), ('lora+geo', 'lora'), ('lora+shuf', 'lora')]:
            if a in draws and b in draws:
                v = np.array(draws[a]) - np.array(draws[b])
                dl[f'{a} - {b}'] = {'mean': round(float(v.mean()), 4),
                                    'ci95': [round(float(np.percentile(v, 2.5)), 4),
                                             round(float(np.percentile(v, 97.5)), 4)]}
                log(f'  delta {a} - {b}: {dl[f"{a} - {b}"]}')
        rec['paired_deltas'] = dl
        res[target] = rec
        json.dump(res, open(outp, 'w'), indent=1)
    log('wrote ' + outp)


if __name__ == '__main__':
    main()
