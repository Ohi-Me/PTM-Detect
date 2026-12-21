"""Fetch AlphaFold DB v6 predicted structures for the proteins in our frozen candidate splits.

Needed for two queued experiments: running OmniK's released checkpoint on OUR rows (it requires a
matching PDB per protein, served as data/pdb/<uniprot_id>.pdb), and adding structure-derived
features (solvent accessibility, secondary structure) to our own model.

v6 is the live release: AF-<ACC>-F1-model_v4.pdb now returns 404 and v6 returns 200, which also
matches the version OmniK documents.

Polite by construction: a small fixed worker pool, a per-request delay, exponential backoff on
transient failures, and no retry at all on a 404, because a 404 means AlphaFold DB has no entry
for that accession and asking again will not change that. Resumable: an accession whose file is
already present and non-trivially sized is skipped, so the job can be killed and restarted.

Writes a manifest TSV (accession, status, bytes) so that missing structures are recorded as data
rather than discovered later as silent gaps. Downloads land in their own directory, separate from
any code.

Usage: af_fetch.py <accessions.txt> <out_pdb_dir> <manifest.tsv> [workers]
"""
import sys, os, time, threading, queue
import urllib.request, urllib.error

ACCS, OUTDIR, MANIFEST = sys.argv[1:4]
WORKERS = int(sys.argv[4]) if len(sys.argv) > 4 else 4
DELAY = 0.12          # seconds between requests per worker
MIN_BYTES = 500       # anything smaller is not a real structure
UA = 'structure-fetch/1.0 (batch retrieval for academic research)'

os.makedirs(OUTDIR, exist_ok=True)
accs = [a.strip() for a in open(ACCS) if a.strip()]
print(f'{len(accs)} accessions requested', flush=True)

done = {}
if os.path.exists(MANIFEST):
    for line in open(MANIFEST):
        p = line.rstrip('\n').split('\t')
        if len(p) == 3 and p[1] in ('ok', 'absent'):
            done[p[0]] = p[1]
    print(f'{len(done)} already recorded in manifest', flush=True)

todo = []
for a in accs:
    f = os.path.join(OUTDIR, f'{a}.pdb')
    if os.path.exists(f) and os.path.getsize(f) >= MIN_BYTES:
        done.setdefault(a, 'ok')
        continue
    if done.get(a) == 'absent':
        continue
    todo.append(a)
print(f'{len(todo)} to fetch, {len(done)} already present', flush=True)

q = queue.Queue()
for a in todo:
    q.put(a)
lock = threading.Lock()
mf = open(MANIFEST, 'a')
counts = {'ok': 0, 'absent': 0, 'error': 0}
t0 = time.time()


def record(acc, status, nbytes):
    with lock:
        mf.write(f'{acc}\t{status}\t{nbytes}\n')
        mf.flush()
        counts[status] = counts.get(status, 0) + 1
        n = sum(counts.values())
        if n % 200 == 0:
            el = time.time() - t0
            rate = n / max(el, 1e-9)
            left = (len(todo) - n) / max(rate, 1e-9) / 60
            print(f'  {n}/{len(todo)} ok={counts["ok"]} absent={counts["absent"]} '
                  f'error={counts["error"]} {rate:.1f}/s eta {left:.0f} min', flush=True)


def work():
    while True:
        try:
            acc = q.get_nowait()
        except queue.Empty:
            return
        url = f'https://alphafold.ebi.ac.uk/files/AF-{acc}-F1-model_v6.pdb'
        dest = os.path.join(OUTDIR, f'{acc}.pdb')
        status, nbytes = 'error', 0
        for attempt in range(4):
            try:
                rq = urllib.request.Request(url, headers={'User-Agent': UA})
                with urllib.request.urlopen(rq, timeout=60) as r:
                    body = r.read()
                if len(body) < MIN_BYTES:
                    status, nbytes = 'error', len(body)
                    break
                tmp = dest + '.part'
                with open(tmp, 'wb') as fh:
                    fh.write(body)
                os.replace(tmp, dest)       # never leave a truncated .pdb in place
                status, nbytes = 'ok', len(body)
                break
            except urllib.error.HTTPError as e:
                if e.code == 404:           # no AFDB entry for this accession; do not retry
                    status, nbytes = 'absent', 0
                    break
                time.sleep(2 ** attempt)
            except Exception:
                time.sleep(2 ** attempt)
        record(acc, status, nbytes)
        time.sleep(DELAY)


ts = [threading.Thread(target=work, daemon=True) for _ in range(WORKERS)]
for t in ts:
    t.start()
for t in ts:
    t.join()
mf.close()
el = (time.time() - t0) / 60
print(f'FINISHED in {el:.1f} min: ok={counts["ok"]} absent={counts["absent"]} '
      f'error={counts["error"]}', flush=True)
print('rerun this script to retry the errors; absent entries are skipped permanently', flush=True)
