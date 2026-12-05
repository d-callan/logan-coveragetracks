#!/usr/bin/env python3
"""aggregate_tracks.py — sum per-shard sum-query results into composite
whole-bin tracks after sumquery_array.slurm completes.

Input:  track_query_out/<shard>/<shard>.jsonl  (nested per-shard layout written
        by sumquery_array.slurm — kmindex refuses pre-existing output dirs,
        so each shard gets its own directory)
Output: tracks/<record>.npy      (uint32 per-position composite counts)
        tracks/<record>.meta.json (provenance: shards included, date, versions)

All shards MUST have the same per-record array length — positions are
query-relative so this holds by construction. Records missing in some shards
(e.g. skipped for length) are filled with zeros and logged.
"""
import json
import sys
import os
import glob
import numpy as np
from datetime import datetime, timezone

outdir = sys.argv[1] if len(sys.argv) > 1 else 'track_query_out'
dest = sys.argv[2] if len(sys.argv) > 2 else 'tracks'
os.makedirs(dest, exist_ok=True)

files = sorted(glob.glob(os.path.join(outdir, '*', '*.jsonl')))
if not files:
    sys.exit(f'no shard outputs in {outdir}')
print(f'{len(files)} shard files')

# pass 1: collect per-record arrays per shard
per_record = {}
for fp in files:
    shard = os.path.basename(fp)[:-len('.jsonl')]
    for line in open(fp):
        rec = json.loads(line)
        per_record.setdefault(rec['query'], {})[shard] = rec['abs']

nshards = len(files)
for qry, shardmap in sorted(per_record.items()):
    missing = nshards - len(shardmap)
    lens = {len(a) for a in shardmap.values()}
    if len(lens) != 1:
        print(f'SKIP {qry}: inconsistent array lengths across shards: {lens}')
        continue
    n = lens.pop()
    total = np.zeros(n, dtype=np.uint64)
    for arr in shardmap.values():
        total += np.asarray(arr, dtype=np.uint64)
    np.save(os.path.join(dest, f'{qry}.npy'), total.astype(np.uint32))
    meta = {
        'query': qry,
        'length': n,
        'shards_included': sorted(shardmap),
        'n_shards': len(shardmap),
        'shards_missing_zero_filled': missing,
        'created': datetime.now(timezone.utc).isoformat(),
        'source': 'kmindex sum-query over TRANSCRIPTOMIC_INV, k=25',
        'meaning': 'per-position count of samples whose bloom filter hits the k-mer; '
                   'breadth not expression; includes bloom-FP background',
    }
    with open(os.path.join(dest, f'{qry}.meta.json'), 'w') as fh:
        json.dump(meta, fh, indent=2)
    print(f'{qry}: len={n} shards={len(shardmap)}/{nshards} '
          f'max={int(total.max())} mean={total.mean():.1f}')
